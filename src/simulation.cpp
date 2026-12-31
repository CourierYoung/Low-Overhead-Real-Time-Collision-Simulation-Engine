#include "solver.hpp"
#include <atomic>
#include <type_traits>
#include <unordered_map>

namespace surface {
namespace {
using Steady=std::chrono::steady_clock;
struct NoClock {
    static constexpr Steady::time_point now() noexcept {return {};}
};
Id elapsedNs(Steady::time_point begin,Steady::time_point end) {
    return Id(std::chrono::duration_cast<std::chrono::nanoseconds>(end-begin).count());
}

void validatePose(const Pose& pose) {
    require(pose.owner && pose.instance && pose.shape,"missing owner, instance or shape");
    const auto& rig=*pose.shape;
    require(pose.positions.size()==rig.attr.size(),"one position required per sampled node");
    require((pose.normals.empty() && rig.contact.empty()) || pose.normals.size()==rig.attr.size(),
            "missing or inconsistent normals");
    for (const auto& p:pose.positions) require(p.allFinite(),"nonfinite position");
    for (U i:rig.contact) require(pose.normals[i].allFinite(),"nonfinite normal");
}

Id contactTime(const Frame& last,Id activeNs,const Frame& frame) {
    if(!last.tick)return frame.capturedNs;
    if(frame.dt==0)return activeNs;
    Id elapsed=frame.capturedNs-last.capturedNs;
    if(last.dt==0){
        const double stepNs=double(frame.dt)*1.e9;
        if(stepNs<double(elapsed))elapsed=static_cast<Id>(stepNs);
    }
    return activeNs+elapsed;
}

// Changes to timing, sampling or external queries must not interrupt contact.
// Only reset shared integrator state when its inputs or algorithm change.
struct Transition {
    bool route{},forget{},reaction{},dynamics{},primary{},secondary{},sampling{};
    Transition(Modules old,Modules next){
        auto differs=[=](Module m){return old.enabled(m)!=next.enabled(m);};
        route=differs(Module::Primary)||differs(Module::Secondary)||differs(Module::Continuity);
        forget=differs(Module::Secondary)||differs(Module::Continuity)||
               (old.enabled(Module::PauseRetention) && !next.enabled(Module::PauseRetention));
        reaction=differs(Module::Reaction);
        dynamics=differs(Module::SoftBody)||differs(Module::Damping)||
                 differs(Module::PressureSpread)||differs(Module::DistanceConstraints)||differs(Module::Lift);
        primary=differs(Module::SeamCorrection)||differs(Module::FaceSeparation);
        secondary=differs(Module::AxisStability);
        sampling=differs(Module::Sampling);
    }
    bool apply(Body& body,bool paused)const{
        const bool probe=body.lane==Role::Probe;
        const bool socket=body.lane==Role::Socket;
        const bool rear=!body.rig->rear.ring.empty();
        if(sampling)body.prevTick=0;
        if(forget)body.rearPreference={};
        // Seam and axis corrections modify only the scattered output. A
        // moving frame rebuilds it anyway. Paused output must refresh now.
        const bool refresh=paused && ((primary && socket)||(secondary && rear)||
                                     (reaction && (socket||rear)));
        const bool reset=dynamics || (reaction && probe) || (route && (probe||socket||rear));
        if(reset || refresh)body.clearMotion();
        return reset || refresh;
    }
};

// A weak observation may keep a route alive briefly, never renew its deadline.
void updatePreferences(const std::vector<Body*>& current,float dt) {
    for(auto a:current)if(a->lane!=Role::Probe){
        auto& pref=a->rearPreference;
        const auto& p=a->pose;
        if(a->frontPair || a->fittedTool){pref={};continue;}
        if(dt==0){
            if(pref.confirmedNs)pref.tick=p.tick;
            continue;
        }
        if(a->rearTool && a->rearConfirmed){
            pref={};
            for(auto b:current)if(b->lane==Role::Probe && b->pose.instance==a->rearTool){
                const auto& q=b->pose;
                pref={p.actor,p.instance,p.session,q.actor,q.instance,q.session,p.tick,p.activeNs,a->rearOutput};
                break;
            }
        }else if(a->rearNearby && (!a->rearTool || a->rearTool==pref.tool)){
            pref.tick=p.tick; // Never extend the last solid contact time on a marginal fit.
            pref.blend=a->rearOutput;
        }else pref={};
    }
}
} // namespace

struct Simulation::Impl {
    Solver solver;
    std::unordered_map<Id,Body> bodies;
    std::vector<Body*> current;
    std::vector<Result> results;
    Frame last{};
    Id activeNs{};
    std::atomic<Modules> requested{Modules{}};
    Modules applied{};
    ModuleReport report{};
    bool running{};

    void rememberAccepted(const std::vector<Body*>& participants,float dt)const {
        if(applied.enabled(Module::Continuity))updatePreferences(participants,dt);
    }

    void discard() {
        bodies.clear();
        current.clear();
        results.clear();
        last={};
        activeNs=0;
        report={};
    }

    StepInfo step(Modules snapshot,Frame f,std::span<const Pose> poses,Submit submit,void* context) {
        const auto effective=snapshot.resolved();
        const bool timed=effective.enabled(Module::Timing);
        const bool retain=effective.enabled(Module::PauseRetention);
        const auto start=timed?Steady::now():Steady::time_point{};
        require(f.session && f.tick && f.capturedNs && std::isfinite(f.dt) && f.dt>=0,
                "invalid frame clock");
        require(submit!=nullptr,"missing submission callback");
        if(last.session!=f.session) discard();
        require(f.tick>last.tick && f.capturedNs>=last.capturedNs,"nonmonotonic frame");
        const Transition transition(applied,effective);
        const Id nextNs=retain ? contactTime(last,activeNs,f):f.capturedNs;
        const bool settingsChanged=last.tick && applied!=effective;
        bool refresh=false;

        current.clear();
        results.clear();
        current.reserve(poses.size());
        results.reserve(poses.size());
        bool changed=bodies.size()!=poses.size();
        for (const auto& input:poses) {
            validatePose(input);
            auto& body=bodies[input.instance];
            require(body.pose.tick!=f.tick,"duplicate instance");
            if (body.rig!=input.shape) body.bind(input.shape);
            body.capture(input,f,nextNs,effective.enabled(Module::SoftBody) &&
                         (body.lane!=Role::Probe || effective.enabled(Module::Reaction)));
            changed|=!body.history;
            if(settingsChanged)refresh|=transition.apply(body,f.dt==0);
            current.push_back(&body);
        }
        std::erase_if(bodies,[&](const auto& pair){return pair.second.pose.tick!=f.tick;});

        // A paused frame can lose a partner or receive an entirely new mesh.
        // Never traverse cached rails from a previous set of instances.
        if(f.dt==0){
            changed|=retain && last.tick && f.tick-last.tick>2;
            for(auto* b:current){
                if(!retain)b->rearPreference={};
                if(changed)b->clear();
            }
        }
        changed|=refresh;
        Stats stats{};
        stats.report.requested=snapshot;
        stats.report.effective=effective;
        if(timed)stats.ran(Module::Timing);
        if(retain)stats.ran(Module::PauseRetention);
        // Both modes pass the same phase boundaries for external observers.
        // The unmeasured path compiles without querying a clock.
        auto run=[&]<class Clock>(std::type_identity<Clock>){
            const bool update=f.dt>0 || changed;
            const auto begin=Clock::now();
            if(update)solver.detect(current,stats);
            const auto detected=Clock::now();
            if(update && stats.on(Module::SoftBody))solver.advance(current,f.dt,stats);
            const auto solved=Clock::now();
            return std::pair{elapsedNs(begin,detected),elapsedNs(detected,solved)};
        };
        const auto [detectNs,solveNs]=timed?run(std::type_identity<Steady>{}):run(std::type_identity<NoClock>{});
        float peak=0;
        for(const auto* b:current) {
            results.push_back({b->pose.instance,b->fittedTool,b->rearTool,b->draw});
            peak=std::max(peak,b->peak);
        }
        // The host decides whether the entire set is usable. A rejected frame
        // must not seed any later contact, velocity or preference.
        const bool accepted=submit(context,results);
        if(accepted) {
            activeNs=nextNs;
            applied=effective;
            if(stats.on(Module::Continuity))stats.ran(Module::Continuity);
            rememberAccepted(current,f.dt);
            last=f;
        } else discard();
        report=stats.report;
        report.liftNs=stats.liftNs;
        report.primaryNs=stats.applyNs;
        report.secondaryNs=stats.rearNs;
        report.scatterNs=stats.scatterNs;
        report.surfaceNs=stats.seamNs;
        report.separationNs=stats.separateNs;
        report.samplingNs=stats.observeNs;
        const auto total=stats.elapsed(start);
        return {stats.contacts,stats.loaded,stats.rings,stats.rearPoints,stats.liftBlocks,
                stats.depth,peak,stats.drawStep,stats.comparable,detectNs,solveNs,
                total,f.budgetNs!=0 && total>f.budgetNs,accepted};
    }
};

Simulation::Simulation():state(std::make_unique<Impl>()) {}
Simulation::~Simulation()=default;
void Simulation::setModules(Modules m) noexcept { state->requested.store(m,std::memory_order_relaxed); }
Modules Simulation::modules()const noexcept { return state->requested.load(std::memory_order_relaxed); }
void Simulation::enable(Module module) noexcept {
    Modules old=modules(),next;
    do {next=old;next.enable(module);}
    while(!state->requested.compare_exchange_weak(old,next,std::memory_order_relaxed));
}
void Simulation::disable(Module module) noexcept {
    Modules old=modules(),next;
    do {next=old;next.disable(module);}
    while(!state->requested.compare_exchange_weak(old,next,std::memory_order_relaxed));
}
ModuleReport Simulation::lastReport()const noexcept { return state->report; }
void Simulation::reset() {
    if(state->running)throw std::logic_error("cannot reset during submission");
    state->discard();
}

StepInfo Simulation::step(Frame f,std::span<const Pose> poses,Submit submit,void* context) {
    return stepWith(modules(),f,poses,submit,context);
}
StepInfo Simulation::stepWith(Modules snapshot,Frame f,std::span<const Pose> poses,Submit submit,void* context) {
    if(state->running)throw std::logic_error("recursive simulation step");
    state->running=true;
    try {
        const auto info=state->step(snapshot,f,poses,submit,context);
        state->running=false;
        return info;
    } catch(...) {
        state->discard();
        state->running=false;
        throw;
    }
}
} // namespace surface
