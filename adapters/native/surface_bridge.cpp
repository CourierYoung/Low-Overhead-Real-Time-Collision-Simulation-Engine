#include "surface_bridge.h"
#include <surface/host.hpp>
#include <surface/local_fit.hpp>
#include <surface/secondary_motion.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {
using namespace surface;
static_assert(sizeof(ScVec)==12 && sizeof(ScStats)==40 && sizeof(ScCapsule)==40 &&
              sizeof(ScFit)==20 && sizeof(ScNode)==8 && sizeof(ScEdge)==8 && sizeof(ScFace)==12);
static_assert(sizeof(ScChannel)==44 && sizeof(ScDrive)==88 && sizeof(ScMotion)==48);

struct Detail {
    LocalFit solver;
    std::vector<Vec3> points;
    std::vector<VertexOffset> moving;
    // Limit fitting to active vertices and their immediate neighbors.
    std::vector<std::size_t> starts;
    std::vector<U> neighbors;

    Detail(U size,const ScFace* src,U count):points(size),starts(std::size_t(size)+1) {
        std::vector<Face> faces;
        faces.reserve(count);
        for(U f=0;f<count;++f) {
            auto [a,b,c]=src[f];
            if(a>=size || b>=size || c>=size)throw std::invalid_argument("face");
            // Both host-to-core axis permutations reverse the winding order.
            faces.push_back({a,c,b});
            for(U i:faces.back().i)starts[i+1]+=2;
        }
        solver.bind(size,faces);
        for(std::size_t i=1;i<starts.size();++i)starts[i]+=starts[i-1];
        neighbors.resize(starts.back());
        auto cursor=starts;
        for(const auto& f:faces)
            for(U i:f.i)for(U j:f.i)if(i!=j)neighbors[cursor[i]++]=j;
    }
};

struct Control {
    SecondaryMotion spring;
    Id lastBatch{};
};

struct Binding {
    Shape shape;
    std::vector<Vec3> points, normals;
    std::vector<ScVec> output;
    std::unique_ptr<Detail> detail;
    std::unordered_map<Id,Control> controls;
    Id owner{};
    bool staged{};
};

Modules translateFlags(U flags) noexcept {
    auto result=Modules::coreOnly();
    for(const auto [bit,module]:{
        std::pair{SC_SOFT,Module::SoftBody}, {SC_SPREAD,Module::PressureSpread},
        {SC_DAMPING,Module::Damping}, {SC_DISTANCE,Module::DistanceConstraints},
        {SC_PARALLEL,Module::Parallel}, {SC_TIMING,Module::Timing},
        {SC_SAMPLING,Module::Sampling}})
        if(flags & bit)result.enable(module);
    return result;
}

// Keep exceptions inside the C API. Prepare bindings and inputs locally before publishing them.
template<class F> int protect(F&& operation) noexcept {
    try { return operation(); }
    catch(const std::invalid_argument&) { return SC_INVALID; }
    catch(...) { return SC_INTERNAL; }
}
} // namespace

struct ScWorld {
    explicit ScWorld(U host):unity(host==SC_UNITY),scale(unity?1.f:.01f) {}
    bool unity;
    float scale;
    Simulation core;
    std::unordered_map<Id,Binding> shapes;
    std::vector<Pose> poses;
    bool solved{};
    Frame frame{};
    Id batch{};

    // The core uses right, forward, up. Each axis swap is its own inverse. Normals are unitless.
    Vec3 axes(ScVec v) const noexcept {
        return unity?Vec3{v.x,v.z,v.y}:Vec3{v.y,v.x,v.z};
    }
    Vec3 input(ScVec v) const noexcept { return axes(v)*scale; }
    ScVec output(Vec3 v) const noexcept {
        const auto p=axes({v.x(),v.y(),v.z()})/scale;
        return {p.x(),p.y(),p.z()};
    }
    void clearBatch() noexcept {
        for(const auto& p:poses)shapes.find(p.instance)->second.staged=false;
        poses.clear();
        solved=false;
    }
    static bool receive(void* ctx,std::span<const Result> results) {
        auto& w=*static_cast<ScWorld*>(ctx);
        if(results.size()!=w.poses.size())return false;
        for(const auto& result:results) {
            auto& binding=w.shapes.at(result.instance);
            if(!binding.staged || result.offsets.size()!=binding.output.size())return false;
            for(std::size_t i=0;i<result.offsets.size();++i) {
                const auto& v=result.offsets[i].xyz;
                binding.output[i]=w.output({v[0],v[1],v[2]});
            }
        }
        return true;
    }
};

extern "C" {
uint32_t SC_CALL sc_version(void) { return SC_ABI; }

ScWorld* SC_CALL sc_create(U host) {
    if(host!=SC_UNITY && host!=SC_UNREAL)return nullptr;
    try { return new ScWorld(host); } catch(...) { return nullptr; }
}

void SC_CALL sc_destroy(ScWorld* w) { delete w; }

int SC_CALL sc_reset(ScWorld* w) {
    if(!w)return SC_INVALID;
    return protect([&] {
        w->clearBatch();
        w->core.reset();
        for(auto& entry:w->shapes)entry.second.controls.clear();
        w->frame={};
        w->batch=0;
        return SC_OK;
    });
}

int SC_CALL sc_bind(ScWorld* w,Id instance,const ScNode* nodes,U count,
                    const ScEdge* edges,U edgeCount) {
    if(!w || !instance || !nodes || !count || count>=65535 || (edgeCount && !edges))
        return SC_INVALID;
    if(w->solved || !w->poses.empty())return SC_STATE;
    return protect([&]() -> int {
        Mesh mesh;
        mesh.attr.reserve(count);
        for(U i=0;i<count;++i) {
            const auto n=nodes[i];
            mesh.attr.push_back({n.radius*w->scale,n.inverse_mass});
        }
        mesh.edges.reserve(edgeCount);
        for(U i=0;i<edgeCount;++i) {
            const auto [a,b]=edges[i];
            if(a>=count || b>=count || a==b)return SC_INVALID;
            mesh.edges.push_back({a,b});
        }
        Binding next;
        next.shape=prepare(std::move(mesh));
        next.points.resize(count);
        next.normals.resize(count);
        next.output.resize(count);
        w->shapes.insert_or_assign(instance,std::move(next));
        return SC_OK;
    });
}

int SC_CALL sc_unbind(ScWorld* w,Id instance) {
    if(!w || !instance)return SC_INVALID;
    if(w->solved || !w->poses.empty())return SC_STATE;
    return protect([&] { return w->shapes.erase(instance)?SC_OK:SC_UNKNOWN; });
}

int SC_CALL sc_stage(ScWorld* w,Id owner,Id instance,const ScVec* positions,
                     const ScVec* normals,U count) {
    if(!w || !owner || !instance || !positions || !normals)return SC_INVALID;
    if(w->solved)return SC_STATE;
    return protect([&]() -> int {
        auto it=w->shapes.find(instance);
        if(it==w->shapes.end())return SC_UNKNOWN;
        auto& b=it->second;
        if(b.staged)return SC_STATE;
        if(count!=b.points.size())return SC_COUNT;
        for(U i=0;i<count;++i) {
            const auto p=w->input(positions[i]);
            const auto n=w->axes(normals[i]);
            const float len=n.norm();
            if(!p.allFinite() || !std::isfinite(len))return SC_INVALID;
            b.points[i]=p;
            b.normals[i]=len>1.e-8f?n/len:Vec3{};
        }
        w->poses.push_back({owner,instance,b.shape,b.points,b.normals});
        if(b.owner!=owner)b.controls.clear();
        b.owner=owner;
        b.staged=true;
        return SC_OK;
    });
}

int SC_CALL sc_solve(ScWorld* w,Id session,Id tick,Id capturedNs,float dt,U flags,ScStats* stats) {
    if(!w || !stats || !session || !tick || !capturedNs || !(dt>=0) || !std::isfinite(dt) ||
       (flags & ~static_cast<U>(SC_DEFAULT_FLAGS)))return SC_INVALID;
    if(w->solved)return SC_STATE;
    *stats={};
    return protect([&]() -> int {
        const Frame frame{session,tick,capturedNs,dt};
        auto result=stepHost(w->core,{true,true,false,true},translateFlags(flags),frame,
                             w->poses,ScWorld::receive,w);
        if(result.state!=HostState::Accepted)return SC_INTERNAL;
        const auto& s=result.step;
        *stats={s.detectNs,s.solveNs,s.totalNs,s.contacts,s.activeEdges,
                s.maxDepth/w->scale,s.maxOffset/w->scale};
        w->frame=frame;
        ++w->batch;
        w->solved=true;
        return SC_OK;
    });
}

int SC_CALL sc_read(ScWorld* w,Id instance,ScVec* offsets,U count) {
    if(!w || !offsets || !instance)return SC_INVALID;
    if(!w->solved)return SC_STATE;
    return protect([&]() -> int {
        auto it=w->shapes.find(instance);
        if(it==w->shapes.end() || !it->second.staged)return SC_UNKNOWN;
        const auto& src=it->second.output;
        if(count!=src.size())return SC_COUNT;
        std::copy(src.begin(),src.end(),offsets);
        return SC_OK;
    });
}

int SC_CALL sc_finish(ScWorld* w,int accepted) {
    if(!w || (accepted!=0 && accepted!=1))return SC_INVALID;
    if(!accepted)return sc_reset(w);
    if(!w->solved)return SC_STATE;
    for(const auto& p:w->poses) {
        auto& controls=w->shapes.find(p.instance)->second.controls;
        if(!controls.empty())std::erase_if(controls,[&](const auto& v) {
            return v.second.lastBatch!=w->batch;
        });
    }
    w->clearBatch();
    return SC_OK;
}

int SC_CALL sc_faces(ScWorld* w,Id instance,const ScFace* faces,U count) {
    if(!w || !instance || (count && !faces))return SC_INVALID;
    if(w->solved || !w->poses.empty())return SC_STATE;
    return protect([&]() -> int {
        auto it=w->shapes.find(instance);
        if(it==w->shapes.end())return SC_UNKNOWN;
        auto& b=it->second;
        if(count>4*b.points.size()+1024)return SC_COUNT;
        if(!count)b.detail.reset();
        else b.detail=std::make_unique<Detail>(U(b.points.size()),faces,count);
        return SC_OK;
    });
}

int SC_CALL sc_fit(ScWorld* w,Id instance,const ScCapsule* capsule,const U* active,U activeCount,
                   ScVec* offsets,U count,ScFit* fit) {
    if(!w || !instance || !capsule || !fit || !offsets || (activeCount && !active))return SC_INVALID;
    if(!w->solved)return SC_STATE;
    *fit={};
    if(activeCount>4096)return SC_BUDGET;
    return protect([&]() -> int {
        auto it=w->shapes.find(instance);
        if(it==w->shapes.end() || !it->second.staged)return SC_UNKNOWN;
        auto& b=it->second;
        if(!b.detail)return SC_STATE;
        if(count!=b.points.size() || activeCount>count)return SC_COUNT;
        auto& d=*b.detail;
        d.moving.clear();
        // Write the corrected neighbor poses first, then fill in the active vertices to avoid applying offsets twice.
        std::size_t lookups=0;
        for(U k=0;k<activeCount;++k) {
            const auto i=active[k];
            if(i>=count)return SC_INVALID;
            lookups+=d.starts[i+1]-d.starts[i];
            if(lookups>6ull*capsule->max_faces)return SC_BUDGET;
            for(auto j=d.starts[i];j<d.starts[i+1];++j) {
                auto index=d.neighbors[j];
                d.points[index]=b.points[index]+w->input(offsets[index]);
            }
        }
        for(U k=0;k<activeCount;++k) {
            const auto i=active[k];
            d.points[i]=b.points[i];
            d.moving.push_back({i,w->input(offsets[i])});
        }
        auto choice=Modules::coreOnly();
        choice.enable(Module::LocalFit);
        const Capsule shape{w->input(capsule->start),w->input(capsule->end),capsule->radius*w->scale};
        LocalFitOptions options;
        options.maxVertices=4096;
        options.maxFaces=capsule->max_faces;
        options.passes=capsule->passes;
        options.maxCorrection=capsule->max_correction*w->scale;
        const auto report=d.solver.fit(choice,d.points,d.moving,shape,options);
        if(report.state==FitState::BudgetLimit)return SC_BUDGET;
        if(report.state!=FitState::Ready && report.state!=FitState::Limited)return SC_INVALID;
        for(const auto& v:report.offsets) {
            if(!(v.delta/w->scale).allFinite())return SC_INVALID;
        }
        for(const auto& v:report.offsets)offsets[v.vertex]=w->output(v.delta);
        *fit={U(report.faces),U(report.changed),float(report.depthBefore/w->scale),
              float(report.depthAfter/w->scale),float(report.maxCorrection/w->scale)};
        return SC_OK;
    });
}
int SC_CALL sc_motion(ScWorld* w,Id instance,Id control,U flags,const ScDrive* drive,ScMotion* result) {
    if(!w || !instance || !control || !drive || !result ||
       (flags & ~static_cast<U>(SC_LINEAR | SC_ANGULAR)))return SC_INVALID;
    if(!w->solved)return SC_STATE;
    *result={};
    return protect([&]() -> int {
        auto it=w->shapes.find(instance);
        if(it==w->shapes.end() || !it->second.staged)return SC_UNKNOWN;
        auto& slot=it->second.controls[control];
        if(slot.lastBatch!=w->batch && slot.lastBatch+1!=w->batch)slot.spring.reset();
        // Use host-local axes throughout. Keep linear inputs and outputs in the same host units.
        // Keep rotation vectors in those axes to avoid treating them as world positions.
        auto input=[](ScVec v){return Vec3{v.x,v.y,v.z};};
        auto output=[](Vec3 v){return ScVec{v.x(),v.y(),v.z()};};
        auto channel=[&](const ScChannel& s) {
            return MotionChannel{s.frequency_hz,s.damping_ratio,input(s.lower),input(s.upper),
                                 input(s.acceleration)};
        };
        auto settings=Modules::coreOnly();
        MotionInput values{};
        if(flags & SC_LINEAR) {
            settings.enable(Module::LinearMotion);
            values.linear=channel(drive->linear);
        }
        if(flags & SC_ANGULAR) {
            settings.enable(Module::AngularMotion);
            values.angular=channel(drive->angular);
        }
        const auto r=slot.spring.update(settings,w->frame,{w->frame.session,instance,control},values);
        if(r.state==MotionState::Invalid || r.state==MotionState::OutOfOrder)return SC_INVALID;
        slot.lastBatch=w->batch;
        *result={output(r.translation),output(r.rotation),output(r.linearVelocity),output(r.angularVelocity)};
        return SC_OK;
    });
}
} // extern "C"
