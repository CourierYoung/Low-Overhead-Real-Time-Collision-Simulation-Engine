#pragma once
#include <surface/surface.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <utility>
#ifdef _MSC_VER
#include <ppl.h>
#endif

namespace surface {
using std::size_t;
using std::uint8_t;

// Worker dispatch is recorded once on the calling thread. A dispatch
// is not a measurement of how many OS threads the scheduler used.
struct Parallelism {
    bool enabled;
    Modules& executed;
    template<class Fn>
    void run(size_t count,const Fn& op)const{
#ifdef _MSC_VER
        if(enabled && count>1){
            executed.enable(Module::Parallel);
            concurrency::parallel_for(size_t{0},count,op);
            return;
        }
#endif
        for(size_t i=0;i<count;++i)op(i);
    }
};

struct PoseKey {
    Id actor{}, instance{}, session{}, tick{}, capturedNs{};
    Id activeNs{}; // Separate contact clock. Preserve the source timestamp.
};
inline void require(bool ok,const char* message){
    if(!ok)throw std::invalid_argument(message);
}
inline V point(const float* p){return {p[0],p[1],p[2]};}
inline V unit(const V& v){
    const float n=v.squaredNorm();
    if(n<1.e-13f)return V::Zero();
    return v/std::sqrt(n);
}
inline float sat(float x){return std::clamp(x,0.f,1.f);}
inline float smooth(float x){x=sat(x);return x*x*(3-2*x);}
inline V limited(const V& v,float length){
    float s=v.squaredNorm();
    if(s>length*length)return v*(length/std::sqrt(s));
    return v;
}

struct RearPatch : SecondaryPatch {
    std::vector<U> nodes;
};

// Prepared tables have no references to external buffers or host objects.
struct Rig {
    Role role{};
    RearPatch rear;
    U registered{};
    std::vector<U> slots,core,brace,rim,lip,contact,witnesses;
    std::vector<Attr> attr;
    std::vector<Edge> edges;
    std::vector<Lift> lift;
    bool independentLift{};
    std::vector<Cut> samples;
    std::vector<Blend> transfer;
    std::vector<Face> faces;
    std::vector<float> exterior; // 0 at visible loop, positive on connected skin, -1 elsewhere
    std::vector<U> outer;
    // One incidence table for connected contact islands, built on the
    // initial setup pass. UV aliases already share their witness here.
    std::vector<U> fanStart,fan;
    std::vector<uint8_t> outside; // 0 lining, 1 adjacent skin, 2 visible rim
    void indexFaces(){
        fanStart.assign(slots.size()+1,0);
        outside.resize(faces.size());
        for(U k=0;k<faces.size();++k){
            bool skinFace=true,rimFace=false;
            for(U i:faces[k].i){
                ++fanStart[i+1];
                skinFace&=exterior[i]>=0;
                rimFace|=exterior[i]==0;
            }
            outside[k]=skinFace?(rimFace?2:1):0;
        }
        for(size_t i=1;i<fanStart.size();++i)fanStart[i]+=fanStart[i-1];
        fan.resize(fanStart.back());
        auto cursor=fanStart;
        for(U k=0;k<faces.size();++k)
            for(U i:faces[k].i)fan[cursor[i]++]=k;
    }
    std::vector<Edge> output; // original draw slot, shared seam witness
    explicit Rig(Mesh input);
};

struct Node {
    V p=V::Zero(),n=V::Zero(),load=V::Zero(),goal=V::Zero(),delta=V::Zero(),speed=V::Zero();
    float weight{},reach{},overlap{},fit{};
    void add(const V& shift,float pressure) {
        load+=pressure*shift;
        weight+=pressure;
        overlap=std::max(overlap,shift.norm());
    }
};
struct Separation {
    U edge{},skin{},clearedEdge{},clearedSkin{},kept{},separated{},retried{},rescued{},rescuedFaces{};
    float travel{};
    enum Cause : U { NoAxis, Opposed, FlatEdge, NoBorder, NoTravel,
                     NoInterval, Exhausted, Inverted, OuterHit, NewHit, CauseCount };
    U rejected[CauseCount]{},first{},seed{},face{},slots[3]{},islandSize{};
    float cap{},proposed{},fit{},across{},past{},facing{};
};
// Only a previous committed route may break a tie. Never store an old
// vertex, centre, orientation or solver strength for use on a new pose.
struct RearPreference {
    Id actor{},instance{},session{},other{},tool{},toolSession{},tick{},confirmedNs{};
    float blend{};
    bool matches(const PoseKey& a,const PoseKey& b)const{
        return confirmedNs && a.tick>tick && a.tick-tick<=2 &&
            a.activeNs>=confirmedNs && a.activeNs-confirmedNs<=160000000ull &&
            a.actor==actor && a.instance==instance && a.session==session &&
            b.actor==other && b.instance==tool && b.session==toolSession;
    }
};

struct Body {
    std::shared_ptr<const Rig> rig;
    PoseKey pose{};
    std::vector<Node> v;
    std::vector<Offset> draw;
    std::vector<V> prevWitness;
    Id prevTick{},prevSession{};
    V low=V::Zero(),high=V::Zero();
    Role lane{};
    U moved{};
    Id fittedTool{};
    Id rearTool{};
    RearPreference rearPreference{};
    float rearOutput{};
    U rearStage{},finalStage{};
    float rearDistance{},rearRoom{};
    bool rearNearby{},rearConfirmed{};
    bool frontPair{};
    Separation separation;
    V fittedCenter=V::Zero(),fittedSide=V::Zero();
    float peak{},jump{};
    // Motion may be reset independently of a valid prior pose (module switch).
    bool history{},poseContinues{},quiet=true;
    void clearMotion(){
        rearNearby=rearConfirmed=false;
        rearOutput=0;
        moved=0;peak=jump=0;
        prevTick=prevSession=0;
        history=false;fittedTool=rearTool=0;separation={};
        for(auto& a:v){a.delta.setZero();a.speed.setZero();}
        if(!quiet)std::fill(draw.begin(),draw.end(),Offset{});
        quiet=true;
    }
    void clear(){
        rearPreference={};
        poseContinues=false;
        clearMotion();
    }

    void bind(Shape asset){
        rig=std::move(asset);
        lane=rig->role;
        v.assign(rig->attr.size(),Node{});
        draw.assign(rig->registered,{});
        clear();
    }
    void capture(const Pose& input,const Frame& frame,Id activeNs,bool deform){
        const auto& r=*rig;
        PoseKey key{input.owner,input.instance,frame.session,frame.tick,frame.capturedNs,activeNs};
        if (pose.actor!=key.actor || pose.session!=key.session || frontPair!=input.primaryOnly) clear();
        frontPair=input.primaryOnly;
        pose=key;float maxJump=0;
        low=high=input.positions.front();
        for(U i=0;i<v.size();++i){
            auto& a=v[i];
            const V p=input.positions[i];
            if(history)maxJump=std::max(maxJump,(a.p-p).squaredNorm());
            a.p=p;
            low=low.cwiseMin(p);high=high.cwiseMax(p);
            if(deform){
                a.weight=a.overlap=a.fit=0;
                a.load.setZero();a.goal.setZero();
            }
        }
        if(maxJump>.16f || (frame.dt<=0 && maxJump>1.e-10f))clear();
        poseContinues=history;

        // The adapter supplies the world-space normal directly. Its length
        // carries the local scale, formerly inferred from a transformed probe.
        for (U i:r.contact) {
            const V g=input.normals[i];
            v[i].n=unit(g);
            v[i].reach=r.attr[i].radius*std::clamp(g.norm(),.60f,1.65f);
        }
    }
    void scatter(Parallelism parallel){
        moved=0;peak=0;
        for(auto& a:v){
            require(a.delta.allFinite(),"nonfinite displacement");
            auto size=a.delta.squaredNorm();
            if(size<1.e-12f){a.delta.setZero();continue;}
            ++moved;peak=std::max(peak,size);
        }
        peak=std::sqrt(peak);
        if(!moved){
            if(!quiet)std::fill(draw.begin(),draw.end(),Offset{});
            quiet=true;return;
        }
        quiet=false;
        auto apply=[this](size_t begin,size_t end){
            for(size_t i=begin;i<end;++i){
                const auto& b=rig->transfer[i];
                V result=v[b.node[0]].delta*float(b.w[0]);
                for(U k=1;k<4;++k)if(b.w[k])result+=v[b.node[k]].delta*float(b.w[k]);
                for(U k=0;k<3;++k)draw[i].xyz[k]=result[k]*(1.f/255.f);
            }
        };
        constexpr size_t grain=16384;
        if(!parallel.enabled || draw.size()<grain*2)apply(0,draw.size());
        else parallel.run((draw.size()+grain-1)/grain,[&](size_t j){
            apply(grain*j,std::min(grain*(j+1),draw.size()));
        });
    }
};
}
