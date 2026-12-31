#pragma once
#include "rig.hpp"

namespace surface {
// Pre-contact guidance and the solver must use the same current surface landmarks.
// The accessor reads either a borrowed pose or the solver's captured nodes.
template<class At>
inline V sectionPoint(Cut e,const At& at){
    return at(e.a)*(1-e.t)+at(e.b)*e.t;
}

struct Aperture {
    Body* body{};
    V pivot=V::Zero(),x=V::Zero(),y=V::Zero();
    float size{},restSpan{};
    bool valid=false;
    void build(Body& receiver){
        fit(*receiver.rig,[&](U i){return receiver.v[i].p;});
        body=&receiver;
    }
    template<class At>
    void fit(const Rig& r,At at){
        *this={};
        if(r.outer.empty())return;
        // Centre, width and direction come from the visible loop in the
        // current pose. A denser cut further inside must not steer this fit.
        for(U i:r.outer)pivot+=at(i);
        pivot/=float(r.outer.size());
        for(U i:r.outer){
            const float d=(at(i)-pivot).squaredNorm();
            restSpan+=d;size=std::max(size,d);
        }
        size=std::sqrt(size);
        restSpan=std::sqrt(restSpan/float(r.outer.size()));
        for(U i:r.brace){
            const V p=at(i)-pivot;
            x+=r.attr[i].bx*p;
            y+=r.attr[i].by*p;
        }
        y=unit(y);
        x=unit(x-y.dot(x)*y);
        valid=x.squaredNorm()>.9f && y.squaredNorm()>.9f;
    }
};

struct RearFrame {
    Body* body{};
    V pivot=V::Zero(),axis=V::Zero(),right=V::Zero(),guard=V::Zero();
    float scale{};
    bool valid=false;
    void build(Body& b){
        if(b.frontPair)*this={};
        else fit(b.rig->rear,[&](U i){return b.v[i].p;});
        body=&b;
    }
    template<class At>
    void fit(const RearPatch& p,At at){
        *this={};
        if(p.ring.empty())return;
        for(U i:p.ring)pivot+=at(i);
        pivot/=float(p.ring.size());
        if(!p.guard.empty()){
            for(U i:p.guard)guard+=at(i);
            guard/=float(p.guard.size());
        }
        V y=V::Zero();
        for(size_t i=0;i<p.halo.size();++i){
            const V d=at(p.halo[i])-pivot;
            right+=p.fit[i].x*d;y+=p.fit[i].y*d;
        }
        V cross=right.cross(y);
        scale=std::sqrt(cross.norm());
        if(!(scale>.15f && scale<5.f))return;
        axis=unit(cross);right=unit(right);
        valid=axis.squaredNorm()>.9f && right.squaredNorm()>.9f;
    }
};
} // namespace surface
