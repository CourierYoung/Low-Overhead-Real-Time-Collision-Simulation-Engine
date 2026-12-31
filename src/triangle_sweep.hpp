#pragma once
#include "rig.hpp"
#include <algorithm>
#include <limits>

namespace surface {
// Translation only, in the current animated pose. The scalar parameter has
// units of metres, not time. Dynamic SAT as described by D. Eberly:
// https://www.geometrictools.com/Documentation/MethodOfSeparatingAxes.pdf
// One closed interval per triangle pair. The same displacement must work
// for every triangle in the connected set, including different tool faces.
struct TranslationWindows {
    using D=Vec3d;
    struct Interval {double begin,end;};
    std::vector<Interval> blocked;
    D direction;
    double span{};
    void reset(const V& dir,float length){
        direction=dir.cast<double>();span=length;blocked.clear();
    }
    // Keep the projection math in a relative double-precision frame.
    // The interval [lo,hi] is closed. Setting both ends to zero tests
    // stationary contact, including shared edges and coplanar overlap.
    static bool overlapWindow(const V* skin,const V* gear,
                              const D& direction,double& lo,double& hi){
        const D base=skin[0].cast<double>();
        const D a=skin[1].cast<double>()-base,b=skin[2].cast<double>()-base;
        const D c=gear[0].cast<double>()-base,e=gear[1].cast<double>()-base,
                f=gear[2].cast<double>()-base;
        const D A[3]={a,b-a,-b},B[3]={e-c,f-e,c-f};
        const D na=a.cross(b),nb=B[0].cross(B[1]);
        // A collapsed face has no interior. Compare area to the local
        // edge scale, so a small but well-shaped triangle remains valid.
        auto valid=[](const D (&edges)[3],const D& normal){
            const double longest2=std::max({edges[0].squaredNorm(),edges[1].squaredNorm(),
                                            edges[2].squaredNorm()});
            const double floor=32.*std::numeric_limits<double>::epsilon()*longest2;
            return normal.squaredNorm()>floor*floor;
        };
        if(!valid(A,na)||!valid(B,nb))return false;
        auto overlap=[&](const D& axis){
            const double a1=a.dot(axis),a2=b.dot(axis);
            const double c0=c.dot(axis),c1=e.dot(axis),c2=f.dot(axis);
            double start=std::min({c0,c1,c2})-std::max({0.,a1,a2});
            double stop=std::max({c0,c1,c2})-std::min({0.,a1,a2});
            const double speed=direction.dot(axis);
            // Also covers a zero axis from two parallel edges.
            if(speed==0.)return start<=0. && stop>=0.;
            if(speed<0.)std::swap(start,stop);
            lo=std::max(lo,start/speed);hi=std::min(hi,stop/speed);
            return lo<=hi;
        };
        if(!overlap(na)||!overlap(nb))return false;
        for(auto& u:A)for(auto& v:B)if(!overlap(u.cross(v)))return false;
        // Additional in-plane axes cover coplanar triangles without having
        // to classify a pair by a hand-chosen angular threshold.
        for(auto& u:A)if(!overlap(na.cross(u)))return false;
        for(auto& v:B)if(!overlap(nb.cross(v)))return false;
        return true;
    }
    bool include(const V* skin,const V* gear){
        double lo=0,hi=span;
        if(!overlapWindow(skin,gear,direction,lo,hi))return false;
        blocked.push_back({lo,hi});
        return true;
    }
    float firstFree(float resolution){
        std::sort(blocked.begin(),blocked.end(),[](const Interval& a,const Interval& b){
            return a.begin<b.begin;
        });
        double travel=0;
        for(const Interval& w:blocked){
            if(w.begin>travel)break;
            if(w.end>=travel)travel=w.end+resolution;
            if(travel>=span)return 0;
        }
        return travel>0 && float(travel)<span?float(travel):0;
    }
};

// Both arguments refer to three vertices in a common coordinate frame.
inline bool trianglesIntersect(const V* a,const V* b){
    double lo=0.,hi=0.;
    return TranslationWindows::overlapWindow(a,b,Vec3d::Zero(),lo,hi);
}
}
