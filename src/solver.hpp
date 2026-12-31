#pragma once
#include "contact_geometry.hpp"
#include "distance_constraint.hpp"
#include "contact_faces.hpp"
#include <chrono>

namespace surface {
struct Stats {
    ModuleReport report;
    bool on(Module m) const { return report.effective.enabled(m); }
    Parallelism parallel(){return {on(Module::Parallel),report.executed};}
    void ran(Module m) { report.executed.enable(m); }
    using Clock=std::chrono::steady_clock;
    Clock::time_point stamp()const{
        return on(Module::Timing)?Clock::now():Clock::time_point{};
    }
    Id elapsed(Clock::time_point start)const{
        return std::chrono::duration_cast<std::chrono::nanoseconds>(stamp()-start).count();
    }
    U touches{},contacts{},pairs{},rings{},loaded{},moving{};
    U fitted{},lips{},protectedSkin{};
    U rearPoints{},rearSlots{};
    float rearRadius{},rearError{},rearBlend{};
    U heldFront{};
    U seamFaces{},seamSlots{},seamLimited{},rimLimited{},seamJobs{},seamThreads{};
    Id seamNs{};
    Id separateNs{};
    Id applyNs{},stepNs{},scatterNs{},rearNs{},observeNs{};
    Id liftNs{};
    U liftBlocks{},liftRows{};
    float finalMotion{},drawStep{};
    U comparable{},probePoints{},tickStride{};
    U outerRays{},outerHits{},skinPushed{},beyondOldTravel{};
    float seamPeak{},outerAdvance{},minWidth{1.e9f},maxWidth{};
    float depth{},opening{},peak{},jump{},fitError{},fitMin{1.e9f},fitMax{};
};
inline bool overlaps(const V& a,const V& b,const V& c,const V& d,float margin){
    return (a-d).maxCoeff()<margin && (c-b).maxCoeff()<margin;
}

// Resample each cross-section from current skinned edge witnesses. Strip
// translation and keep its angular footprint even under nonuniform scaling.
struct Section {
    V center=V::Zero();
    std::array<V,spokes> side;
    std::array<Cut,spokes> witness;
    float reach{};
    float radius(const V& direction)const{
        float r=0;
        for(const auto& a:side)r=std::max(r,direction.dot(a));
        return r;
    }
};
struct Rail {
    Body* tool{};
    std::vector<Section> rings;
    V low=V::Zero(),high=V::Zero();
    float extent{};
    void build(Body& gear,bool posed=false){
        tool=&gear;
        extent=0;
        const auto& q=gear.rig->samples;
        auto at=[&](U i)->V{
            V p=gear.v[i].p;
            if(posed)p+=point(gear.draw[gear.rig->slots[i]].xyz);
            return p;
        };
        rings.assign(q.size()/spokes,Section{});
        for(size_t k=0;k<rings.size();++k){
            auto& s=rings[k];
            for(U j=0;j<spokes;++j){
                const Cut e=q[spokes*k+j];
                s.witness[j]=e;
                s.side[j]=sectionPoint(e,at);
                s.center+=s.side[j];
            }
            s.center/=float(spokes);
            if(!k)low=high=s.center;
            low=low.cwiseMin(s.center);high=high.cwiseMax(s.center);
            for(auto& a:s.side){
                a-=s.center;
                s.reach=std::max(s.reach,a.norm());
            }
            extent=std::max(extent,s.reach);
        }
    }
    struct Slice {
        V center=V::Zero(),axis=V::Zero();
        float t{},axial{},reach{};
        U k{};
        bool live=false;
        bool parallel=false;
    };
    Slice nearest(const V& p)const{
        Slice s{};
        float best=std::numeric_limits<float>::max();
        for(U k=0;k+1<rings.size();++k){
            const auto& a=rings[k];const auto& b=rings[k+1];
            const V axis=b.center-a.center;
            float len=axis.squaredNorm();
            if(len<1.e-12f)continue;
            const float u=(p-a.center).dot(axis)/len;
            const float t=sat(u);
            const V center=a.center+t*axis;
            const float score=(center-p).squaredNorm();
            if(score>=best)continue;
            best=score;
            const float length=std::sqrt(len);
            const float axial=((k==0 && u<0)||(k+2==rings.size() && u>1))?
                std::abs(t-u)*length:0;
            s={center,axis/length,t,axial,a.reach*(1-t)+b.reach*t,k,true};
        }
        return s;
    }
    // A closest centreline can change segment when the surface is moved
    // outward around a bend. Use planes transverse to one local tangent so a
    // contact stays on the same section before and after a radial correction.
    Slice plane(const V& p,const Slice& frame)const{
        U k=frame.k;
        const V& n=frame.axis;
        auto height=[&](U j){return (rings[j].center-p).dot(n);};
        while(k && height(k)>0 && height(k-1)<height(k))--k;
        while(k+2<rings.size() && height(k+1)<0 && height(k+2)>height(k+1))++k;
        const float z=height(k),span=height(k+1)-z;
        if(span<1.e-6f)return nearest(p);
        const float t=sat(-z/span);
        const auto& a=rings[k];const auto& b=rings[k+1];
        return {a.center+t*(b.center-a.center),n,t,std::abs(z+t*span),
                a.reach*(1-t)+b.reach*t,k,true,true};
    }
    float radius(const Slice& s,const V& d)const{
        // Interpolate radial samples on opposite sides of the query ray.
        // A support function alone reports the width of a tangent plane
        // and can be much too large on a non-circular section.
        const auto& a=rings[s.k];const auto& b=rings[s.k+1];
        const V tangent=s.axis.cross(d);
        float neg=2, pos=2, left=0,right=0;
        for(U j=0;j<spokes;++j){
            V v=a.side[j]+s.t*(b.side[j]-a.side[j]);
            if(s.parallel){
                auto side=[&](U k)->V{return rings[k].center+rings[k].side[j]-s.center;};
                auto height=[&](U k){return side(k).dot(s.axis);};
                U k=s.k;
                while(k && height(k)>0 && height(k-1)<height(k))--k;
                while(k+2<rings.size() && height(k+1)<0 && height(k+2)>height(k+1))++k;
                const V x=side(k),u=side(k+1)-x;
                const float span=u.dot(s.axis);
                if(span>1.e-6f)v=x+sat(-x.dot(s.axis)/span)*u;
            }
            const float along=v.dot(d);
            if(along<=1.e-7f)continue;
            const float cross=v.dot(tangent);
            const float r=std::sqrt(along*along+cross*cross);
            const float t=cross/(r+along);
            if(std::abs(t)<1.e-5f)return r;
            if(t<0 && -t<neg){neg=-t;left=r;}
            if(t>0 && t<pos){pos=t;right=r;}
        }
        if(neg<.70f && pos<.70f)return (left*pos+right*neg)/(neg+pos);
        return (1-s.t)*a.radius(d)+s.t*b.radius(d);
    }
    // A reaction on the deformable cross-section is spread onto the same
    // nodes that carry the fully rendered mesh. Probes are not display nodes.
    void react(const Slice& s,const V& dir,float pressure){
        for(U j=0;j<2;++j){
            const auto& ring=rings[s.k+j];
            float span=j?s.t:1.f-s.t;
            if(span<.01f)continue;
            for(U i=0;i<spokes;++i){
                float dot=unit(ring.side[i]).dot(dir);
                if(dot<=.45f)continue;
                const auto& edge=ring.witness[i];
                auto apply=[&](U endpoint,float w){
                    const auto& row=tool->rig->transfer[tool->rig->slots[endpoint]];
                    for(U t=0;t<4;++t)if(row.w[t]){
                        U index=row.node[t];
                        float p=span*dot*dot*w*row.w[t]/255.f;
                        if(p>0)tool->v[index].add(-dir*pressure,p);
                    }
                };
                apply(edge.a,1-edge.t);apply(edge.b,edge.t);
            }
        }
    }
};

inline V radial(const V& v,const V& axis){return v-axis.dot(v)*axis;}

struct Contact {
    Aperture rim;
    Rail* rail{};
    Rail::Slice frame;
    float fit{},score{-1},fitAcross{},fitPast{},fitFacing{};
    void select(Rail& candidate,bool pressureOnly=false){
        if(!rim.valid || candidate.rings.size()<2 ||
           !overlaps(rim.pivot,rim.pivot,candidate.low,candidate.high,candidate.extent+rim.size+.06f))
            return;
        const auto mid=candidate.nearest(rim.pivot);
        if(!mid.live)return;
        const V off=radial(rim.pivot-mid.center,mid.axis);
        const V dir=off.squaredNorm()>1.e-10f?unit(off):unit(radial(rim.x,mid.axis));
        const float width=candidate.radius(mid,dir);
        if(width<.00001f)return;
        const float across=off.norm()/width;
        const float past=mid.axial/width;
        const float facing=std::abs(mid.axis.dot(rim.x.cross(rim.y)));
        const float through=pressureOnly?0.f:smooth((1-across)/.36f)*smooth(1-past/.32f)*smooth((facing-.12f)/.40f);
        // One section drives both banks. A second actor can still touch the
        // exterior in the ordinary broad phase, but cannot average two axes.
        const float rank=through+1.f/(1+across+past);
        if(rank>score){score=rank;fit=through;rail=&candidate;
            fitAcross=across;fitPast=past;fitFacing=facing;}
    }
    void reaction()const{
        const auto& skin=*rim.body;
        for(U i:skin.rig->outer){
            const auto& v=skin.v[i];
            const auto s=rail->nearest(v.p);
            if(!s.live||s.reach<1.e-5f)continue;
            const auto& a=skin.rig->attr[i];
            const V here=radial(v.p-s.center,s.axis);
            V d=unit(radial(rim.x*a.dx+rim.y*a.dy,s.axis));
            if(fit<=0)d=unit(here);
            if(d.squaredNorm()<.5f)continue;
            const float width=rail->radius(s,d), push=width-here.norm();
            if(push<=0)continue;
            const float contact=smooth(1-s.axial/std::max(.001f,.42f*s.reach));
            if(contact>0)rail->react(s,d,std::min(.024f*width,.10f*push)*contact);
        }
    }
    void reference(){
        frame=rail->nearest(rim.pivot);
        if(!frame.live){fit=0;return;}
        auto& rings=rail->rings;
        U before=frame.k>1?frame.k-2:0;
        U after=std::min(U(rings.size()-1),frame.k+3);
        V tangent=unit(rings[after].center-rings[before].center);
        if(tangent.dot(frame.axis)>.75f)frame.axis=tangent;
    }
    Rail::Slice section(const V& point)const{
        return fit>0?rail->plane(point,frame):rail->nearest(point);
    }
    // Keep neighbouring skin above the fitted edge. The gap is zero at
    // the edge itself. Both the band width and the space made for folds
    // follow the current local radius and this actor's animated opening.
    float skinRise(float path,float radius)const{
        if(path<=0 || radius<=1.e-5f)return 0;
        const float growth=smooth(1.f-.74f*rim.restSpan/radius);
        const float span=radius*(.21f+.30f*growth);
        const float d=path*span/std::sqrt(path*path+span*span);
        return (std::sqrt(radius*radius+d*d)-radius)*(.28f+.72f*growth)
            *smooth(1.f-path/(1.8f*radius));
    }
    // Rendered equipment has already been solved and scattered. Size the
    // receiver from its updated witnesses, including the actual reaction.
    void apply(Stats& stats)const{
        Body& skin=*rim.body;
        const auto& r=*skin.rig;
        // core contains disjoint node indices in increasing order. Reading the
        // fitted rail is safe here, after all reactions have been applied.
        struct alignas(64) Partial { U rings{},lips{},touches{};float depth{},opening{}; };
        constexpr size_t batchSize=384;
        const size_t count=r.core.size();
        const size_t batches=std::min<size_t>(8,(count+batchSize-1)/batchSize);
        if(!batches)return;
        Partial out[8]{};
        auto work=[&](size_t j){
        auto& stats=out[j];
        for(size_t n=count*j/batches;n<count*(j+1)/batches;++n){
            const U i=r.core[n];
            const auto& a=r.attr[i];
            auto& v=skin.v[i];
            const auto s=section(v.p);
            if(!s.live||s.reach<1.e-5f)continue;
            const V here=radial(v.p-s.center,s.axis);
            const float existing=here.norm();
            const V guide=unit(radial(a.dx*rim.x+a.dy*rim.y,s.axis));
            if(guide.squaredNorm()<.5f)continue;
            const V outward=existing>1.e-5f?unit(here):guide;
            const float cap=smooth(1-s.axial/std::max(.001f,.42f*s.reach));
            const bool contour=a.special>0;
            // A shared contact weight avoids tearing when some original rim
            // points lie outside the equipment or beyond its last section.
            const float closed=fit*(contour?1.f:cap);
            if(cap<=0 && closed<=0)continue;
            const float blend=std::max(closed,smooth(1-existing/std::max(.0001f,.66f*s.reach)));
            V direction=unit(outward*(1-blend)+guide*blend);
            if(direction.squaredNorm()<.5f)direction=guide;
            const float width=rail->radius(s,direction);
            if(width<1.e-5f)continue;
            const float push=width-existing;
            const float local=cap*smooth(push/std::max(.001f,.12f*width));
            const float force=contour?std::max(closed,local):local;
            if(force<=0)continue;
            // Match the animated axis at each point's own depth. Keep a tiny
            // clearance for the straight polygon edges between samples.
            const float surface=width+.00020f+skinRise(r.exterior[i],width)*closed;
            const V shift=(direction*surface-here)*force;
            v.add(shift,1.f);
            if(contour){
                v.fit=closed;
                if(a.special>.75f)++stats.rings;else ++stats.lips;
                stats.opening=std::max(stats.opening,width);
            }
            ++stats.touches;
            stats.depth=std::max(stats.depth,push);
        }
        };
        stats.parallel().run(batches,work);
        for(size_t i=0;i<batches;++i){
            stats.rings+=out[i].rings;stats.lips+=out[i].lips;stats.touches+=out[i].touches;
            stats.depth=std::max(stats.depth,out[i].depth);stats.opening=std::max(stats.opening,out[i].opening);
        }
    }
    // After lifting the displacement, keep the adjacent strip from folding
    // through the matched contour. Only connected, nearby tissue is eligible.
    void support(Node& v,const V& field,float path,Stats& stats)const{
        if(fit<=0||field.squaredNorm()<1.e-10f)return;
        const V proposed=v.p+v.goal;
        if(!overlaps(proposed,proposed,rail->low,rail->high,rail->extent+.001f))return;
        const auto s=section(proposed);
        if(!s.live||s.reach<1.e-5f||s.axial>=.30f*s.reach)return;
        const V here=radial(proposed-s.center,s.axis);
        if(here.squaredNorm()>=1.44f*s.reach*s.reach)return;
        const V dir=here.squaredNorm()>1.e-9f?unit(here):unit(radial(field,s.axis));
        if(dir.squaredNorm()<.5f)return;
        const float width=rail->radius(s,dir);
        const float gap=width+.00020f+skinRise(path,width)-here.norm();
        if(gap<=0)return;
        const float pressure=fit*smooth(1-s.axial/(.30f*s.reach));
        v.goal+=dir*(gap*pressure);
        v.fit=pressure;
        ++stats.protectedSkin;
    }
    void measure(Stats& stats)const{
        if(fit<.999f)return;
        auto& skin=*rim.body;
        auto track=[&](U index){
            const auto& v=skin.v[index];
            if(v.fit<.999f)return;
            const V actual=v.p+point(skin.draw[skin.rig->slots[index]].xyz);
            auto s=section(actual);
            if(!s.live)return;
            const V ray=radial(actual-s.center,s.axis);
            const float rest=rail->radius(s,unit(ray));
            if(rest<=1.e-5f)return;
            const float ratio=ray.norm()/rest;
            stats.fitMin=std::min(stats.fitMin,ratio);
            stats.fitMax=std::max(stats.fitMax,ratio);
            stats.fitError=std::max(stats.fitError,std::abs(ray.norm()-rest));
            ++stats.fitted;
        };
        for(U i:skin.rig->rim)track(i);
        for(U i:skin.rig->lip)track(i);
    }
};

#include "rear_fit.hpp"

// Table rebuilt in the current pose. A bucket collision can only add a
// candidate, never a contact. Duplicate buckets are skipped per query.
class BroadPhase {
    static constexpr U buckets=8192;
    std::array<int,buckets> first{};
    struct Item {V p;int next;U id;};
    std::vector<Item> nodes;
    static U hash(int x,int y,int z){
        return ((U(x)*73856093u)^(U(y)*19349663u)^(U(z)*83492791u))&(buckets-1);
    }
    static int cell(float v){return int(std::floor(std::clamp(v,-10000.f,10000.f)/.055f));}
public:
    void press(Body& a,Body& b,Stats& stats,bool sameOwner){
        const bool deform=stats.on(Module::SoftBody);
        const bool moveA=deform && (a.lane!=Role::Probe || stats.on(Module::Reaction));
        const bool moveB=deform && (b.lane!=Role::Probe || stats.on(Module::Reaction));
        if(!overlaps(a.low,a.high,b.low,b.high,.004f))return;
        ++stats.pairs;
        first.fill(-1);nodes.clear();nodes.reserve(b.rig->contact.size());
        float reach=0;
        for(U j:b.rig->contact){
            const auto& n=b.v[j];
            if(!overlaps(n.p,n.p,a.low,a.high,.107f) || n.n.squaredNorm()<.5f)continue;
            const V c=n.p-n.n*n.reach;
            U key=hash(cell(c.x()),cell(c.y()),cell(c.z()));
            nodes.push_back({c,first[key],j});
            first[key]=int(nodes.size()-1);
            reach=std::max(reach,n.reach);
        }
        if(nodes.empty())return;
        for(U i:a.rig->contact){
            auto& v=a.v[i];
            const Attr& ma=a.rig->attr[i];
            // Ignore the fixed equipment-to-owner connection. Mobile components
            // can still collide with the surrounding moving body.
            if(sameOwner && ma.special<.20f)continue;
            if(v.n.squaredNorm()<.5f || !overlaps(v.p,v.p,b.low,b.high,.108f))continue;
            const V c=v.p-v.n*v.reach;
            float range=v.reach+reach;
            if(!overlaps(c,c,b.low,b.high,range+reach))continue;
            U previous[125];U count=0; // At most five cells per axis at the maximum radius.
            for(int x=cell(c.x()-range);x<=cell(c.x()+range);++x)
            for(int y=cell(c.y()-range);y<=cell(c.y()+range);++y)
            for(int z=cell(c.z()-range);z<=cell(c.z()+range);++z){
                U key=hash(x,y,z);
                if(first[key]<0)continue;
                if(std::find(previous,previous+count,key)!=previous+count)continue;
                if(count<125)previous[count++]=key;
                for(int q=first[key];q>=0;q=nodes[q].next){
                    const auto& item=nodes[q];auto& w=b.v[item.id];
                    const float gap=v.reach+w.reach;
                    const V d=c-item.p;
                    const float len=d.squaredNorm();
                    if(len>=gap*gap || v.n.dot(w.n)>.05f)continue;
                    const V away=unit(w.n-v.n);
                    const float pd=away.dot(d);
                    const float tangent=std::max(0.f,len-pd*pd);
                    if(tangent>=gap*gap || pd<-.6f*gap)continue;
                    const float depth=std::sqrt(gap*gap-tangent)-pd;
                    if(depth<=.00003f)continue;
                    if(moveA || moveB){
                        const float m=ma.inverseMass/(ma.inverseMass+b.rig->attr[item.id].inverseMass);
                        const float p=std::min(depth,.82f*gap);
                        if(moveA)v.add(away*(p*m),p);
                        if(moveB)w.add(-away*(p*(1-m)),p);
                        if((moveA && a.lane==Role::Probe) || (moveB && b.lane==Role::Probe))
                            stats.ran(Module::Reaction);
                    }
                    ++stats.contacts;
                    stats.depth=std::max(stats.depth,depth);
                }
            }
        }
    }
};

#include "deformation.hpp"

class Solver {
    BroadPhase broad;
    SeamProjector seam;
    std::vector<Rail> rails;
    std::vector<Contact> patches;
    std::vector<RearContact> back;
    std::vector<V> rearOffsets;
    Deformation deformation;
public:
    void detect(const std::vector<Body*>& bodies,Stats& stats){
        patches.clear();back.clear();
        const bool primary=stats.on(Module::Primary);
        const bool secondary=stats.on(Module::Secondary);
        const bool track=stats.on(Module::Continuity);
        const bool deform=stats.on(Module::SoftBody);
        for(Body* b:bodies){
            b->rearNearby=b->rearConfirmed=false;
            b->rearStage=b->finalStage=0;
            b->rearOutput=b->rearDistance=b->rearRoom=0;
            if(!deform){
                b->fittedTool=b->rearTool=0;
                b->history=true;
            }
        }
        rails.resize(primary || secondary ?
            std::count_if(bodies.begin(),bodies.end(),[](const Body* b){return b->lane==Role::Probe;}):0);
        size_t next=0;
        if(!rails.empty())for(Body* b:bodies)if(b->lane==Role::Probe){
            rails[next++].build(*b);
        }
        for(Body* a:bodies)if(a->lane!=Role::Probe && !rails.empty()){
            RearContact rear;
            if(secondary && !a->rig->rear.ring.empty() && !a->frontPair){
                stats.ran(Module::Secondary);
                rear.frame.build(*a);
            }
            Contact patch;
            if(primary && a->lane==Role::Socket){
                stats.ran(Module::Primary);
                patch.rim.build(*a);
            }
            for(auto& rail:rails)if(a->pose.actor!=rail.tool->pose.actor){
                bool nearRear=false;
                const bool recent=track && rear.continuing(rail);
                a->rearNearby|=recent;
                if(rear.frame.valid)rear.select(rail,recent,&patch.rim,&nearRear);
                if(primary && !rear.rail && a->lane==Role::Socket){
                    if(nearRear)++stats.heldFront;
                    else{
                        // Keep actual surface pressure even when a new
                        // front fit would conflict with this pair's rear.
                        patch.select(rail,recent);
                        if(recent)++stats.heldFront;
                    }
                }
            }
            if(rear.rail){
                if(deform)back.push_back(rear);
                else{
                    a->rearTool=rear.rail->tool->pose.instance;
                    a->rearConfirmed=rear.strong && rear.strength>.1f;
                    a->rearOutput=rear.strength;
                }
                continue;
            }
            // Independent actors have no declared front interaction. On a
            // receiver with both apertures, a passing overlap can look like
            // a weak partial fit at the wrong one. Require a clear fit for
            // this inference only; keep ordinary pressure and all declared
            // contacts intact.
            if(patch.rail && rear.frame.valid && !patch.rail->tool->frontPair &&
               patch.fit>0 && patch.fit<1.f){
                const float evidence=patch.fit;
                patch.fit*=smooth((evidence-.60f)/.40f);
                if(!patch.fit)++stats.heldFront;
            }
            if(patch.rail){
                if(!deform){
                    if(patch.fit>0)a->fittedTool=patch.rail->tool->pose.instance;
                    continue;
                }
                if(stats.on(Module::Reaction)){
                    const auto t=stats.stamp();
                    stats.ran(Module::Reaction);
                    patch.reaction();
                    stats.report.reactionNs+=stats.elapsed(t);
                }
                patches.push_back(patch);
            }
        }
        for(size_t i=0;i<bodies.size();++i)for(size_t j=0;j<i;++j){
            Body* a=bodies[i];Body* b=bodies[j];
            if(b->lane==Role::Probe)std::swap(a,b);
            const bool same=a->pose.actor==b->pose.actor;
            if(same && (a->lane!=Role::Probe || b->lane!=Role::Surface))continue;
            broad.press(*a,*b,stats,same);
        }
    }
    void advance(const std::vector<Body*>& bodies,float dt,Stats& stats){
        const auto parallel=stats.parallel();
        const bool reaction=stats.on(Module::Reaction);
        const bool sample=stats.on(Module::Sampling);
        const bool correct=stats.on(Module::SeamCorrection);
        const bool separate=stats.on(Module::FaceSeparation);
        stats.ran(Module::SoftBody);
        auto solve=[&](Body* b,const Contact* patch,RearContact* rear=nullptr){
            if(!b->history || dt>0){
                b->fittedTool=b->rearTool=0;b->separation={};
                if(patch){const auto t=stats.stamp();patch->apply(stats);stats.applyNs+=stats.elapsed(t);}
                auto stage=stats.stamp();
                deformation.step(*b,dt,stats,patch);
                stats.stepNs+=stats.elapsed(stage);
                stage=stats.stamp();
                b->scatter(parallel);
                stats.scatterNs+=stats.elapsed(stage);
                if(rear){
                    stage=stats.stamp();
                    // Revalidate the crossing on the solved section. No
                    // stale contact survives a release or a pose change.
                    auto* rail=rear->rail;
                    rear->rail=nullptr;rear->score=1.e9f;
                    const auto beforeFit=rear->strength;
                    const bool strongBefore=rear->strong;
                    if(rear->select(*rail,stats.on(Module::Continuity) && rear->continuing(*rail))){
                        rear->strength=std::min(beforeFit,rear->strength);
                        rear->strong&=strongBefore;
                        // Limit only the rise of a freshly solved local fit.
                        // No previous offsets survive withdrawal or a new pose.
                        const auto& pref=b->rearPreference;
                        if(dt>0 && stats.on(Module::Continuity)){
                            const float from=b->rearNearby && pref.matches(b->pose,rail->tool->pose)?
                                pref.blend:0.f;
                            rear->strength=std::min(rear->strength,from+std::min(.38f,32.f*dt));
                        }
                        rear->apply(stats,rearOffsets);
                    }
                    stats.rearNs+=stats.elapsed(stage);
                }
                if(patch){
                    if(patch->fit>0 && patch->frame.live && !b->quiet)
                        b->fittedTool=patch->rail->tool->pose.instance;
                    if(correct || separate){
                        const auto before=stats.stamp();
                        seam.project(*patch,stats,correct,separate,parallel);
                        stats.seamNs+=stats.elapsed(before);
                    }
                    if(sample)patch->measure(stats);
                }
            }
            stats.moving+=b->moved;
            stats.peak=std::max(stats.peak,b->peak);
            stats.jump=std::max(stats.jump,b->jump);
            if(sample && (b->lane==Role::Socket || !b->rig->rear.ring.empty())){
                stats.ran(Module::Sampling);
                const auto t=stats.stamp();
                const auto& r=*b->rig;
                const auto& rearRing=r.rear.ring;
                const size_t n=r.witnesses.size()+rearRing.size();
                // Consecutive submitted meshes may be separated by two simulation ticks.
                // Record the stride, rather than presenting the step as a one-tick delta.
                const auto stride=b->pose.tick-b->prevTick;
                const bool consecutive=b->prevTick && (stride==1 || stride==2) &&
                    b->prevSession==b->pose.session && b->prevWitness.size()==n && dt>0 && dt<.04f;
                stats.tickStride=consecutive?U(stride):0;
                b->prevWitness.resize(n);
                float maxD=0,maxV=0,frontD=0,backD=0;
                for(size_t i=0;i<n;++i){
                    const U witness=i<r.witnesses.size()?r.witnesses[i]:rearRing[i-r.witnesses.size()];
                    const V v=point(b->draw[r.slots[witness]].xyz);
                    if(consecutive){
                        auto& side=i<r.witnesses.size()?frontD:backD;
                        const float d=(v-b->prevWitness[i]).squaredNorm();
                        side=std::max(side,d);
                    }
                    maxV=std::max(maxV,v.squaredNorm());
                    b->prevWitness[i]=v;
                }
                maxD=std::max(frontD,backD);
                stats.drawStep=std::max(stats.drawStep,std::sqrt(maxD));
                stats.finalMotion=std::max(stats.finalMotion,std::sqrt(maxV));
                stats.probePoints+=U(n);
                if(consecutive)stats.comparable+=U(n);
                b->prevTick=dt>0?b->pose.tick:0;b->prevSession=b->pose.session;
                stats.observeNs+=stats.elapsed(t);
            }
        };
        for(auto b:bodies)if(b->lane==Role::Probe){
            if(reaction)solve(b,nullptr);
            else b->history=true;
        }
        if(reaction)for(auto& rail:rails)if(std::any_of(patches.begin(),patches.end(),
            [&](const Contact& p){return p.rail==&rail;}) ||
            std::any_of(back.begin(),back.end(),[&](const RearContact& p){return p.rail==&rail;}))
            rail.build(*rail.tool,true);
        for(auto& p:patches)p.reference();
        for(auto b:bodies)if(b->lane!=Role::Probe){
            const Contact* patch=nullptr;
            for(const auto& p:patches)if(p.rim.body==b){patch=&p;break;}
            RearContact* rear=nullptr;
            for(auto& p:back)if(p.frame.body==b){rear=&p;break;}
            solve(b,patch,rear);
        }
        patches.clear();back.clear();
    }
};
}
