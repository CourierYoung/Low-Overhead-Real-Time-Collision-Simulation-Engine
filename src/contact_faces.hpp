#pragma once
#include "rig.hpp"
#include "triangle_sweep.hpp"
#include <chrono>
#include <algorithm>
#include <limits>
#include <thread>
#include <type_traits>

namespace surface {
// A second, purely geometric constraint on the scattered buffers. Uses the
// solved tool for this actor and pose. Never feeds corrections back into the
// damping state and never advances during pause.
class SeamProjector {
    struct Box {
        V lo,hi;
        void reset(){lo=V::Constant(1.e30f);hi=V::Constant(-1.e30f);}
        void add(const V& p){lo=lo.cwiseMin(p);hi=hi.cwiseMax(p);}
        void join(const Box& a,const Box& b){
            lo=a.lo.cwiseMin(b.lo);hi=a.hi.cwiseMax(b.hi);
        }
        bool hits(const Box& q)const{
            return lo[0]<=q.hi[0] && hi[0]>=q.lo[0] && lo[1]<=q.hi[1] &&
                   hi[1]>=q.lo[1] && lo[2]<=q.hi[2] && hi[2]>=q.lo[2];
        }
    };
    struct ToolFace {Box box;V p[3],n;};
    struct Site {
        V base,dir;
        float limit,shift,weight,extra,radius,clearance;
        bool changed;
    };
    static constexpr U group=8;
    std::vector<Box> tree;
    std::vector<V> tool;
    std::vector<ToolFace> tris;
    std::vector<Site> sites;
    struct Result {float shift[3]; bool touched;};
    std::vector<Result> proposals;
    std::vector<std::thread::id> workers;
    U leaves=0;
    template<class Fn>
    static void ranges(size_t count,size_t grain,Parallelism parallel,Fn&& fn){
        if(!parallel.enabled || count<grain*3){fn(0,0,count);return;}
        parallel.run((count+grain-1)/grain,[&](size_t k){
            fn(k,k*grain,std::min(count,(k+1)*grain));
        });
    }

    static V rendered(const Body& b,U i){
        return b.v[i].p+point(b.draw[b.rig->slots[i]].xyz);
    }
    template<class At>
    void refit(const Rig& rig,At&& at){
        tool.resize(rig.slots.size());
        for(U i=0;i<tool.size();++i)tool[i]=at(i);
        tris.resize(rig.faces.size());
        leaves=1;
        while(leaves*group<tris.size())leaves*=2;
        tree.resize(2*leaves);
        for(U i=leaves;i<tree.size();++i)tree[i].reset();
        for(U i=0;i<tris.size();++i){
            auto& t=tris[i];
            t.box.reset();
            for(U j=0;j<3;++j){
                t.p[j]=tool[rig.faces[i].i[j]];
                t.box.add(t.p[j]);
            }
            t.n=(t.p[1]-t.p[0]).cross(t.p[2]-t.p[0]);
            auto& leaf=tree[leaves+i/group];
            leaf.add(t.box.lo);leaf.add(t.box.hi);
        }
        for(U i=leaves-1;i;--i)tree[i].join(tree[2*i],tree[2*i+1]);
    }

    // Clip a triangle against the prism swept by one tool triangle, in
    // receiver barycentrics. Separation along d is affine on the overlap,
    // hence its extrema occur at polygon vertices (including edge crossings).
    struct Query {
        V p[3],d;
        const Site* site[3];
        float shift[3],clearance;
        Box box;
        bool constrain(const ToolFace& t){
            const float area=t.n.dot(d);
            if(area*area<.016f*t.n.squaredNorm() || std::abs(area)<1.e-12f)return false;
            const V plane=t.n/area;
            const V gap{plane.dot(t.p[0]-p[0])+clearance,
                        plane.dot(t.p[0]-p[1])+clearance,
                        plane.dot(t.p[0]-p[2])+clearance};
            if(gap.maxCoeff()<=1.e-6f)return false;
            V poly[2][8];
            poly[0][0]=V{1,0,0};poly[0][1]=V{0,1,0};poly[0][2]=V{0,0,1};
            U n=3;
            for(U k=0;k<3;++k){
                V edge=d.cross(t.p[(k+1)%3]-t.p[k]);
                if(area<0)edge=-edge;
                const V side{edge.dot(p[0]-t.p[k]),edge.dot(p[1]-t.p[k]),edge.dot(p[2]-t.p[k])};
                if(side.maxCoeff()<0)return false;
                const V* input=poly[k&1];
                V* output=poly[1-(k&1)];
                U count=0;
                V prev=input[n-1];
                float z=side.dot(prev);
                for(U j=0;j<n;++j){
                    const V& v=input[j];
                    const float w=side.dot(v);
                    if((z<0)!=(w<0))output[count++]=prev+(v-prev)*(z/(z-w));
                    if(w>=0)output[count++]=v;
                    prev=v;z=w;
                }
                if(!count)return false;
                n=count;
            }
            bool changed=false;
            for(U j=0;j<n;++j){
                const V& w=poly[1][j];
                float depth=w.dot(gap);
                if(depth<=1.e-6f)continue;
                float gain[3],den=0;
                for(U i=0;i<3;++i){
                    const Site& v=*site[i];
                    const float c=w[i]*plane.dot(v.dir);
                    depth-=c*(shift[i]-v.shift);
                    gain[i]=shift[i]<v.limit?std::max(0.f,c)*v.weight:0.f;
                    den+=gain[i]*c;
                }
                if(depth<=1.e-6f || den<.012f)continue;
                for(U i=0;i<3;++i){
                    const float x=std::min(site[i]->limit,shift[i]+gain[i]*(depth/den));
                    changed|=x>shift[i];
                    shift[i]=x;
                }
            }
            return changed;
        }
    };
    // At the fitted edge the interpolated section is a guide, not a limit
    // on the distance to the actual rendered skin of the equipment.
    struct EdgeRay {
        Box box;
        V p,dir;
        float start,range,best;
        bool constrain(const ToolFace& t){
            const float area=t.n.dot(dir);
            if(std::abs(area)<1.e-12f || area*area<.003f*t.n.squaredNorm())return false;
            const float hit=t.n.dot(t.p[0]-p)/area;
            if(hit<=best || hit>range || hit<start)return false;
            for(U i=0;i<3;++i){
                const float side=dir.cross(t.p[(i+1)%3]-t.p[i]).dot(p-t.p[i]);
                if((area<0?-side:side)<-1.e-6f*std::abs(area))return false;
            }
            best=hit;
            return true;
        }
    };
    struct Cross;
    template<class Test>
    bool visit(Test& q,U k=1)const{
        if(!tree[k].hits(q.box))return false;
        if(k<leaves){
            const bool left=visit(q,2*k);
            // Only the boolean test can stop here. All other queries
            // accumulate constraints from both children.
            if constexpr(std::is_same_v<Test,Cross>)if(left)return true;
            return visit(q,2*k+1)||left;
        }
        const U first=(k-leaves)*group,end=std::min(first+group,U(tris.size()));
        bool changed=false;
        for(U i=first;i<end;++i)if(tris[i].box.hits(q.box)){
            changed|=q.constrain(tris[i]);
            if constexpr(std::is_same_v<Test,Cross>)if(changed)return true;
        }
        return changed;
    }

    // A stationary sweep tests candidate positions with the same separating
    // axes and contact convention as the translation search.
    struct Cross {
        Box box;
        V p[3];
        bool constrain(const ToolFace& t)const{
            return t.n.squaredNorm()>=1.e-22f && trianglesIntersect(p,t.p);
        }
    };
    struct Sweep {
        Box box;
        V p[3];
        TranslationWindows* ranges;
        bool constrain(const ToolFace& t){
            return t.n.squaredNorm()>=1.e-22f && ranges->include(p,t.p);
        }
    };
    TranslationWindows sweep;
    std::vector<V> positions,scattered,extra;
    std::vector<U> island,cluster,incident;
    std::vector<uint8_t> crossed,selected,listed;

    bool intersects(const V* p)const{
        if((p[1]-p[0]).cross(p[2]-p[0]).squaredNorm()<1.e-22f)return false;
        Cross q;
        q.box.reset();
        for(U j=0;j<3;++j){q.p[j]=p[j];q.box.add(p[j]);}
        return visit(q);
    }
    void gather(const Rig& r,U seed){
        island.clear();cluster.clear();incident.clear();
        island.push_back(seed);crossed[seed]=2;
        for(size_t j=0;j<island.size();++j){
            for(U i:r.faces[island[j]].i){
                if(selected[i])continue;
                selected[i]=1;cluster.push_back(i);
                for(U q=r.fanStart[i];q<r.fanStart[i+1];++q){
                    const U k=r.fan[q];
                    if(listed[k])continue;
                    listed[k]=1;incident.push_back(k);
                    if(crossed[k]==1){crossed[k]=2;island.push_back(k);}
                }
            }
        }
    }
    bool separateIsland(const Body& b,Separation& report,bool retry=false){
        const Rig& r=*b.rig;
        U limiter=island.front();
        auto reject=[&](Separation::Cause reason,U face,float cap=0.f,float proposed=0.f){
            ++report.rejected[reason];
            if(!report.first){
                report.first=U(reason)+1;
                report.seed=island.front();report.face=face;report.islandSize=U(island.size());
                for(U j=0;j<3;++j)report.slots[j]=r.slots[r.faces[face].i[j]];
                report.cap=cap;report.proposed=proposed;
            }
            return false;
        };
        V dir=V::Zero();
        float magnitude=0;
        for(U i:cluster){
            dir+=sites[i].dir;
            magnitude=std::max(magnitude,positions[i].cwiseAbs().maxCoeff());
        }
        dir=unit(dir);
        if(retry){
            // A radial average can point inward for part of a bent patch.
            // Project it onto the intersection of the outward half spaces.
            // A zero direction is not a constraint; require a strict majority
            // of measured directions and recheck every nonzero one below.
            size_t known=0;
            for(U i:cluster)known+=sites[i].dir.squaredNorm()>.5f;
            if(2*known<=cluster.size() || dir.squaredNorm()<.5f)return false;
            for(int pass=0;pass<4;++pass){
                for(U i:cluster){
                    const auto& axis=sites[i].dir;
                    const float dot=dir.dot(axis);
                    if(dot<.05f)dir+=(.05f-dot)*axis;
                }
                dir=unit(dir);
            }
        }
        // A part spanning opposite sides cannot leave along a single normal.
        for(U i:cluster)if(dir.dot(sites[i].dir)<=0){
            if(retry && sites[i].dir.squaredNorm()==0)continue;
            for(U k:island){
                const auto& f=r.faces[k].i;
                if(f[0]==i||f[1]==i||f[2]==i){limiter=k;break;}
            }
            return reject(sites[i].dir.squaredNorm()==0?Separation::NoAxis:Separation::Opposed,limiter);
        }
        // A mixed triangle attaches the translated set to unchanged skin.
        // Its altitude bounds local travel. The original, intrinsic shape
        // of every fully translated face is preserved.
        float travel=std::numeric_limits<float>::infinity();
        for(U k:incident){
            const auto& id=r.faces[k].i;
            for(U j=0;j<3;++j){
                const U a=id[j],base=id[(j+1)%3],c=id[(j+2)%3];
                if(selected[a]==selected[base]||selected[base]!=selected[c])continue;
                const V edge=positions[c]-positions[base];
                const float length=edge.norm();
                if(!(length>0))return reject(Separation::FlatEdge,k);
                const float altitude=edge.cross(positions[a]-positions[base]).norm()/length;
                if(altitude<travel){travel=altitude;limiter=k;}
            }
        }
        if(!std::isfinite(travel))return reject(Separation::NoBorder,limiter);
        if(!(travel>0))return reject(Separation::NoTravel,limiter);
        // The shortest altitude is a sufficient, conservative bound.
        // On a small unresolved island allow a second search, bounded
        // by local geometry and verified on the actual mixed triangles.
        if(retry)travel*=2.f;
        sweep.reset(dir,travel);
        for(U k:incident){
            const auto& id=r.faces[k].i;
            if(!(selected[id[0]]&&selected[id[1]]&&selected[id[2]])||!r.outside[k])continue;
            Sweep q;
            q.ranges=&sweep;q.box.reset();
            for(U j=0;j<3;++j){
                q.p[j]=positions[id[j]];
                q.box.add(q.p[j]);q.box.add(q.p[j]+dir*travel);
            }
            visit(q);
        }
        // Step beyond a closed interval by one world-space float increment.
        // There is no search step, extra radius, or retained displacement.
        magnitude=std::max(magnitude,travel);
        const float ulp=std::nextafter(magnitude,std::numeric_limits<float>::infinity())-magnitude;
        const float length=sweep.firstFree(ulp/dir.cwiseAbs().maxCoeff());
        if(!(length>0))return reject(sweep.blocked.empty() || sweep.blocked.front().begin>0 ?
                                     Separation::NoInterval:Separation::Exhausted,limiter,travel);
        const V delta=dir*length;
        // Validate the complete candidate before applying any part of it.
        // Border faces can shear, so the rigid sweep alone cannot certify them.
        for(U k:incident){
            V p[3],q[3];
            for(U j=0;j<3;++j){
                const U id=r.faces[k].i[j];
                q[j]=p[j]=positions[id];
                // Preserve the exact addition order of the returned offsets.
                if(selected[id])q[j]=b.v[id].p+(scattered[id]+delta);
            }
            const V normal=(p[1]-p[0]).cross(p[2]-p[0]);
            const V moved=(q[1]-q[0]).cross(q[2]-q[0]);
            if(!(normal.dot(moved)>0))return reject(Separation::Inverted,k,travel,length);
            if(retry){
                const float area=normal.squaredNorm();
                if(!(normal.dot(moved)>=.55f*area && moved.squaredNorm()<=3.24f*area))return false;
                for(U j=0;j<3;++j){
                    const U next=(j+1)%3;
                    const float oldLen=(p[next]-p[j]).squaredNorm();
                    const float newLen=(q[next]-q[j]).squaredNorm();
                    if(!(newLen>=.4225f*oldLen && newLen<=2.1025f*oldLen))return false;
                }
            }
            if(intersects(q) && (r.outside[k] || !intersects(p)))
                return reject(r.outside[k]?Separation::OuterHit:Separation::NewHit,k,travel,length);
        }
        for(U i:cluster){positions[i]=b.v[i].p+(scattered[i]+delta);extra[i]=delta;}
        for(U k:island)if(r.outside[k]==2)++report.clearedEdge;else ++report.clearedSkin;
        report.travel=std::max(report.travel,length);
        return true;
    }
    void separate(Body& b,float fit,Parallelism parallel){
        const Rig& r=*b.rig;
        auto& report=b.separation;
        positions.resize(b.v.size());scattered.resize(b.v.size());extra.assign(b.v.size(),V::Zero());
        const size_t count=r.faces.size();
        crossed.resize(count);
        for(U i:r.witnesses){
            const Site& s=sites[i];
            const float a=s.shift;
            scattered[i]=point(b.draw[r.slots[i]].xyz);
            if(std::abs(a)>1.e-6f)scattered[i]+=a*s.dir;
            positions[i]=b.v[i].p+scattered[i];
        }
        ranges(count,160,parallel,[&](size_t,size_t begin,size_t end){
            for(size_t k=begin;k<end;++k){
                crossed[k]=0;
                if(!r.outside[k])continue;
                const auto& f=r.faces[k].i;
                const V p[3]={positions[f[0]],positions[f[1]],positions[f[2]]};
                crossed[k]=intersects(p);
            }
        });
        listed.assign(count,0);selected.assign(b.v.size(),0);
        for(U k=0;k<count;++k)if(crossed[k]==1){
            gather(r,k);
            for(U j:island)if(r.outside[j]==2)++report.edge;else ++report.skin;
            const auto prior=report;
            if(separateIsland(b,report))++report.separated;
            else{
                const bool eligible=fit>=.95f && island.size()<=24 && report.retried<8 &&
                    (report.rejected[Separation::Exhausted]>prior.rejected[Separation::Exhausted] ||
                     report.rejected[Separation::NoAxis]>prior.rejected[Separation::NoAxis] ||
                     report.rejected[Separation::Opposed]>prior.rejected[Separation::Opposed]);
                auto retry=prior;
                if(eligible && separateIsland(b,retry,true)){
                    report=retry;++report.retried;++report.separated;++report.rescued;
                    report.rescuedFaces+=U(island.size());
                }else{
                    report.retried+=eligible;++report.kept;
                }
            }
            for(U i:cluster)selected[i]=0;
            for(U i:incident)listed[i]=0;
        }
    }
    template<class Patch>
    void prepareSites(const Patch& patch,bool correctSeam,Parallelism parallel){
        Body& b=*patch.rim.body;
        const auto& r=*b.rig;
        sites.resize(b.v.size());
        // Compute each unique point only once. UV duplicates are scattered
        // together after all jobs finish; the intentional banks remain split.
        ranges(r.witnesses.size(),256,parallel,[&](size_t,size_t begin,size_t end){
            for(size_t j=begin;j<end;++j){
                const U i=r.witnesses[j];
                auto& s=sites[i];
                s.base=rendered(b,i);s.shift=s.limit=s.extra=s.radius=s.clearance=0;s.dir.setZero();
                s.changed=false;
                const bool contour=correctSeam && r.attr[i].special>0;
                const float path=correctSeam?r.exterior[i]:0.f;
                const bool edge=path==0.f;
                s.weight=correctSeam?(edge?.36f:(contour?.55f:1.f)):0.f;
                const auto slice=patch.section(s.base);
                if(!slice.live || slice.reach<1.e-5f || slice.axial>=.30f*slice.reach)continue;
                const V x=s.base-slice.center;
                V ray=x-slice.axis.dot(x)*slice.axis;
                const float rho=ray.norm(),R=slice.reach;
                if(rho>1.8f*R)continue;
                if(rho<1.e-5f){
                    // Use the current patch pivot to resolve a point on the axis.
                    ray=b.v[i].p-patch.rim.pivot;
                    ray-=slice.axis.dot(ray)*slice.axis;
                    if(ray.squaredNorm()<1.e-10f)continue;
                }
                s.dir=unit(ray);
                // Face separation needs the current outward direction, but
                // it can start from the scattered mesh with no seam shift.
                if(!correctSeam)continue;
                const float scale=smooth(1-slice.axial/(.30f*R));
                s.clearance=std::max(.00012f,.005f*R);
                // A face-only fallback remains available at an open end.
                s.limit=(contour?.08f:.26f)*R*scale;
                s.extra=(contour?.05f:.28f)*R*scale;
                if(path<0 && (!contour || b.v[i].fit<.001f))continue;
                if(!edge && rho>1.25f*R)continue;
                // A wide section may already contain the whole receiver
                // triangle. Start from the actual radial position and search
                // to the outer wall, even if the old swept box never met it.
                EdgeRay q;
                q.p=s.base;q.dir=s.dir;
                q.start=std::max(-.98f*rho,-(contour?.32f:.15f)*R);
                q.range=1.32f*R-rho;
                if(q.range<=q.start)continue;
                q.best=q.start-R;
                q.box.reset();q.box.add(q.p+q.start*q.dir);q.box.add(q.p+q.range*q.dir);
                q.box.lo-=V::Constant(1.e-6f);q.box.hi+=V::Constant(1.e-6f);
                if(visit(q)){
                    s.radius=rho+q.best;
                    const float gap=q.best+s.clearance+patch.skinRise(path,s.radius);
                    // Only the fitted lip may follow the surface inwards.
                    // Other points can only move outwards under compression.
                    const float floor=(contour && b.v[i].fit>.99f)?-.025f*R:0.f;
                    s.shift=std::max(floor,gap)*scale;
                    // Extra travel applies after the measured wall. No fixed
                    // millimetre ceiling on the fitted displacement.
                    s.limit=s.shift+(contour?.052f:.10f)*R*scale;
                    s.extra=(contour?.05f:.14f)*R*scale;
                }
            }
        });
    }
    template<class Metrics>
    void projectSeams(const Rig& r,float fit,Metrics& stats,Parallelism parallel){
        // The start and release of a fit are fractional. Test and submit the
        // same displacement there. Scale both the available budget and the
        // initial shift once; never upgrade a partial fit to a full push.
        if(fit<1.f)for(U i:r.witnesses){
            Site& s=sites[i];
            s.shift*=fit;s.limit*=fit;s.extra*=fit;
        }
        // Frozen input per pass. Each face has one writer. Merge the strongest
        // one-sided lower bound in index order, independent of task scheduling.
        for(U i:r.witnesses){
            const Site& s=sites[i];
            if(r.exterior[i]==0.f){
                ++stats.outerRays;
                if(s.radius>0){
                    ++stats.outerHits;
                    stats.minWidth=std::min(stats.minWidth,s.radius);
                    stats.maxWidth=std::max(stats.maxWidth,s.radius);
                }
            }else if(r.exterior[i]>0 && s.shift>1.e-6f)++stats.skinPushed;
        }
        const size_t count=r.faces.size();
        constexpr size_t grain=96;
        proposals.resize(count);
        workers.resize((!parallel.enabled || count<grain*3)?1:(count+grain-1)/grain);
        for(U pass=0;pass<2;++pass){
            ranges(count,grain,parallel,[&](size_t batch,size_t begin,size_t end){
                if(!pass)workers[batch]=std::this_thread::get_id();
                for(size_t i=begin;i<end;++i){
                    Result& out=proposals[i];out.touched=false;
                    const auto& f=r.faces[i];
                    if(pass && !sites[f.i[0]].changed && !sites[f.i[1]].changed &&
                       !sites[f.i[2]].changed)continue;
                    Query q;
                    q.box.reset();q.d.setZero();
                    q.clearance=.00012f;
                    bool live=false;
                    for(U j=0;j<3;++j){
                        const Site& s=sites[f.i[j]];
                        q.site[j]=&s;q.shift[j]=s.shift;
                        q.p[j]=s.base+s.dir*s.shift;
                        q.clearance=std::max(q.clearance,s.clearance);
                        q.d+=s.dir;
                        q.box.add(q.p[j]);
                        q.box.add(s.base+s.dir*s.limit);
                        live|=s.shift<s.limit;
                    }
                    if(!live || q.d.squaredNorm()<.5f)continue;
                    q.d=unit(q.d);
                    q.box.lo-=V::Constant(q.clearance);
                    q.box.hi+=V::Constant(q.clearance);
                    if(visit(q)){
                        out.touched=true;
                        for(U j=0;j<3;++j)out.shift[j]=q.shift[j];
                    }
                }
            });
            stats.seamJobs+=U(workers.size());
            U active=0;
            for(size_t i=0;i<count;++i){
                const auto& out=proposals[i];
                if(!out.touched)continue;
                ++active;
                const auto& f=r.faces[i];
                for(U j=0;j<3;++j){
                    Site& s=sites[f.i[j]];
                    if(out.shift[j]>s.shift){
                        s.shift=out.shift[j];s.changed=true;
                    }
                }
            }
            if(!pass)stats.seamFaces+=active;
            if(!active)break;
            // Only sites that exhausted the first projection get extra travel.
            if(!pass)for(auto i:r.witnesses){
                Site& s=sites[i];
                if(s.changed && s.shift+1.e-6f>=s.limit)s.limit+=s.extra;
            }
        }
        std::sort(workers.begin(),workers.end());
        stats.seamThreads=std::max(stats.seamThreads,U(std::unique(workers.begin(),workers.end())-workers.begin()));
    }
public:
    template<class Patch,class Metrics>
    void project(const Patch& patch,Metrics& stats,bool correctSeam,
                 bool separateFaces,Parallelism parallel){
        if((!correctSeam && !separateFaces) || !(patch.fit>0) || !patch.frame.live)return;
        Body& b=*patch.rim.body;
        const auto& r=*b.rig;
        const Body& gear=*patch.rail->tool;
        if(b.quiet || r.faces.empty() || gear.rig->faces.empty())return;
        refit(*gear.rig,[&](U i){return rendered(gear,i);});
        b.fittedTool=gear.pose.instance;
        b.fittedCenter=patch.frame.center;
        b.fittedSide=patch.rim.x;
        prepareSites(patch,correctSeam,parallel);
        if(correctSeam){
            stats.ran(Module::SeamCorrection);
            projectSeams(r,patch.fit,stats,parallel);
        }
        if(separateFaces){
            stats.ran(Module::FaceSeparation);
            b.separation.fit=patch.fit;
            b.separation.across=patch.fitAcross;
            b.separation.past=patch.fitPast;
            b.separation.facing=patch.fitFacing;
            const auto stamp=stats.stamp();
            separate(b,patch.fit,parallel);
            stats.separateNs+=stats.elapsed(stamp);
        }
        for(auto link:r.output){
            const Site& s=sites[link.b];
            float amount=s.shift;
            // A disabled pass must never consume its previous scratch buffer.
            const V correction=separateFaces?extra[link.b]:V::Zero();
            if(std::abs(amount)<=1.e-6f){
                if(!correction.squaredNorm())continue;
                amount=0;
            }
            if(r.exterior[link.b]==0.f)stats.outerAdvance=std::max(stats.outerAdvance,std::abs(amount));
            if(amount>.024001f)++stats.beyondOldTravel;
            if(s.limit>0 && s.shift+1.e-6f>=s.limit){
                ++stats.seamLimited;
                if(r.attr[link.b].special>0)++stats.rimLimited;
            }
            auto& draw=b.draw[link.a];
            const V next=(point(draw.xyz)+amount*s.dir)+correction;
            require(next.allFinite(),"invalid seam offset");
            for(U j=0;j<3;++j)draw.xyz[j]=next[j];
            b.peak=std::max(b.peak,next.norm());
            if(correctSeam){
                ++stats.seamSlots;
                stats.seamPeak=std::max(stats.seamPeak,std::abs(amount));
            }
        }
    }
};
}
