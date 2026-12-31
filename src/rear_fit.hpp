#pragma once
// Included by solver.hpp after Rail and Contact, inside namespace surface.
// The samples define a local contact disk, not a global body frame.
struct RearContact {
    RearFrame frame;
    Rail* rail{};
    Rail::Slice slice{};
    float score=1.e9f,strength=1.f;
    bool strong=false;

    // Resolve only an ambiguous overlap of this same pair. Require the
    // current rear ring to remain within reach of a live cross section.
    bool continuing(const Rail& candidate)const{
        if(!frame.valid || frame.body->frontPair || candidate.tool->frontPair ||
           !candidate.tool->poseContinues ||
           !frame.body->rearPreference.matches(frame.body->pose,candidate.tool->pose))return false;
        const auto s=candidate.nearest(frame.pivot);
        const float band=frame.body->rig->rear.span*frame.scale;
        if(!s.live || s.axial>band || s.reach<=.0001f)return false;
        const V delta=frame.pivot-s.center;
        const float distance=delta.norm();
        if(distance>s.reach+band)return false;
        if(!frame.body->rig->rear.guard.empty()){
            const auto other=candidate.nearest(frame.guard);
            if(other.live && (other.center-frame.guard).norm()+band<distance)return false;
        }
        return true;
    }

    bool select(Rail& candidate,bool recent,const Aperture* front=nullptr,bool* nearRear=nullptr){
        auto& skin=*frame.body;
        auto& tool=*candidate.tool;
        if(!frame.valid||tool.frontPair||tool.pose.actor==skin.pose.actor||
           candidate.rings.size()<2||
           !overlaps(frame.pivot,frame.pivot,candidate.low,candidate.high,candidate.extent))return false;
        // Require the actual shaft to cross the local plane. A tip parked
        // outside, a glancing contact or an unrelated close pass is not a fit.
        const auto& map=skin.rig->rear;
        const float limit=recent?1.f:.80f;
        auto& stage=front?skin.rearStage:skin.finalStage;
        stage=1;
        for(U i=0;i+1<candidate.rings.size();++i){
            const auto& a=candidate.rings[i];const auto& b=candidate.rings[i+1];
            const V d=b.center-a.center;
            const float dz=d.dot(frame.axis);
            if(std::abs(dz)<1.e-6f)continue;
            const float t=(frame.pivot-a.center).dot(frame.axis)/dz;
            if(t<0||t>1)continue;
            const V aim=unit(d);
            const float facing=std::abs(aim.dot(frame.axis));
            stage=std::max(stage,2u);
            if(facing<.42f)continue;
            const V center=a.center+t*d;
            Rail::Slice s{center,aim,t,0,a.reach*(1-t)+b.reach*t,i,true};
            V off=radial(frame.pivot-center,aim);
            const float miss=off.norm();
            const V dir=miss>.000001f?off/miss:unit(radial(frame.right,aim));
            const float width=candidate.radius(s,dir);
            stage=std::max(stage,3u);
            if(front && width>.0001f)skin.rearDistance=miss/width;
            if(!(width>.0001f && miss<width))continue;
            // Distinguish actual plane overlap from a sufficiently deep fit.
            // A shallow crossing closer to this ring cannot start a second
            // fit at the other aperture. Never inhibit an explicit front pair.
            const float margin=.03f*map.span*frame.scale;
            if(front && front->valid && nearRear && !skin.frontPair && !tool.frontPair){
                const auto other=candidate.nearest(front->pivot);
                if(other.live && (other.center-front->pivot).norm()>miss+margin)*nearRear=true;
            }
            if(miss>=limit*width)continue;
            stage=std::max(stage,4u);
            float room=1.f;
            bool clearLead=true;
            if(!map.guard.empty()){
                auto f=candidate.nearest(frame.guard);
                if(f.live){
                    const float gap=(frame.guard-f.center).norm()-miss-margin;
                    if(front)skin.rearRoom=gap/width;
                    // A committed route can survive a narrow tie between
                    // the two centres, never a clear change of ownership.
                    // Do not refresh the preference from a tie.
                    const float tie=recent?std::min(.28f*width,.5f*map.span*frame.scale):0.f;
                    if(gap<=-tie)continue;
                    room=smooth((gap+tie)/(.20f*width+tie));
                    clearLead=gap>.04f*width;
                }
            }
            const float rank=miss/width+.25f*(1-facing);
            if(rank>=score)continue;
            score=rank;rail=&candidate;slice=s;
            // Extend just the release taper to the measured surface.
            // The axis must still cross the plane and pass the front guard.
            strength=std::min({room,smooth((limit-miss/width)/(recent?.45f:.25f)),smooth((facing-.42f)/.18f)});
            strong=clearLead && miss<.80f*width && strength>.1f;
            stage=5;
        }
        return rail==&candidate;
    }

    void apply(Stats& stats,std::vector<V>& offsets)const{
        auto& b=*frame.body;
        const auto& rig=*b.rig;
        const auto& p=rig.rear;
        const U k=U(p.ring.size());
        const V n=slice.axis.dot(frame.axis)>0?slice.axis:-slice.axis;
        const V right=unit(radial(frame.right,n)),up=n.cross(right);
        // One angle per material rim point, measured on the equipment AFTER
        // its response has been scattered. A non-circular section stays so.
        offsets.resize(p.nodes.size());
        std::array<V,48> rim{};
        float radius=0;
        for(U i=0;i<k;++i){
            const auto q=p.direction[i];
            const V dir=q.x*right+q.y*up;
            const float w=rail->radius(slice,dir);
            if(!(w>1.e-5f&&w<.25f))return;
            radius=std::max(radius,w);
            rim[i]=dir*w;
            offsets[i]=slice.center+rim[i]-b.v[p.nodes[i]].p;
        }
        // On a closed mesh the interior cannot be discarded. Place the
        // cap behind the contact plane and inside the local solid, respecting
        // how much shaft actually extends beyond the plane.
        const float depth=std::max(0.f,(n.dot(slice.axis)>0?
            rail->rings.back().center:rail->rings.front().center).dot(n)-slice.center.dot(n));
        const float recess=std::min(.40f*radius,.65f*depth);
        const float fade=std::min(2.15f*p.span*frame.scale,2.4f*radius);
        for(U j=0;j<p.distance.size();++j){
            const U id=j+k;
            const float path=p.distance[j]*frame.scale;
            const auto& v=b.v[p.nodes[id]];
            const V old=point(b.draw[rig.slots[p.nodes[id]]].xyz);
            offsets[id]=old;
            if(path>=fade)continue;
            const float* w=p.weights.data()+j*k;
            V field=V::Zero();
            if(path<0){
                for(U i=0;i<k;++i)field+=w[i]*rim[i];
                auto section=rail->plane(slice.center+n*recess,slice);
                if(!section.live)return;
                const float limit=field.squaredNorm()>1.e-12f?
                    .93f*rail->radius(section,unit(field)):0.f;
                offsets[id]=section.center+limited(field,limit)-v.p;
                continue;
            }
            for(U i=0;i<k;++i)field+=w[i]*offsets[i];
            const float mix=smooth(1.f-path/fade);
            V delta=old+mix*(field-old);
            // Protect the connected first strip from radial collapse while
            // tapering to exactly the pre-existing offsets at the boundary.
            const V pos=v.p+delta;
            const auto section=rail->plane(pos,slice);
            if(section.live && section.axial<.1f*radius){
                const V ray=radial(pos-section.center,slice.axis);
                const float extent=ray.norm();
                if(extent<section.reach){
                    // The radial normal is singular on the axis. Near it use
                    // the material angle of the same ring neighbours that
                    // supply the displacement. Blend targets, never normalize
                    // a sum of two potentially opposing directions.
                    const float anchor=stats.on(Module::AxisStability)?
                        smooth((.55f-extent/std::min(section.reach,radius))/.40f):0.f;
                    V correction=V::Zero();
                    if(extent>1.e-6f){
                        const V dir=ray/extent;
                        const float gap=rail->radius(section,dir)-extent;
                        if(gap>0)correction=dir*gap;
                    }
                    if(anchor>0 && (extent<=1.e-6f || correction.squaredNorm()>0)){
                        stats.ran(Module::AxisStability);
                        V guide=V::Zero();
                        for(U i=0;i<k;++i)guide+=w[i]*(p.direction[i].x*right+p.direction[i].y*up);
                        const float confidence=smooth(guide.norm()/.25f);
                        if(confidence>0){
                            guide=unit(guide);
                            const V target=guide*rail->radius(section,guide);
                            correction+=(anchor*confidence)*(target-ray-correction);
                        }
                    }
                    delta+=mix*correction;
                }
            }
            offsets[id]=delta;
        }
        // Reject the whole patch on malformed pose data, before changing any
        // draw slot. Duplicated material/UV vertices get identical offsets.
        // Always blend from this pose's scattered vertices, never from a
        // previous partner, previous animation or a frame before release.
        if(strength<1.f)for(U j=0;j<offsets.size();++j){
            const V base=point(b.draw[rig.slots[p.nodes[j]]].xyz);
            offsets[j]=base+strength*(offsets[j]-base);
        }
        float peak=b.peak;
        for(const V& d:offsets){
            if(!d.allFinite()||d.squaredNorm()>.25f*.25f)return;
            peak=std::max(peak,d.norm());
        }
        for(auto e:p.output){
            if(e.b>=k&&p.distance[e.b-k]*frame.scale>=fade)continue;
            auto& row=b.draw[e.a];
            for(U axis=0;axis<3;++axis)row.xyz[axis]=offsets[e.b][axis];
            ++stats.rearSlots;
        }
        b.quiet=false;b.peak=peak;b.rearTool=rail->tool->pose.instance;
        b.rearOutput=strength;
        b.rearConfirmed=strong && strength>.1f;
        stats.rearBlend=strength;
        stats.rearPoints+=k;stats.rearRadius=std::max(stats.rearRadius,radius);
        if(!stats.on(Module::Sampling))return;
        for(U i=0;i<k;++i){
            const auto node=p.ring[i];
            const V actual=b.v[node].p+point(b.draw[rig.slots[node]].xyz)-slice.center;
            stats.rearError=std::max(stats.rearError,(actual-rim[i]).norm());
        }
    }
};
