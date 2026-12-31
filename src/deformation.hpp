#pragma once
// Included by solver.hpp after Contact, in namespace surface.
// Pressure propagation, mapped lift, relaxation and edge projection share
// the body's motion state, but not a common enable condition or work list.
class Deformation {
    std::vector<V> smoothLoad;
    std::vector<float> weights;
    struct Stretch {Edge edge;float length,lambda;};
    std::vector<Stretch> active;
    void spread(Body& b){
        auto& r=*b.rig;
        // Smooth pressure over topological neighbours, independently of mesh
        // tessellation. No link crosses a seam or the kinematic attachments.
        smoothLoad.assign(b.v.size(),V::Zero());
        weights.assign(b.v.size(),0.f);
        for(auto e:r.edges){
            auto& a=b.v[e.a];auto& z=b.v[e.b];
            if(a.weight+z.weight<=0)continue;
            const float d=(a.p-z.p).norm();
            const float range=a.reach+z.reach;
            if(d>2.5f*range)continue;
            const float w=std::min(1.f,range/(.0001f+d));
            smoothLoad[e.b]+=w*a.goal;smoothLoad[e.a]+=w*z.goal;
            weights[e.a]+=w;weights[e.b]+=w;
        }
        for(U i:r.contact)if(weights[i]>0){
            auto& v=b.v[i];
            const float direct=v.weight>0?.76f:0;
            const float nearby=v.weight>0?.24f:.58f;
            v.goal=v.goal*direct+smoothLoad[i]*(nearby/std::max(2.f,weights[i]));
        }
    }

    static void lift(Body& b,Stats& stats,const Contact* patch){
        const auto& r=*b.rig;
        const size_t rows=r.lift.size();
        const size_t count=stats.on(Module::Parallel) && patch && patch->fit>0 && r.independentLift && rows>=768 ?
            std::min<size_t>(8,rows/384):1;
        // Spread is complete. Positive sources are immutable for the
        // duration of this pass. Keep the eight-term sum in order.
        struct alignas(64) Total { U supported{}; } hits[8]{};
        auto block=[&](size_t j){
            Stats part{};
            for(size_t i=rows*j/count;i<rows*(j+1)/count;++i){
                const auto& q=r.lift[i];
                V field=V::Zero();
                for(U k=0;k<8;++k)if(q.weight[k]>0)field+=q.weight[k]*b.v[q.index[k]].goal;
                b.v[q.node].goal+=field;
                if(patch && r.attr[q.node].inverseMass==0)patch->support(b.v[q.node],field,r.exterior[q.node],part);
            }
            hits[j].supported=part.protectedSkin;
        };
        if(count==1)block(0);
        else stats.parallel().run(count,block);
        for(size_t j=0;j<count;++j)stats.protectedSkin+=hits[j].supported;
        stats.liftBlocks+=U(count);stats.liftRows+=U(rows);
    }

    static void damp(Body& b,float h){
        const auto& r=*b.rig;
        // Critical damping with an exact exponential update. Position
        // projection follows immediately on compression, relaxation is slower.
        const float recovery=std::exp(-46.f*h),contact=std::exp(-105.f*h);
        for(U i=0;i<b.v.size();++i){
            auto& n=b.v[i];
            if(!n.goal.squaredNorm() && !n.delta.squaredNorm() && !n.speed.squaredNorm())continue;
            const bool primary=r.attr[i].inverseMass==0 && b.lane==Role::Socket;
            const bool pushed=n.goal.squaredNorm()>0;
            const float k=pushed?105.f:46.f;
            const float decay=pushed?contact:recovery;
            const V before=n.delta;
            const V e=n.delta-n.goal;
            const V rate=n.speed+k*e;
            n.delta=n.goal+decay*(e+rate*h);
            n.speed=decay*(n.speed-rate*(k*h));
            if(pushed){
                // Contact is a lower bound. Predicting the next position does
                // not have to finish a spring oscillation before resisting it.
                const float take=primary?.91f:.67f;
                const float length=n.goal.squaredNorm();
                float along=n.delta.dot(n.goal)/length;
                if(along<take){
                    n.delta+=(take-along)*n.goal;
                    n.speed-=n.goal*(n.speed.dot(n.goal)/length);
                }
                if(primary){
                    const float residual=.35f*(1-n.fit);
                    n.delta=n.goal+residual*(n.delta-n.goal);
                    n.speed*=residual;
                }
            }
            if(!b.history){n.delta=n.goal;n.speed.setZero();}
            if(!pushed && n.delta.squaredNorm()<1.e-11f && n.speed.squaredNorm()<1.e-7f){
                n.delta.setZero();n.speed.setZero();
            }
            b.jump=std::max(b.jump,(before-n.delta).squaredNorm());
        }
    }

    void constrain(Body& b,float h,Stats& stats){
        const auto& r=*b.rig;
        active.clear();
        // XPBD distance constraints use the live animated reference for
        // length. Only loaded edges need iterations. Zero load is exact rest.
        for(auto e:r.edges){
            const auto& a=b.v[e.a];const auto& z=b.v[e.b];
            if((a.delta-z.delta).squaredNorm()<1.e-11f)continue;
            const float rest=(a.p-z.p).norm();
            if(rest>1.e-6f)active.push_back({e,rest,0});
        }
        for(U pass=0;pass<2;++pass){
            for(auto& c:active){
                const auto [i,j]=c.edge;
                auto& a=b.v[i];auto& z=b.v[j];
                V ca=V::Zero(),cz=V::Zero();
                solveDistanceConstraint(a.p+a.delta,r.attr[i].inverseMass,
                    z.p+z.delta,r.attr[j].inverseMass,c.length,3200.f,h,c.lambda,ca,cz);
                a.delta+=ca;z.delta+=cz;
            }
        }
        stats.loaded+=U(active.size());
    }

public:
    void step(Body& b,float seconds,Stats& stats,const Contact* patch){
        const auto& r=*b.rig;
        if(seconds<=0 && b.history)return;
        bool force=false;
        float h=std::min(seconds,.05f);
        if(h<=0)h=1.f/60;
        for(auto& n:b.v)if(n.weight>0){
            n.goal=n.load/n.weight;
            force=true;
        }
        if(!force && b.quiet){b.history=true;b.jump=0;return;}
        if(force){
            if(stats.on(Module::PressureSpread) && !r.edges.empty()){
                const auto t=stats.stamp();
                stats.ran(Module::PressureSpread);
                spread(b);
                stats.report.spreadNs+=stats.elapsed(t);
            }
            if(stats.on(Module::Lift) && !r.lift.empty()){
                const auto t=stats.stamp();
                stats.ran(Module::Lift);
                lift(b,stats,patch);
                stats.liftNs+=stats.elapsed(t);
            }
        }
        b.jump=0;
        const auto begin=stats.stamp();
        if(!stats.on(Module::Damping)){
            for(auto& n:b.v){
                b.jump=std::max(b.jump,(n.delta-n.goal).squaredNorm());
                n.delta=n.goal;
                n.speed.setZero();
            }
        }else{
            stats.ran(Module::Damping);
            damp(b,h);
        }
        stats.report.integrationNs+=stats.elapsed(begin);
        b.jump=std::sqrt(b.jump);
        b.history=true;
        if(!stats.on(Module::DistanceConstraints) || r.edges.empty())return;
        const auto constraints=stats.stamp();
        stats.ran(Module::DistanceConstraints);
        constrain(b,h,stats);
        stats.report.constraintNs+=stats.elapsed(constraints);
    }
};
