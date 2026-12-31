#include <surface/surface.hpp>
#include <array>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>

using namespace surface;

namespace {
void check(bool ok,const char* message){
    if(!ok)throw std::runtime_error(message);
}
Vec3 direction(U i,U n){
    float a=2*std::numbers::pi_v<float>*float(i)/float(n);
    return {std::cos(a),std::sin(a),0};
}
struct Sample {
    Id first{},second{};
    Vec3 offset{};
    static bool receive(void* context,std::span<const Result> results){
        auto& sample=*static_cast<Sample*>(context);
        check(!results.empty() && results.front().instance==1,"missing target");
        auto& target=results.front();
        auto& p=target.offsets.back().xyz;
        sample={target.primaryProbe,target.secondaryProbe,{p[0],p[1],p[2]}};
        return true;
    }
};
}

int main() try {
    // Two cylinder sections with the same radius as the ring. The material point starts and ends 10 micrometers from the axis on opposite sides.
    Mesh cylinder;
    cylinder.role=Role::Probe;
    std::vector<Vec3> tool;
    for(U i=0;i<2*spokes;++i){
        tool.push_back(direction(i%spokes,spokes)*.02f + Vec3{0,0,i<spokes?-.04f:.04f});
        cylinder.samples.push_back({i,i,0});
    }
    cylinder.attr.resize(tool.size());
    for(U i=0;i<spokes;++i){
        const U next=(i+1)%spokes;
        cylinder.faces.push_back({i,next,i+spokes});
        cylinder.faces.push_back({next,next+spokes,i+spokes});
    }
    Shape probe=prepare(cylinder);
    constexpr U count=8;
    Mesh ring;
    auto& patch=ring.secondary;
    std::array<Vec3,count+1> target{};
    for(U i=0;i<count;++i){
        auto d=direction(i,count);
        target[i]=d*.02f;
        patch.ring.push_back(i);
        patch.halo.push_back(i);
        patch.direction.push_back({d.x(),d.y()});
        patch.fit.push_back({12.5f*d.x(),12.5f*d.y()});
    }
    patch.span=.02f;
    patch.band={count};
    patch.distance={.001f};
    patch.weights.resize(count);
    patch.weights[0]=1.f;
    ring.attr.resize(target.size());
    Shape shape=prepare(ring);
    Simulation sim;
    std::array poses{Pose{1,1,shape,target,{}},Pose{2,2,probe,tool,{}}};
    auto frame=[&](Id tick,float dt=.016f){
        Sample sample;
        auto info=sim.step({1,tick,tick*16'000'000,dt},poses,Sample::receive,&sample);
        check(info.accepted && sample.offset.allFinite(),"bad offset");
        if(tick==1 || tick==8 || tick==9)check(!info.comparedPoints,"unexpected history");
        if(tick==3)check(info.comparedPoints==count,"secondary witnesses missing");
        return sample;
    };
    (void)frame(1);
    (void)frame(2);
    target.back().x()=-.00001f;
    auto a=frame(3);
    target.back().x()=.00001f;
    auto b=frame(4);
    check(a.second==2 && b.second==2 && !a.first && !b.first,"secondary not selected");
    check(a.offset.x()>.018f && b.offset.x()>.018f && (a.offset-b.offset).norm()<.0001f,
          "unstable material direction near axis");
    poses[0].primaryOnly=true;
    check(frame(5).second==0,"secondary overrides explicit primary");
    poses[0].primaryOnly=false;
    check(frame(6).second==2,"reacquisition failed");
    for(auto& p:tool)p.x()+=.12f;
    const auto released=frame(7);
    check(!released.second && released.offset.squaredNorm()==0,"stale contact after separation");

    // A second input with only a primary ring exercises the public API without a secondary region.
    Mesh socket;
    socket.role=Role::Socket;
    for(U i=0;i<count;++i){
        auto d=direction(i,count);
        target[i]=.015f*d;
        socket.attr.push_back({0,0,d.x(),d.y(),d.x(),d.y(),1});
        socket.exterior.push_back(0);
    }
    for(U i=1;i+1<count;++i)socket.faces.push_back({0,i,i+1});
    for(auto& p:tool)p.x()-=.12f;
    poses[0]={1,1,prepare(socket),std::span(target).first(count),{}};
    const auto primary=frame(8);
    check(primary.first==2 && !primary.second && primary.offset.norm()>.001f,"primary not fitted");
    check(frame(9,0).first==2,"pause lost primary");
    // Omitting mesh faces isolates contour fitting. A match must be reported without subsequent triangle correction.
    socket.faces.clear();
    poses[0].shape=prepare(socket);
    check(frame(10).first==2,"point-only primary not reported");
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
