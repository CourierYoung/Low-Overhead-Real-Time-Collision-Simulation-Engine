#include "rig.hpp"
#include <numeric>

namespace surface {
namespace {
void preparePatch(RearPatch& patch, U n, U registered, const std::vector<U>& slots) {
    auto& [ring,band,halo,guard,output,direction,fit,distance,weights,span] =
        static_cast<SecondaryPatch&>(patch);
    const auto k=ring.size();
    if (!k) {
        require(band.empty() && halo.empty() && guard.empty() && output.empty() &&
                direction.empty() && fit.empty() && distance.empty() && weights.empty(),
                "secondary region requires a ring");
        return;
    }
    require(k>=5 && k<=48 && k<=n && band.size()<=n-k &&
            halo.size()>=3 && halo.size()<=n && guard.size()<=n &&
            direction.size()==k && fit.size()==halo.size() && distance.size()==band.size() &&
            weights.size()==band.size()*k, "inconsistent secondary patch dimensions");
    require(span>.001f && span<1.f,"invalid secondary patch span");
    auto& nodes=patch.nodes;
    nodes=ring;
    nodes.insert(nodes.end(),band.begin(),band.end());
    const U count=U(nodes.size());
    std::vector<bool> used(n);
    for(U i:nodes){
        require(i<n && !used[i],"duplicate or invalid secondary node");
        used[i]=true;
    }
    for(U i:halo)require(i<n,"invalid frame node");
    for(U i:guard)require(i<n && !used[i],"invalid guard node");
    if(output.empty()){
        for(U i=0;i<count;++i)output.push_back({slots[nodes[i]],i});
        std::sort(output.begin(),output.end(),[](Edge a,Edge b){return a.a<b.a;});
    }
    std::vector<bool> covered(count);
    U last=0;
    for(const auto& e:output){
        require(e.a<registered && e.b<count && (&e==output.data()||e.a>last),
                "invalid or repeated secondary output slot");
        last=e.a;
        covered[e.b]=true;
    }
    require(std::find(covered.begin(),covered.end(),false)==covered.end(),"incomplete secondary output");
    for(auto q:direction)require(std::abs(q.x*q.x+q.y*q.y-1.f)<.001f,"invalid ring direction");
    for(auto q:fit)require(std::isfinite(q.x)&&std::isfinite(q.y),"invalid frame coefficient");
    for(size_t j=0;j<band.size();++j){
        require(distance[j]==-1.f || (distance[j]>=0 && distance[j]<3*span),"invalid band distance");
        float sum=0;
        for(size_t i=0;i<k;++i){
            float w=weights[j*k+i];require(w>=0 && w<=1.f,"invalid band weight");sum+=w;
        }
        require(std::abs(sum-1.f)<.001f,"band weights must sum to one");
    }
}
} // namespace

Rig::Rig(Mesh m)
    : role(m.role), slots(std::move(m.slots)), attr(std::move(m.attr)), edges(std::move(m.edges)),
      lift(std::move(m.lift)), samples(std::move(m.samples)), transfer(std::move(m.transfer)),
      faces(std::move(m.faces)), exterior(std::move(m.exterior)), output(std::move(m.output)) {
    require(role==Role::Surface || role==Role::Socket || role==Role::Probe,"invalid mesh role");
    require(!attr.empty() && attr.size()<65535,"mesh requires 1..65534 sampled nodes");
    const U n=U(attr.size());
    if(slots.empty()){
        slots.resize(n);
        std::iota(slots.begin(),slots.end(),0u);
    }
    if(transfer.empty()){
        transfer.resize(n);
        for(U i=0;i<n;++i){
            transfer[i].node[0]=std::uint16_t(i);
            transfer[i].w[0]=255;
        }
    }
    require(slots.size()==n && transfer.size()>=n && transfer.size()<=std::numeric_limits<int>::max(),
            "inconsistent vertex map size");
    registered=U(transfer.size());
    require(faces.size()<=4*n+1024 && lift.size()<=n,"mesh exceeds supported topology limits");
    require(samples.size()%spokes==0 && samples.size()<=36*spokes &&
            (samples.empty() || (role==Role::Probe && samples.size()>=2*spokes)),
            "probe requires 2..36 sections with 24 samples each");
    require(role!=Role::Probe || m.secondary.ring.empty(),"probe cannot be a secondary target");
    static_cast<SecondaryPatch&>(rear)=std::move(m.secondary);
    for(U i=0;i<n;++i)
        require(slots[i]<registered && (!i || slots[i]>slots[i-1]),"invalid sample slot order");
    preparePatch(rear,n,registered,slots);
    if(role==Role::Socket){
        require(exterior.size()==n,"socket needs one exterior distance per node");
        if(output.empty())for(U i=0;i<n;++i)output.push_back({slots[i],i});
    } else require(output.empty() && exterior.empty(),"only sockets have primary surface data");
    require(output.size()<=registered,"too many primary output slots");
    const U no=U(output.size());
    std::vector<bool> seen(n);
    for(U i=0;i<no;++i){
        const auto link=output[i];
        require(link.a<registered && link.b<n && (!i||link.a>output[i-1].a),"invalid primary output slot");
        if(!seen[link.b])witnesses.push_back(link.b);
        seen[link.b]=true;
    }
    for(const auto& f:faces)for(auto i:f.i)require(i<n && (role!=Role::Socket || seen[i]),"face references a missing node");
    for(U i=0;i<n;++i){
        const auto& a=attr[i];
        require(std::isfinite(a.dx) && std::isfinite(a.dy) && std::isfinite(a.bx) &&
                std::isfinite(a.by) && std::isfinite(a.special),"invalid material coordinates");
        require(a.radius>=0 && a.radius<=.031f && a.inverseMass>=0 && a.inverseMass<=1,"radius or inverse mass out of range");
        if(role==Role::Socket) {
            require(std::isfinite(exterior[i]) && (exterior[i]>=0 || exterior[i]==-1.f),"invalid exterior distance");
            if(exterior[i]==0){
                require(seen[i] && a.special>0,"incomplete rim data");
                outer.push_back(i);
            }
            if(a.dx!=0||a.dy!=0)core.push_back(i);
            if(a.bx!=0||a.by!=0)brace.push_back(i);
            if(a.special>.75f)rim.push_back(i);
            else if(a.special>0)lip.push_back(i);
        }
        if(a.inverseMass>0 && a.radius>0){
            contact.push_back(i);
        }
    }
    for(auto e:edges)require(e.a<n && e.b<n,"invalid edge");
    for(auto s:samples)require(s.a<n && s.b<n && s.t>=0 && s.t<=1,"invalid probe sample");
    std::vector<uint8_t> targets(n);
    independentLift=!lift.empty();
    for(const auto& v:lift){
        require(v.node<n,"invalid lift target");
        for(U i=0;i<8;++i)require(v.index[i]<n && v.weight[i]>=0 && v.weight[i]<=1.0001f,"invalid lift source or weight");
        if(targets[v.node])independentLift=false;
        targets[v.node]=1;
    }
    // Includes forward references. A dependent table retains all of
    // its original ordering semantics, even across block boundaries.
    for(const auto& v:lift)for(U i=0;i<8;++i)
        if(v.weight[i]>0 && targets[v.index[i]])independentLift=false;
    for(const auto& row:transfer){
        U sum=0;
        for(U k=0;k<4;++k){sum+=row.w[k];require(row.node[k]<n,"invalid blend index");}
        require(sum==255,"blend weights must sum to 255");
    }
    if(role==Role::Socket)require(!core.empty() && !brace.empty() && rim.size()>=3 && outer.size()>=3,"incomplete socket frame");
    if(role==Role::Socket)indexFaces();
}

Shape prepare(Mesh mesh) {
    return std::make_shared<const Rig>(std::move(mesh));
}
} // namespace surface
