#include <surface/local_transfer.hpp>
#include <algorithm>
#include <cmath>
#include <functional>
#include <queue>
#include <stdexcept>
#include <utility>

namespace surface {
namespace {
void requireIdle(bool staged){
    if(staged)throw std::logic_error("finish the pending transfer before updating or binding");
}
}

void LocalTransfer::bind(U controlCount,U vertexCount,std::span<const TransferWeight> weights){
    requireIdle(staged_);
    if(!controlCount || !vertexCount || weights.empty() ||
       controlCount>=(std::numeric_limits<std::size_t>::max)())
        throw std::invalid_argument("empty or oversized transfer binding");

    std::vector<TransferWeight> rows;
    rows.reserve(weights.size());
    for(auto w:weights){
        if(w.control>=controlCount || w.vertex>=vertexCount || !(w.weight>=0 && w.weight<=1))
            throw std::invalid_argument("invalid transfer influence");
        if(w.weight>0)rows.push_back(w);
    }
    if(rows.empty())throw std::invalid_argument("transfer has no positive influence");
    std::sort(rows.begin(),rows.end(),[](auto a,auto b){
        if(a.control!=b.control)return a.control<b.control;
        if(a.vertex!=b.vertex)return a.vertex<b.vertex;
        return a.weight>b.weight;
    });
    rows.erase(std::unique(rows.begin(),rows.end(),[](auto a,auto b){
        return a.control==b.control && a.vertex==b.vertex;
    }),rows.end());

    std::vector<double> total(vertexCount);
    std::vector<std::size_t> starts(std::size_t(controlCount)+1);
    for(auto w:rows){
        total[w.vertex]+=w.weight;
        ++starts[w.control+1];
    }
    for(std::size_t i=1;i<starts.size();++i)starts[i]+=starts[i-1];
    std::vector<Target> targets;
    targets.reserve(rows.size());
    for(auto w:rows)targets.push_back({w.vertex,w.weight/(std::max)(1.,total[w.vertex])});
    std::vector<U> lookup(vertexCount);
    starts_.swap(starts);
    targets_.swap(targets);
    lookup_.swap(lookup);
    rebound_=true; // Retain the old indices until the host accepts their removal.
}

void LocalTransfer::bindByEdges(std::span<const Vec3> rest,std::span<const Edge> edges,
                                std::span<const U> controlVertices,float radius){
    requireIdle(staged_);
    constexpr auto maxIndex=(std::numeric_limits<U>::max)();
    if(rest.empty() || rest.size()>maxIndex || controlVertices.empty() ||
       controlVertices.size()>rest.size() || !(radius>0) || !std::isfinite(radius))
        throw std::invalid_argument("invalid transfer geometry");
    for(const auto& p:rest)if(!p.allFinite())
        throw std::invalid_argument("invalid transfer position");
    std::vector<unsigned char> pinned(rest.size());
    for(U v:controlVertices){
        if(v>=rest.size() || pinned[v])throw std::invalid_argument("invalid transfer anchor");
        pinned[v]=1;
    }
    using Entry=std::pair<double,U>;
    std::vector<std::vector<Entry>> neighbours(rest.size());
    for(auto [a,b]:edges){
        if(a>=rest.size() || b>=rest.size())throw std::invalid_argument("invalid transfer edge");
        if(a==b)continue;
        const double length=(rest[a].cast<double>()-rest[b].cast<double>()).norm();
        if(length>=radius)continue;
        neighbours[a].emplace_back(length,b);
        neighbours[b].emplace_back(length,a);
    }

    // Only relax paths inside the support radius. Reuse the distance array
    // across seeds without clearing the entire detailed mesh for each seed.
    std::vector<double> distance(rest.size(),radius);
    std::vector<U> touched;
    std::vector<TransferWeight> rows;
    std::priority_queue<Entry,std::vector<Entry>,std::greater<Entry>> queue;
    for(U i=0;i<controlVertices.size();++i){
        const U seed=controlVertices[i];
        queue.emplace(0.,seed);
        distance[seed]=0;
        while(!queue.empty()){
            const auto [d,v]=queue.top();
            queue.pop();
            if(d!=distance[v])continue;
            touched.push_back(v);
            if(d==0)pinned[v]=1; // include explicitly joined seam duplicates
            const double t=1.-d/radius;
            const float w=d==0?1.f:(std::min)(std::nextafter(1.f,0.f),float(t*t*(3.-2.*t)));
            rows.push_back({i,v,w});
            for(auto [length,next]:neighbours[v]){
                const double n=d+length;
                if(n>=distance[next])continue;
                distance[next]=n;
                queue.emplace(n,next);
            }
        }
        for(U v:touched)distance[v]=radius;
        touched.clear();
    }
    std::erase_if(rows,[&](const auto& w){return pinned[w.vertex] && w.weight<1.f;});
    bind(U(controlVertices.size()),U(rest.size()),rows);
}

template<class Read>
TransferReport LocalTransfer::collect(Modules modules,TransferKey key,bool valid,
        std::size_t count,std::size_t limit,Read read){
    requireIdle(staged_);
    next_.clear();
    output_.clear();
    std::size_t visits=0;
    auto stage=[&](TransferState state,std::span<const U> clear){
        if(state!=TransferState::Ready){
            output_.clear();
            next_.clear();
        }
        pending_=key;
        staged_=true;
        return TransferReport{state,key,prior_,output_,clear,visits};
    };
    if(!modules.resolved().enabled(Module::LocalTransfer))
        return stage(TransferState::Disabled,committed_);
    if(!key.session || !key.instance || !key.generation || starts_.empty() || !valid)
        return stage(TransferState::Invalid,committed_);
    if(count>limit)return stage(TransferState::BudgetLimit,committed_);
    active_.clear();
    for(std::size_t i=0;i<count;++i){
        ++visits;
        const auto c=read(i);
        if(c.control>=starts_.size()-1 || !c.delta.allFinite())
            return stage(TransferState::Invalid,committed_);
        active_.push_back(c);
    }
    // Keep the sum stable if the caller enumerates controls in a new order.
    std::sort(active_.begin(),active_.end(),[](auto a,auto b){return a.control<b.control;});
    sums_.clear();
    for(std::size_t i=0;i<active_.size();++i){
        const auto [control,delta]=active_[i];
        if(i && active_[i-1].control==control){
            const Vec3 other=active_[i-1].delta;
            if(delta.x()!=other.x() || delta.y()!=other.y() || delta.z()!=other.z())
                return stage(TransferState::Invalid,committed_);
            continue;
        }
        if(delta.x()==0 && delta.y()==0 && delta.z()==0)continue;
        const auto first=starts_[control],last=starts_[control+1];
        if(last-first>limit-visits)return stage(TransferState::BudgetLimit,committed_);
        visits+=last-first;
        const Vec3d offset=delta.cast<double>();
        for(auto j=first;j<last;++j){
            const auto [vertex,weight]=targets_[j];
            auto& index=lookup_[vertex];
            // Stale indices cannot match a different vertex in this frame.
            if(index>=sums_.size() || sums_[index].vertex!=vertex){
                index=U(sums_.size());
                sums_.push_back({vertex,{}});
            }
            sums_[index].delta+=offset*weight;
        }
    }

    for(const auto& sum:sums_){
        if(!sum.delta.allFinite() || sum.delta.cwiseAbs().maxCoeff()>(std::numeric_limits<float>::max)())
            return stage(TransferState::Invalid,committed_);
        const auto d=sum.delta.cast<float>();
        if(d.x()==0 && d.y()==0 && d.z()==0)continue;
        lookup_[sum.vertex]=U(output_.size());
        output_.push_back({sum.vertex,d});
        next_.push_back(sum.vertex);
    }
    if(rebound_ || prior_!=key || output_.empty())return stage(TransferState::Ready,committed_);
    cleared_.clear();
    for(U old:committed_){
        const auto index=lookup_[old];
        if(index>=output_.size() || output_[index].vertex!=old)cleared_.push_back(old);
    }
    return stage(TransferState::Ready,cleared_);
}

TransferReport LocalTransfer::update(Modules modules,TransferKey key,
        std::span<const ControlOffset> active,std::size_t maxVisits){
    return collect(modules,key,true,active.size(),maxVisits,[&](std::size_t i){return active[i];});
}

TransferReport LocalTransfer::updateFromResult(Modules modules,TransferKey key,
        const Result& source,std::span<const U> activeSlots,std::size_t maxVisits){
    const bool valid=source.instance==key.instance && !starts_.empty() &&
                     source.offsets.size()==starts_.size()-1;
    return collect(modules,key,valid,activeSlots.size(),maxVisits,[&](std::size_t i){
        const U slot=activeSlots[i];
        if(slot>=source.offsets.size())return ControlOffset{slot,{}};
        const auto& v=source.offsets[slot].xyz;
        return ControlOffset{slot,{v[0],v[1],v[2]}};
    });
}

void LocalTransfer::finish(bool accepted) noexcept{
    if(!staged_)return;
    if(accepted){
        committed_.swap(next_);
        prior_=pending_;
        rebound_=false;
    }
    staged_=false;
}

} // namespace surface
