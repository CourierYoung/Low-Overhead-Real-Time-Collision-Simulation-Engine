#include <surface/measurement.hpp>
#include <algorithm>
#include <cmath>
#include <numbers>

namespace surface {
namespace {

bool same(const Vec3& a,const Vec3& b) noexcept {
    return a.x()==b.x() && a.y()==b.y() && a.z()==b.z();
}

bool valid(const MeasurementAxis& a) noexcept {
    return a.base.allFinite() && a.tip.allFinite() && !same(a.base,a.tip);
}

bool validBinding(const MeasurementInput& in) noexcept {
    return in.session && in.instance && in.binding && !in.reference.empty() &&
           (in.weights.empty() || in.weights.size()==in.reference.size()) &&
           valid(in.referenceAxis) && std::isfinite(in.scale) && in.scale>0 &&
           in.sections[0]>=0 && in.sections[1]<=1 && in.halfBand>0 &&
           in.sections[1]-in.sections[0]>2*in.halfBand;
}

// Reject collapsed projections as well as non-finite or unrepresentable radii.
// Subtract the centroid before projection so translations do not affect size.
template<std::size_t N>
float radiusOf(std::array<Vec3d,N>& points,const Vec3d& normal) noexcept {
    Vec3d center{};
    for(const auto& p:points)center+=p;
    center/=double(N);
    double sum=0;
    for(auto& p:points){
        p-=center;
        p-=normal*p.dot(normal);
        sum+=p.norm();
    }
    Vec3d twiceArea{};
    for(std::size_t i=0;i<N;++i)twiceArea+=points[i].cross(points[(i+1)%N]);
    if(!(std::abs(twiceArea.dot(normal))>sum*sum*std::numeric_limits<double>::epsilon()))return 0;
    const double radius=sum/double(N);
    if(radius>(std::numeric_limits<float>::max)())return 0;
    return static_cast<float>(radius);
}
} // namespace

void MeasurementCache::reset() noexcept {
    if(count_)*this=MeasurementCache{};
}

bool MeasurementCache::matches(const MeasurementInput& in) const noexcept {
    return session_==in.session && instance_==in.instance && binding_==in.binding &&
           count_==in.reference.size() && weighted_==!in.weights.empty() &&
           same(referenceAxis_.base,in.referenceAxis.base) &&
           same(referenceAxis_.tip,in.referenceAxis.tip) &&
           sections_==in.sections && halfBand_==in.halfBand && scale_==in.scale;
}

void MeasurementCache::bind(const MeasurementInput& in) noexcept {
    reset();
    session_=in.session;
    instance_=in.instance;
    binding_=in.binding;
    count_=in.reference.size();
    weighted_=!in.weights.empty();
    referenceAxis_=in.referenceAxis;
    sections_=in.sections;
    halfBand_=in.halfBand;
    scale_=in.scale;
}

void MeasurementCache::select(const MeasurementInput& in,std::size_t entries) noexcept {
    const auto origin=referenceAxis_.base.cast<double>();
    const auto axis=referenceAxis_.tip.cast<double>()-origin;
    const double length=axis.norm();
    const auto normal=axis/length;
    const auto seed=std::abs(normal.x())<.8?Vec3d::UnitX():Vec3d::UnitY();
    const auto side=normal.cross(seed);
    const auto x=side/side.norm(), y=normal.cross(x);
    const auto stop=cursor_+entries;
    while(cursor_<stop){
        const auto index=cursor_++;
        const float weight=weighted_?in.weights[index]:1.f;
        if(weight==0)continue;
        if(!(weight>0 && weight<=1) || !in.reference[index].allFinite()){
            invalid_=true;
            return;
        }
        const auto delta=in.reference[index].cast<double>()-origin;
        const double fraction=delta.dot(normal)/length;

        // Keep a few leading vertices. Under deformation their order can change.
        if(endCount_<ends_.size())ends_[endCount_++]={index,fraction};
        else{
            auto last=std::min_element(ends_.begin(),ends_.end(),
                                       [](End a,End b){return a.depth<b.depth;});
            if(fraction>last->depth)*last={index,fraction};
        }

        const double d0=std::abs(fraction-sections_[0]), d1=std::abs(fraction-sections_[1]);
        const double distance=(std::min)(d0,d1);
        if(distance>halfBand_)continue;
        const double u=delta.dot(x), v=delta.dot(y);
        const double rr=u*u+v*v;
        if(rr<=delta.squaredNorm()*std::numeric_limits<double>::epsilon())continue;
        // Center a bin on each compass direction. Stabilize exact boundaries
        // when symmetric single-precision input points round to opposite sides.
        double sector=std::atan2(v,u)*(double(sectors)/(2*std::numbers::pi))+double(sectors)+.5;
        const double nearest=std::round(sector);
        if(std::abs(sector-nearest)<8*std::numeric_limits<float>::epsilon())sector=nearest;
        auto& pick=picks_[(d0<d1?0:sectors)+static_cast<std::size_t>(sector)%sectors];
        const double cost=distance/weight;
        // Favor the center of each sector within a section so rounding noise cannot bias the selection toward one side.
        const double angle=std::abs(sector-std::floor(sector)-.5);
        if(pick.index==missing)++filled_;
        else if(cost>pick.cost || (cost==pick.cost &&
                (angle>pick.angularError || (angle==pick.angularError && rr<=pick.radialSquared))))continue;
        pick={index,cost,angle,rr};
    }
}

MeasurementResult MeasurementCache::update(const Modules& modules,const MeasurementInput& in,
                                             MeasurementBudget& budget) noexcept {
    MeasurementResult result{};
    if(!modules.enabled(Module::Measurement)){
        reset();
        result.state=MeasurementState::Disabled;
        return result;
    }
    if(!validBinding(in)){
        reset();
        return result;
    }
    if(!matches(in))bind(in);
    if(!invalid_ && cursor_<count_ && budget.candidates){
        const auto before=cursor_;
        select(in,(std::min)(budget.candidates,count_-cursor_));
        result.scanned=cursor_-before;
        budget.candidates-=result.scanned;
    }
    result.remaining=count_-cursor_;
    if(invalid_)return result;
    if(result.remaining){
        result.state=MeasurementState::Selecting;
        return result;
    }
    if(filled_!=picks_.size()){
        result.state=MeasurementState::Incomplete;
        return result;
    }

    // A batch is either measured from one current pose or not published.
    // Never combine partial measurements taken on different animation ticks.
    result.state=MeasurementState::InvalidPose;
    if(in.positions.size()!=count_ || !valid(in.axis))return result;
    if(budget.samples<picks_.size()+endCount_){
        result.state=MeasurementState::AwaitingSamples;
        return result;
    }
    auto sample=[&](std::size_t index){
        --budget.samples;
        ++result.sampled;
        return in.positions[index].cast<double>();
    };
    const auto tip=in.axis.tip.cast<double>();
    const auto axis=tip-in.axis.base.cast<double>();
    const auto normal=axis/axis.norm();
    std::array<float,2> radii{};
    for(std::size_t i=0;i<radii.size();++i){
        std::array<Vec3d,sectors> points;
        for(std::size_t j=0;j<sectors;++j){
            points[j]=sample(picks_[i*sectors+j].index);
            if(!points[j].allFinite())return result;
        }
        radii[i]=radiusOf(points,normal);
        if(!(radii[i]>0))return result;
    }
    double extension=0;
    for(std::size_t i=0;i<endCount_;++i){
        const auto point=sample(ends_[i].index);
        if(!point.allFinite())return result;
        extension=(std::max)(extension,(point-tip).dot(normal));
    }
    if(extension>(std::numeric_limits<float>::max)())return result;
    result.radii=radii;
    result.radius=static_cast<float>((double(radii[0])+radii[1])*.5);
    result.extension=static_cast<float>(extension);
    result.state=MeasurementState::Ready;
    return result;
}
} // namespace surface
