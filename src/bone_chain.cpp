#include <surface/bone_chain.hpp>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <unordered_set>

namespace surface {
namespace {

bool fitsPoint(const Vec3d& point) noexcept {
    return point.allFinite() && point.cwiseAbs().maxCoeff()<=(std::numeric_limits<float>::max)();
}

Vec3d fixedLength(Vec3d anchor,Vec3d tip,Vec3d direction,double length) noexcept {
    const auto delta=tip-anchor;
    const double distance=delta.norm();
    return anchor+(distance>0 ? delta/distance : direction)*length;
}

// At the sphere center the tip has no radial direction. Push along a stable tangent to the segment to avoid normalizing zero.
Vec3d tangent(Vec3d axis) noexcept {
    const auto basis=std::abs(axis.x())<std::abs(axis.y()) ? Vec3d::UnitX() : Vec3d::UnitY();
    const auto side=axis.cross(basis);
    const double length=side.norm();
    return length>0 ? side/length : Vec3d::UnitZ();
}

} // namespace

void BoneChain::bind(std::span<const ChainSegment> segments,std::span<const U> sphereIndices) {
    if(segments.empty())throw std::invalid_argument("empty bone chain");
    std::vector<Joint> joints;
    joints.reserve(segments.size());
    for(const auto& segment:segments){
        if(!std::isfinite(segment.stiffness) || segment.stiffness<0 ||
           !std::isfinite(segment.drag) || segment.drag<0 || segment.drag>1 ||
           !std::isfinite(segment.hitRadius) || segment.hitRadius<0)
            throw std::invalid_argument("invalid bone chain segment");
        joints.push_back(Joint{segment});
    }
    std::vector<U> indices;
    std::unordered_set<U> seen;
    for(U index:sphereIndices)if(seen.insert(index).second)indices.push_back(index);
    std::vector<Vec3> points(segments.size()+1);
    joints_.swap(joints);
    indices_.swap(indices);
    points_.swap(points);
    reset();
}

void BoneChain::reset() noexcept {
    key_={};
    tick_=capturedNs_=0;
    frequencyHz_=0;
    phase_=penetration_=0;
    support_=1;
}

bool BoneChain::push(U firstSegment,Vec3 shift) noexcept {
    if(!frequencyHz_ || firstSegment>=joints_.size() || !shift.allFinite())return false;
    const auto delta=shift.cast<double>();
    for(std::size_t i=firstSegment;i<joints_.size();++i)
        if(!fitsPoint(joints_[i].current+delta))return false;
    for(std::size_t i=firstSegment;i<joints_.size();++i)joints_[i].current+=delta;
    return true;
}

ChainReport BoneChain::update(Modules modules,Frame frame,TransferKey key,
    std::span<const Vec3> pose,std::span<const ChainSphere> spheres,ChainOptions options,
    std::span<const float> layerLimits) noexcept {
    const bool validFrame=key.session && key.instance && key.generation && key.session==frame.session &&
        frame.tick && frame.capturedNs && std::isfinite(frame.dt) && frame.dt>=0;
    if(validFrame && key.session==key_.session && (frame.tick<tick_ || frame.capturedNs<capturedNs_))
        return {ChainState::OutOfOrder};
    if(!modules.enabled(Module::BoneChain)){
        reset();
        if(validFrame){
            key_=key;
            tick_=frame.tick;
            capturedNs_=frame.capturedNs;
        }
        return {ChainState::Disabled};
    }
    ChainReport report;
    auto reject=[&](ChainState state=ChainState::Invalid){
        reset();
        report.state=state;
        return report;
    };
    if(!validFrame || joints_.empty())return reject();
    if(key==key_ && frame.tick==tick_){
        report.state=ChainState::Repeated;
        if(frequencyHz_)report.points=points_;
        report.maxPenetration=penetration_;
        report.support=support_;
        return report;
    }
    if(pose.size()!=points_.size() || !pose.front().allFinite() ||
       !std::isfinite(options.frequencyHz) || options.frequencyHz<=0 || !options.maxSubsteps ||
       !std::isfinite(options.looseness) || options.looseness<=0 || !options.drift.allFinite())
        return reject();

    const bool fresh=key!=key_ || options.frequencyHz!=frequencyHz_;
    const double hz=options.frequencyHz;
    const double progress=(fresh ? 0 : phase_)+frame.dt*hz;
    const double whole=std::floor(progress);
    const double fraction=progress-whole;
    const U steps=static_cast<U>((std::min)(whole,double(options.maxSubsteps)));
    // Check once per substep and once more on the final output. Preflight with division to avoid overflow from large counts.
    if(!indices_.empty() && options.maxChecks/joints_.size()/indices_.size()<=steps)
        return reject(ChainState::BudgetLimit);
    for(U index:indices_){
        if(index>=spheres.size())return reject();
        const auto& sphere=spheres[index];
        if(!sphere.center.allFinite() || !std::isfinite(sphere.radius) || sphere.radius<0)
            return reject();
    }
    double support=1;
    if(options.useSupport){
        if(!std::isfinite(options.supportSeconds) || options.supportSeconds<0)return reject();
        for(float limit:layerLimits){
            if(!std::isfinite(limit) || limit<=0 || limit>1)return reject();
            support=(std::min)(support,double(limit));
        }
        if(!fresh && options.supportSeconds>0 && support!=support_){
            const double weight=-std::expm1(-double(frame.dt)/options.supportSeconds);
            support=std::lerp(support_,support,weight);
        }
    }

    const double h=1/hz;
    const auto drift=options.drift.cast<double>()*h;
    const double scale=h/(options.looseness*support);
    for(std::size_t i=0;i<joints_.size();++i){
        auto& joint=joints_[i];
        const auto tip=pose[i+1].cast<double>();
        const auto axis=tip-pose[i].cast<double>();
        joint.length=axis.norm();
        if(!tip.allFinite() || joint.length==0)return reject();
        joint.rest=axis/joint.length;
        joint.drive=joint.rest*(joint.segment.stiffness*scale)+drift;
        if(!fitsPoint(joint.drive))return reject();
        if(fresh)joint.previous=joint.current=tip;
    }

    const auto root=pose.front().cast<double>();
    for(U step=0;step<steps;++step){
        auto anchor=root;
        for(auto& joint:joints_){
            const auto travel=(joint.current-joint.previous)*(1.0-joint.segment.drag);
            auto tip=fixedLength(anchor,joint.current+travel+joint.drive,joint.rest,joint.length);
            for(U index:indices_){
                ++report.checks;
                const auto& sphere=spheres[index];
                const double radius=double(sphere.radius)+joint.segment.hitRadius;
                const auto center=sphere.center.cast<double>();
                const auto delta=tip-center;
                const double square=delta.squaredNorm();
                if(square>=radius*radius)continue;
                const auto normal=square>0 ? delta/std::sqrt(square) : tangent(tip-anchor);
                tip=fixedLength(anchor,center+normal*radius,joint.rest,joint.length);
            }
            if(!fitsPoint(tip))return reject();
            joint.previous=joint.current;
            joint.current=tip;
            anchor=tip;
        }
        ++report.substeps;
    }

    // Interpolate only for output. Restore segment lengths to prevent shortening along an arc, then recheck penetration at float precision.
    points_.front()=pose.front();
    double penetration=0;
    for(std::size_t i=0;i<joints_.size();++i){
        const auto& joint=joints_[i];
        const auto mixed=joint.previous+(joint.current-joint.previous)*fraction;
        const auto tip=fixedLength(points_[i].cast<double>(),mixed,joint.rest,joint.length);
        if(!fitsPoint(tip))return reject();
        points_[i+1]=tip.cast<float>();
        const auto output=points_[i+1].cast<double>();
        for(U index:indices_){
            ++report.checks;
            const auto& sphere=spheres[index];
            const double radius=double(sphere.radius)+joint.segment.hitRadius;
            const double square=(output-sphere.center.cast<double>()).squaredNorm();
            if(square<radius*radius)penetration=(std::max)(penetration,radius-std::sqrt(square));
        }
    }
    key_=key;
    tick_=frame.tick;
    capturedNs_=frame.capturedNs;
    phase_=fraction;
    frequencyHz_=options.frequencyHz;
    support_=support;
    penetration_=penetration;
    report.state=frame.dt==0 ? ChainState::Paused : ChainState::Advanced;
    report.points=points_;
    report.support=support;
    report.maxPenetration=penetration;
    report.droppedSeconds=(whole-steps)*h;
    return report;
}

} // namespace surface
