#include <surface/secondary_motion.hpp>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace surface {
namespace {

bool validChannel(const MotionChannel& c) noexcept {
    if(!std::isfinite(c.frequencyHz) || c.frequencyHz<=0 ||
       !std::isfinite(c.dampingRatio) || c.dampingRatio<0 ||
       !c.lower.allFinite() || !c.upper.allFinite() || !c.acceleration.allFinite())return false;
    for(unsigned i=0;i<3;++i)if(c.lower[i]>0 || c.upper[i]<0)return false;
    return true;
}

bool representable(const Vec3d& v) noexcept {
    return v.allFinite() && v.cwiseAbs().maxCoeff()<=(std::numeric_limits<float>::max)();
}

// Exact response to constant acceleration over one simulation step:
// x'' + 2*zeta*w*x' + w*w*x = a. All axes share the same coefficients.
struct Response {
    double position, travel, speed, drive, stiffness;
    Response(double hz,double zeta,double dt) noexcept {
        const double w=2*std::numbers::pi*hz;
        const double u=w*dt;
        const double q=zeta*u;
        stiffness=w*w;
        if(zeta<=1){
            const double angle=u*std::sqrt((1-zeta)*(1+zeta));
            const double decay=std::exp(-q);
            const double sinc=angle==0?1:std::sin(angle)/angle;
            const double cosine=std::cos(angle);
            position=decay*(cosine+q*sinc);
            speed=decay*(cosine-q*sinc);
            travel=decay*dt*sinc;
            drive=(1-position)/stiffness;
        }else{
            // Two decaying real roots. Never form cosh or exp(+large).
            const double h=std::sqrt((zeta-1)*(zeta+1));
            const double slow=-w/(zeta+h), fast=-w*(zeta+h);
            const double diff=2*w*h;
            const double decay=std::exp(slow*dt);
            travel=decay*(-std::expm1(-diff*dt))/diff;
            position=decay-slow*travel;
            speed=std::exp(fast*dt)+slow*travel;
            drive=(-std::expm1(slow*dt)+slow*travel)/stiffness;
        }
        // Avoid losing the acceleration term to cancellation on tiny steps.
        if(u<.001 && q<.001)
            drive=dt*dt*(.5-q/3+(4*q*q-u*u)/24+q*(u*u-2*q*q)/30);
    }
};

} // namespace

void SecondaryMotion::ChannelState::constrain(const MotionChannel& c) noexcept {
    for(unsigned i=0;i<3;++i){
        const double lower=c.lower[i],upper=c.upper[i];
        position[i]=std::clamp(position[i],lower,upper);
        if((position[i]>=upper && velocity[i]>0) || (position[i]<=lower && velocity[i]<0))
            velocity[i]=0;
    }
}

bool SecondaryMotion::ChannelState::advance(const MotionChannel& c,double dt) noexcept {
    const Response response(c.frequencyHz,c.dampingRatio,dt);
    for(unsigned i=0;i<3;++i){
        if(c.lower[i]==c.upper[i]) continue;
        const double x=position[i],v=velocity[i],a=c.acceleration[i];
        const double next=response.position*x+response.travel*v+response.drive*a;
        const double rate=response.speed*v+response.travel*(a-response.stiffness*x);
        if(!std::isfinite(next) || !std::isfinite(rate))return false;
        position[i]=next;
        velocity[i]=rate;
    }
    constrain(c);
    return representable(velocity);
}

void SecondaryMotion::reset() noexcept {
    *this=SecondaryMotion{};
}

MotionReport SecondaryMotion::update(Modules modules,Frame frame,TransferKey key,
                                      const MotionInput& input) noexcept {
    const bool linear=modules.enabled(Module::LinearMotion);
    const bool angular=modules.enabled(Module::AngularMotion);
    const bool validFrame=key.session && key.instance && key.generation && frame.session==key.session &&
                          frame.tick && frame.capturedNs && std::isfinite(frame.dt) && frame.dt>=0;
    if(validFrame && key.session==key_.session && (frame.tick<tick_ || frame.capturedNs<capturedNs_))
        return {MotionState::OutOfOrder};
    if(!linear && !angular){
        reset();
        // Keep the frame stamp only. Re-enabling during this redraw cannot
        // integrate a drive for a second time or bring a prior motion back.
        if(validFrame){
            key_=key;
            tick_=frame.tick;
            capturedNs_=frame.capturedNs;
        }
        return {MotionState::Disabled};
    }
    if(!validFrame){
        reset();
        return {MotionState::Invalid};
    }
    if(key!=key_){
        reset();
        key_=key;
    }
    if(!linear)linear_={};
    if(!angular)angular_={};
    if((linear && !validChannel(input.linear)) || (angular && !validChannel(input.angular))){
        reset();
        return {MotionState::Invalid};
    }
    if(linear)linear_.constrain(input.linear);
    if(angular)angular_.constrain(input.angular);
    const MotionState state=frame.tick==tick_?MotionState::Repeated:
                            frame.dt==0?MotionState::Paused:MotionState::Advanced;
    if(state==MotionState::Advanced &&
       ((linear && !linear_.advance(input.linear,frame.dt)) ||
        (angular && !angular_.advance(input.angular,frame.dt)))){
        reset();
        return {MotionState::Invalid};
    }
    tick_=frame.tick;
    capturedNs_=frame.capturedNs;
    return {state,linear_.position.cast<float>(),angular_.position.cast<float>(),
            linear_.velocity.cast<float>(),angular_.velocity.cast<float>()};
}

Vec3d MotionTransform::rotationDelta(const Vec3d& p) const noexcept {
    // Compute (R-I)p directly. Retain small diagonal terms that would
    // disappear on adding 1, and avoid subtracting two large world positions.
    return {
        diagonalDelta_[0]*p.x()+rows_[0][1]*p.y()+rows_[0][2]*p.z(),
        rows_[1][0]*p.x()+diagonalDelta_[1]*p.y()+rows_[1][2]*p.z(),
        rows_[2][0]*p.x()+rows_[2][1]*p.y()+diagonalDelta_[2]*p.z()
    };
}

MotionTransform MotionReport::transform(Vec3 pivot) const noexcept {
    MotionTransform result;
    if((state!=MotionState::Advanced && state!=MotionState::Paused && state!=MotionState::Repeated) ||
       !pivot.allFinite() || !translation.allFinite() || !rotation.allFinite()){
        result.valid_=false;
        return result;
    }
    result.pivot_=pivot.cast<double>();
    result.translation_=translation.cast<double>();
    const auto vector=rotation.cast<double>();
    const double angle=vector.norm();
    if(angle>0){
        const auto axis=vector/angle;
        const double h=std::sin(.5*angle);
        const double sine=2*h*std::cos(.5*angle), versine=2*h*h;
        for(unsigned j=0;j<3;++j){
            Vec3d basis{};
            basis[j]=1;
            const auto tangent=axis.cross(basis);
            const auto delta=tangent*sine+axis.cross(tangent)*versine;
            result.diagonalDelta_[j]=delta[j];
            for(unsigned i=0;i<3;++i)result.rows_[i][j]+=delta[i];
        }
    }
    const auto shift=result.translation_-result.rotationDelta(result.pivot_);
    for(unsigned i=0;i<3;++i)result.rows_[i][3]=shift[i];
    return result;
}

bool MotionTransform::tryOffsetAt(Vec3 point,Vec3& delta) const noexcept {
    delta={};
    if(!valid_ || !point.allFinite())return false;
    const auto shift=translation_+rotationDelta(point.cast<double>()-pivot_);
    if(!representable(shift))return false;
    delta=shift.cast<float>();
    return true;
}

Vec3 MotionTransform::offsetAt(Vec3 point) const noexcept {
    Vec3 delta;
    (void)tryOffsetAt(point,delta);
    return delta;
}

Vec3 MotionReport::offsetAt(Vec3 point,Vec3 pivot) const noexcept {
    return transform(pivot).offsetAt(point);
}
} // namespace surface
