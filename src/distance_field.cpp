#include <surface/distance_field.hpp>
#include <stdexcept>
#include <utility>

namespace surface {
namespace {
constexpr double floatLimit = (std::numeric_limits<float>::max)();
bool validPose(const FieldPose& f) {
    const auto a=f.x, b=f.y, c=f.z;
    constexpr float eps=1.e-4f;
    return f.translation.allFinite() && std::abs(a.squaredNorm()-1)<eps
        && std::abs(b.squaredNorm()-1)<eps && std::abs(c.squaredNorm()-1)<eps
        && std::abs(a.dot(b))<eps && std::abs(b.dot(c))<eps && std::abs(c.dot(a))<eps;
}
double fade(double t) {
    t=std::clamp(t,0.,1.);
    return t*t*(3.-2.*t);
}
double blend(double a,double b,double t) { return a+(b-a)*t; }

// Use the same eight corners for interpolation and all three partial derivatives. Coordinates are in grid cells.
struct Cell {
    double value;
    Vec3d slope;
};
Cell readCell(const std::int16_t* v,std::size_t row,std::size_t slab,Vec3d t) {
    const double a=v[0], b=v[1], c=v[row], d=v[row+1],
                 e=v[slab], f=v[slab+1], g=v[slab+row], h=v[slab+row+1];
    const double x=t.x(), y=t.y(), z=t.z();
    const double l=blend(a,b,x), r=blend(c,d,x), p=blend(e,f,x), q=blend(g,h,x);
    const double low=blend(l,r,y), high=blend(p,q,y);
    return {blend(low,high,z),
            {blend(blend(b-a,d-c,y),blend(f-e,h-g,y),z),blend(r-l,q-p,z),high-low}};
}
double readShare(const std::uint8_t* v,std::size_t row,std::size_t slab,Vec3d t) {
    auto plane=[&](std::size_t i) {
        return blend(blend(v[i],v[i+1],t.x()),blend(v[i+row],v[i+row+1],t.x()),t.y());
    };
    return blend(plane(0),plane(slab),t.z())/255.;
}
struct Hit {
    Vec3d direction{};
    double distance{}, share{}, border{};
};
bool lookup(const FieldGrid& g,const FieldPose& f,Vec3d position,Hit& hit) {
    const Vec3d a=f.x.cast<double>(), b=f.y.cast<double>(), c=f.z.cast<double>();
    const Vec3d d=position-f.translation.cast<double>();
    const Vec3d local{d.dot(a),d.dot(b),d.dot(c)};
    const Vec3d coord=(local-g.origin.cast<double>())/g.spacing;
    Vec3d t;
    std::size_t i[3];
    hit.border=floatLimit;
    for (U k=0;k<3;++k) {
        const U last=g.size[k]-1;
        const double u=coord[k];
        if (u<0. || u>last) return false;
        hit.border=std::min(hit.border,std::min(u,last-u));
        i[k]=std::min(static_cast<U>(u),last-1u);
        t[k]=u-i[k];
    }
    const std::size_t row=g.size[0], slab=row*g.size[1];
    const std::size_t first=i[0]+i[1]*row+i[2]*slab;
    const auto& values=f.variant && !g.variants[f.variant-1].empty() ?
                       g.variants[f.variant-1] : g.distance;
    const Cell s=readCell(values.data()+first,row,slab,t);
    hit.distance=s.value*g.unit;
    const auto n=a*s.slope.x()+b*s.slope.y()+c*s.slope.z();
    const double length=n.norm();
    hit.direction=length>1.e-10 ? n/length : Vec3d{};
    hit.share=g.share.empty() ? 1. : readShare(g.share.data()+first,row,slab,t);
    return true;
}
struct Mixture {
    Hit nearest{};
    bool found{};
    double weight{}, weighted{};
    Vec3d direction{};
    void add(const Hit& h,double gap,const FieldOptions& opt) {
        if (h.share>=opt.shareHigh && (!found || h.distance<nearest.distance)) {
            nearest=h;
            found=true;
        }
        const double edge=opt.fadeCells>0 ? std::min(1.,h.border/opt.fadeCells) : 1.;
        const double nearWeight=opt.nearBand>0 ? 1.-fade((h.distance-gap)/opt.nearBand) :
                                                 (h.distance<=gap ? 1. : 0.);
        const double w=edge*nearWeight*fade((h.share-opt.shareLow)/(opt.shareHigh-opt.shareLow));
        weight+=w;
        weighted+=h.distance*w;
        direction+=h.direction*w;
    }
    FieldSample result(double minWeight) const {
        if (weight<=minWeight) {
            if (!found) return {};
            return {nearest.direction.cast<float>(),static_cast<float>(nearest.distance),true,true};
        }
        const double length=direction.norm();
        const Vec3 n=length>1.e-6*weight ? (direction/length).cast<float>() : Vec3{};
        return {n,static_cast<float>(weighted/weight),true,false};
    }
};
} // namespace

void DistanceField::bind(std::vector<FieldGrid> grids) {
    for (const auto& g: grids) {
        if (!g.origin.allFinite() || !(g.spacing>0 && std::isfinite(g.spacing)) ||
            !(g.unit>0 && g.unit<=floatLimit/32768.))
            throw std::invalid_argument("Invalid field scale or origin");
        std::size_t n=1;
        for (U axis:g.size) {
            if (axis<2 || axis>g.distance.size()/n)
                throw std::invalid_argument("Invalid field size");
            n*=axis;
        }
        if (n!=g.distance.size() || (!g.share.empty() && g.share.size()!=n))
            throw std::invalid_argument("Field buffer length mismatch");
        for (const auto& v:g.variants)
            if (!v.empty() && v.size()!=n)
                throw std::invalid_argument("Field variant length mismatch");
    }
    checked_.assign(grids.size(),0);
    touched_.clear();
    grids_=std::move(grids);
    output_.clear();
    samples_.clear();
}

FieldReport DistanceField::project(Modules modules,std::span<const Vec3> positions,
    std::span<const FieldPose> poses,std::span<const FieldPoint> points,FieldOptions opt) {
    FieldReport report{};
    if (!modules.enabled(Module::DistanceField)) {
        report.state=FieldState::Disabled;
        return report;
    }
    if (poses.size()!=grids_.size() || opt.passes<1 || opt.passes>8 ||
        !(opt.shareLow>=0 && opt.shareLow<opt.shareHigh && opt.shareHigh<=1)) return report;
    for (float value: {opt.maxCorrection,opt.nearBand,opt.fadeCells,opt.minWeight})
        if (!std::isfinite(value) || value<0) return report;
    auto budget=[&] { report.state=FieldState::BudgetLimit; return report; };
    if (points.size()>opt.maxPoints) return budget();
    // Nearby points often share a few bones. Validate poses and variant indices only once.
    for (U id:touched_) checked_[id]=0;
    touched_.clear();
    output_.resize(points.size());
    samples_.resize(points.size());
    std::size_t index=0;
    for (const auto& p:points) {
        const U vertex=p.input.vertex;
        if (vertex>=positions.size() || !positions[vertex].allFinite() ||
            !p.input.delta.allFinite() || !std::isfinite(p.clearance) || p.clearance<0)
            return report;
        const auto base=positions[vertex].cast<double>(), initial=p.input.delta.cast<double>();
        Vec3 delta=p.input.delta;
        FieldSample sample{};
        bool limited=false;
        for (U pass=0;;++pass) {
            // Charge the budget for rejected candidates and final validation as well as hits.
            if (p.candidates.size()>opt.maxChecks-report.checks) return budget();
            const Vec3d at=base+delta.cast<double>();
            if (at.cwiseAbs().maxCoeff()>floatLimit) return report;
            Mixture mix;
            std::size_t previous=0;
            for (U id:p.candidates) {
                if (pass==0) {
                    if (id>=grids_.size() || previous>id) return report;
                    if (!checked_[id]) {
                        if (!validPose(poses[id]) || poses[id].variant>grids_[id].variants.size())
                            return report;
                        touched_.push_back(id);
                        checked_[id]=1;
                    }
                    previous=std::size_t(id)+1;
                }
                ++report.checks;
                Hit h;
                if (!lookup(grids_[id],poses[id],at,h)) continue;
                ++report.cells;
                mix.add(h,p.clearance,opt);
            }
            sample=mix.result(opt.minWeight);
            if (!sample.covered || !(sample.distance<p.clearance) || pass==opt.passes ||
                opt.maxCorrection==0 || sample.normal.squaredNorm()==0) break;
            const double depth=double(p.clearance)-sample.distance;
            Vec3d shift=delta.cast<double>()-initial+sample.normal.cast<double>()*depth;
            const double move=shift.norm();
            if (move>opt.maxCorrection) {
                shift*=opt.maxCorrection/move;
                limited=true;
            }
            const Vec3d wanted=initial+shift;
            if (wanted.cwiseAbs().maxCoeff()>floatLimit) return report;
            Vec3 next=wanted.cast<float>();
            if ((next.cast<double>()-initial).norm()>opt.maxCorrection) {
                // Respect the displacement cap after rounding to float.
                for (U a=0;a<3;++a) next[a]=std::nextafter(next[a],p.input.delta[a]);
                if ((next.cast<double>()-initial).norm()>opt.maxCorrection) return report;
                limited=true;
            }
            if ((next.cast<double>()-delta.cast<double>()).squaredNorm()==0) break;
            delta=next;
        }
        if (!sample.covered) ++report.uncovered;
        else if (sample.distance<p.clearance) {
            const double depth=double(p.clearance)-sample.distance;
            if (depth>floatLimit) return report;
            ++report.unresolved;
            if (sample.normal.squaredNorm()==0) ++report.flat;
            report.maxResidual=std::max(report.maxResidual,static_cast<float>(depth));
        }
        if (limited) ++report.limited;
        output_[index]={vertex,delta};
        samples_[index++]=sample;
    }
    report.offsets=output_;
    report.samples=samples_;
    report.state=report.uncovered || report.unresolved ? FieldState::Limited : FieldState::Ready;
    return report;
}
} // namespace surface
