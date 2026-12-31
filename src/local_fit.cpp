#include <surface/local_fit.hpp>
#include <array>
#include <functional>
#include <stdexcept>
#include <utility>

namespace surface {
namespace {
constexpr U missing = (std::numeric_limits<U>::max)();
using Triangle = std::array<Vec3d,3>;

double unit(double t) { return std::clamp(t,0.,1.); }
Vec3d normal(const Triangle& p) { return (p[1]-p[0]).cross(p[2]-p[0]); }

struct Closest {
    double squared{(std::numeric_limits<double>::max)()};
    Vec3d gap{}, weights{};
    void consider(Vec3d delta, Vec3d w) {
        const double d = delta.squaredNorm();
        if (d < squared) *this = {d,delta,w};
    }
};

struct Segment {
    Vec3d start, direction;
    double length2;

    Vec3d gap(Vec3d p) const {
        const Vec3d v = p-start;
        return length2 > 0 ? v-direction*unit(v.dot(direction)/length2) : v;
    }

    // The closest point can lie inside the face, on an edge or at a vertex. Retain its three barycentric weights.
    Closest nearest(const Triangle& p) const {
        Closest hit;
        const auto n = normal(p);
        const double n2 = n.squaredNorm();
        if (n2 > 0) {
            auto project = [&](Vec3d origin) {
                const auto r = origin-p[0];
                const double v = r.cross(p[2]-p[0]).dot(n)/n2;
                const double w = (p[1]-p[0]).cross(r).dot(n)/n2;
                if (v >= 0 && w >= 0 && v+w <= 1)
                    hit.consider(n*(-r.dot(n)/n2), {1-v-w,v,w});
            };
            project(start);
            if (length2 > 0) {
                project(start+direction);
                const double denom = direction.dot(n);
                if (denom != 0) {
                    const double t = (p[0]-start).dot(n)/denom;
                    if (t > 0 && t < 1) project(start+direction*t);
                }
            }
        }
        for (U i=0; i<3; ++i) {
            const U j=(i+1)%3;
            const auto edge=p[j]-p[i];
            const auto r=start-p[i];
            const double e2=edge.squaredNorm();
            auto sample = [&](double s) {
                Vec3d weights{};
                weights[i]=1-s;
                weights[j]=s;
                hit.consider(gap(p[i]+edge*s),weights);
            };
            sample(0);
            if (e2 == 0) continue;
            sample(unit(r.dot(edge)/e2));
            if (length2 == 0) continue;
            sample(unit((r+direction).dot(edge)/e2));
            const auto cross=edge.cross(direction);
            const double det=cross.squaredNorm();
            if (det > 0) {
                const double s=r.cross(direction).dot(cross)/det;
                if (s>0 && s<1) sample(s);
            }
        }
        return hit;
    }
};
} // namespace

void LocalFit::bind(U vertexCount, std::span<const Face> faces) {
    if (!vertexCount || faces.size() >= missing ||
        faces.size() > (std::numeric_limits<std::size_t>::max)()/3)
        throw std::invalid_argument("Invalid local fit mesh size");
    LocalFit next;
    next.starts_.resize(std::size_t(vertexCount)+1);
    for (const auto& face:faces) {
        if (face.i[0]==face.i[1] || face.i[1]==face.i[2] || face.i[2]==face.i[0])
            throw std::invalid_argument("Repeated index in local fit face");
        for (auto i:face.i) {
            if (i>=vertexCount) throw std::invalid_argument("Invalid local fit face index");
            ++next.starts_[i+1];
        }
    }
    for (std::size_t i=1;i<next.starts_.size();++i) next.starts_[i]+=next.starts_[i-1];
    auto cursor=next.starts_;
    next.neighbors_.resize(faces.size()*3);
    for (U f=0;f<faces.size();++f)
        for (auto i:faces[f].i) next.neighbors_[cursor[i]++]=f;
    next.faces_.assign(faces.begin(),faces.end());
    next.slot_.assign(vertexCount,missing);
    next.seen_.resize(faces.size());
    *this=std::move(next);
}

void LocalFit::clearPatch() noexcept {
    for (auto f:localFaces_) seen_[f]=0;
    for (const auto& v:output_) slot_[v.vertex]=missing;
    output_.clear();
    localFaces_.clear();
    originalNormals_.clear();
}

FitReport LocalFit::fit(Modules modules, std::span<const Vec3> positions,
        std::span<const VertexOffset> active, Capsule shape, LocalFitOptions options) {
    FitReport report;
    if (!modules.enabled(Module::LocalFit)) {
        clearPatch();
        return {FitState::Disabled};
    }
    if (active.size()>options.maxVertices) {
        clearPatch();
        return {FitState::BudgetLimit};
    }
    const std::less<const VertexOffset*> before;
    if (!active.empty() && !output_.empty() && !before(active.data(),output_.data()) &&
        before(active.data(),output_.data()+output_.size())) {
        inputCopy_.assign(active.begin(),active.end());
        active=inputCopy_;
    }
    clearPatch();
    if (slot_.empty() || positions.size()!=slot_.size() || !shape.start.allFinite() ||
        !shape.end.allFinite() || !std::isfinite(shape.radius) || shape.radius<=0 ||
        !std::isfinite(options.maxCorrection) || options.maxCorrection<=0 ||
        !std::isfinite(options.clearance) || options.clearance<0 ||
        !(options.minAreaRatio>0 && options.minAreaRatio<=1) ||
        !options.escapeDirection.allFinite() || !std::isfinite(options.allowedDepth) ||
        options.allowedDepth<0 || options.passes==0 || options.passes>8) return report;
    if (active.size()>slot_.size()) return report;

    for (const auto& v:active) {
        const auto i=v.vertex;
        if (i>=slot_.size() || slot_[i]!=missing || !v.delta.allFinite() ||
            !positions[i].allFinite()) return report;
        output_.push_back(v);
        slot_[i]=static_cast<U>(output_.size()-1);
        for (auto k=starts_[i];k<starts_[i+1];++k) {
            const U f=neighbors_[k];
            if (seen_[f]) continue;
            if (localFaces_.size()>=options.maxFaces) return {FitState::BudgetLimit};
            localFaces_.push_back(f);
            seen_[f]=1;
        }
    }

    report.vertices=active.size();
    report.faces=localFaces_.size();
    const auto start=shape.start.cast<double>(), axis=shape.end.cast<double>()-start;
    const Segment segment{start,axis,axis.squaredNorm()};
    const double radius=double(shape.radius)+options.clearance;
    const double epsilon=std::max(1e-9,radius*1e-6);
    const double tolerance=std::max(epsilon,double(options.allowedDepth));
    const Vec3d low=start.cwiseMin(shape.end.cast<double>())-Vec3d::Constant(radius);
    const Vec3d high=start.cwiseMax(shape.end.cast<double>())+Vec3d::Constant(radius);
    const double cap=options.maxCorrection;
    correction_.assign(active.size(),{});
    auto point = [&](U i) {
        const auto j=slot_[i];
        auto p=positions[i].cast<double>();
        if (j!=missing) p+=output_[j].delta.cast<double>();
        return p;
    };
    auto triangle = [&](const Face& f) -> Triangle {
        return {point(f.i[0]),point(f.i[1]),point(f.i[2])};
    };
    for (auto f:localFaces_) {
        auto p=triangle(faces_[f]);
        for (auto v:p) if (!v.allFinite()) return report;
        const auto n=normal(p);
        if (!(n.squaredNorm()>0)) return report;
        originalNormals_.push_back(n);
    }

    // There is no unique push direction on the axis. Only an explicit direction allows a push past the capsule's far supporting plane.
    auto escape=options.escapeDirection.cast<double>();
    const bool directed=escape.squaredNorm()>0;
    if (directed) escape/=escape.norm();
    auto alongHint = [&](Vec3d p) {
        const double needed=radius+std::max(0.,axis.dot(escape))-(p-start).dot(escape);
        return escape*std::max(0.,needed);
    };
    bool overflow=false;
    auto publish = [&](std::size_t slot) {
        const auto delta=active[slot].delta.cast<double>()+correction_[slot];
        if (!delta.allFinite() || delta.cwiseAbs().maxCoeff()>(std::numeric_limits<float>::max)())
            overflow=true;
        else output_[slot].delta=delta.cast<float>();
    };
    auto move = [&](U slot, Vec3d amount) {
        auto step=correction_[slot]+amount;
        const double length=step.norm();
        if (length>cap) step*=cap/length;
        correction_[slot]=step;
        publish(slot);
    };
    auto scan = [&](bool solve) {
        double worst=0;
        auto depth = [&](double d) {
            worst=std::max(worst,radius-d);
            return solve && radius-d>tolerance;
        };
        for (U i=0;i<active.size();++i) {
            const auto gap=segment.gap(point(active[i].vertex));
            const double distance=gap.norm();
            if (!depth(distance)) continue;
            if (distance>epsilon*.01) move(i,gap*((radius-distance)/distance));
            else if (directed) move(i,alongHint(point(active[i].vertex)));
        }
        for (auto f:localFaces_) {
            const auto& face=faces_[f];
            const auto p=triangle(face);
            // A triangle wholly outside the capsule bounds on any axis must lie farther than the radius from the centerline.
            bool outside=false;
            for (U j=0;j<3;++j) {
                if ((p[0][j]<low[j] && p[1][j]<low[j] && p[2][j]<low[j]) ||
                    (p[0][j]>high[j] && p[1][j]>high[j] && p[2][j]>high[j])) {
                    outside=true;
                    break;
                }
            }
            if (outside) continue;
            ++report.faceQueries;
            const auto hit=segment.nearest(p);
            const double distance=std::sqrt(hit.squared);
            if (!depth(distance)) continue;
            if (distance<=epsilon*.01) {
                if (directed) {
                    for (auto i:face.i) {
                        const auto k=slot_[i];
                        if (k!=missing) move(k,alongHint(point(i)));
                    }
                }
                continue;
            }
            // Distribute motion only to writable vertices. Minimize the sum of squared displacements subject to the contact point correction.
            double sum=0;
            for (U j=0;j<3;++j)
                if (slot_[face.i[j]]!=missing) sum+=hit.weights[j]*hit.weights[j];
            if (sum<1e-12) continue;
            const auto push=hit.gap*((radius-distance)/(distance*sum));
            for (U j=0;j<3;++j) {
                const auto k=slot_[face.i[j]];
                if (k!=missing && hit.weights[j]>0) move(k,push*hit.weights[j]);
            }
        }
        return worst;
    };
    auto safe = [&] {
        for (std::size_t i=0;i<output_.size();++i) {
            const auto& offset=output_[i].delta;
            if (!offset.allFinite() ||
                (offset.cast<double>()-active[i].delta.cast<double>()).norm()>cap*(1+1e-6)) return false;
        }
        for (std::size_t i=0;i<localFaces_.size();++i) {
            const auto& n=originalNormals_[i];
            if (n.dot(normal(triangle(faces_[localFaces_[i]])))<options.minAreaRatio*n.squaredNorm())
                return false;
        }
        return true;
    };
    report.depthBefore=scan(false);
    report.depthAfter=report.depthBefore;
    if (report.depthBefore>tolerance) {
        for (unsigned k=0;k<options.passes;++k) {
            ++report.passes;
            if (scan(true)<=tolerance) break;
        }
        // On a flipped face, collapsed area or deeper penetration, reduce extra corrections across the patch together, down to zero if needed.
        for (unsigned i=0;;++i) {
            if (!overflow && safe()) {
                const double depth=scan(false);
                if (depth<=report.depthBefore) {
                    report.depthAfter=depth;
                    break;
                }
            }
            if (i==3) {
                std::copy(active.begin(),active.end(),output_.begin());
                break;
            }
            overflow=false;
            for (std::size_t j=0;j<output_.size();++j) {
                correction_[j]*=.5;
                publish(j);
            }
        }
    }
    for (std::size_t i=0;i<output_.size();++i) {
        const double delta=(output_[i].delta.cast<double>()-active[i].delta.cast<double>()).norm();
        if (delta>0) ++report.changed;
        report.maxCorrection=std::max(report.maxCorrection,delta);
    }
    report.state=report.depthAfter<=tolerance ? FitState::Ready : FitState::Limited;
    report.offsets=output_;
    return report;
}
} // namespace surface
