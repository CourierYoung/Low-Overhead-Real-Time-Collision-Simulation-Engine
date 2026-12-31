#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace surface {

// The solver uses single precision. Triangle sweeps convert to double before shifting to the local origin.
template<class T>
struct BasicVec3 {
    T values[3]{};

    constexpr BasicVec3() noexcept = default;
    constexpr BasicVec3(T a, T b, T c) noexcept : values{a, b, c} {}

    static constexpr BasicVec3 Zero() noexcept { return {}; }
    static constexpr BasicVec3 Constant(T a) noexcept { return {a, a, a}; }
    static constexpr BasicVec3 UnitX() noexcept { return {1, 0, 0}; }
    static constexpr BasicVec3 UnitY() noexcept { return {0, 1, 0}; }
    static constexpr BasicVec3 UnitZ() noexcept { return {0, 0, 1}; }
    constexpr void setZero() noexcept { *this = Zero(); }
    constexpr void setConstant(T a) noexcept { *this = Constant(a); }

    constexpr T& operator[](std::size_t i) noexcept { return values[i]; }
    constexpr const T& operator[](std::size_t i) const noexcept { return values[i]; }
    constexpr T& x() noexcept { return values[0]; }
    constexpr T& y() noexcept { return values[1]; }
    constexpr T& z() noexcept { return values[2]; }
    constexpr T x() const noexcept { return values[0]; }
    constexpr T y() const noexcept { return values[1]; }
    constexpr T z() const noexcept { return values[2]; }

    template<class To>
    constexpr BasicVec3<To> cast() const noexcept {
        return {static_cast<To>(x()), static_cast<To>(y()), static_cast<To>(z())};
    }

    constexpr BasicVec3 operator-() const noexcept { return {-x(), -y(), -z()}; }
    constexpr BasicVec3 operator+(const BasicVec3& b) const noexcept {
        return {x()+b.x(), y()+b.y(), z()+b.z()};
    }
    constexpr BasicVec3 operator-(const BasicVec3& b) const noexcept {
        return {x()-b.x(), y()-b.y(), z()-b.z()};
    }
    constexpr BasicVec3 operator*(T s) const noexcept { return {x()*s, y()*s, z()*s}; }
    constexpr BasicVec3 operator/(T s) const noexcept { return {x()/s, y()/s, z()/s}; }
    friend constexpr BasicVec3 operator*(T s, const BasicVec3& v) noexcept { return v*s; }
    constexpr BasicVec3& operator+=(const BasicVec3& v) noexcept { return *this = *this+v; }
    constexpr BasicVec3& operator-=(const BasicVec3& v) noexcept { return *this = *this-v; }
    constexpr BasicVec3& operator*=(T s) noexcept { return *this = *this*s; }
    constexpr BasicVec3& operator/=(T s) noexcept { return *this = *this/s; }

    constexpr T dot(const BasicVec3& b) const noexcept {
        return x()*b.x() + (y()*b.y() + z()*b.z());
    }
    constexpr BasicVec3 cross(const BasicVec3& b) const noexcept {
        return {y()*b.z()-z()*b.y(), z()*b.x()-x()*b.z(), x()*b.y()-y()*b.x()};
    }
    constexpr T squaredNorm() const noexcept { return dot(*this); }
    T norm() const noexcept { return std::sqrt(squaredNorm()); }
    bool allFinite() const noexcept {
        return std::isfinite(x()) && std::isfinite(y()) && std::isfinite(z());
    }
    BasicVec3 cwiseAbs() const noexcept {
        return {std::abs(x()), std::abs(y()), std::abs(z())};
    }
    constexpr BasicVec3 cwiseMin(const BasicVec3& b) const noexcept {
        return {(std::min)(x(),b.x()), (std::min)(y(),b.y()), (std::min)(z(),b.z())};
    }
    constexpr BasicVec3 cwiseMax(const BasicVec3& b) const noexcept {
        return {(std::max)(x(),b.x()), (std::max)(y(),b.y()), (std::max)(z(),b.z())};
    }
    constexpr T maxCoeff() const noexcept { return (std::max)(x(),(std::max)(y(),z())); }
};

using Vec3 = BasicVec3<float>;
using Vec3d = BasicVec3<double>;
using V = Vec3;
static_assert(sizeof(Vec3) == 3*sizeof(float));

} // namespace surface
