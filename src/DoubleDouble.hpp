// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

#ifndef JOSIM_DOUBLE_DOUBLE_HPP
#define JOSIM_DOUBLE_DOUBLE_HPP

#include <cmath>
#include <type_traits>

namespace JoSIM::domains {

// The sum of two doubles, the second at most half a unit in the last place of the first: about 32 digits. For processors
// and compilers without the 80-bit registers of x86. It relies on every operation being rounded to double.
class DoubleDouble {
    double high = 0, low = 0;
    constexpr DoubleDouble(double h, double l) : high(h), low(l) {}

    // Sums and products of two doubles without any error; `packed` needs |a| >= |b|.
    static DoubleDouble packed(double a, double b) { const double s = a + b; return {s, b - (s - a)}; }
    static DoubleDouble sum(double a, double b) { const double s = a + b, t = s - a; return {s, (a - (s - t)) + (b - t)}; }
    static DoubleDouble product(double a, double b) {
        const double p = a * b;
#if defined(__aarch64__) || defined(_M_ARM64)
        return {p, std::fma(a, b, -p)};
#else // no such instruction on every x86 processor: products of the upper and lower halves are exact
        const auto upper = [](double x) { const double t = 134217729.0 * x; return t - (t - x); };
        const double a1 = upper(a), a2 = a - a1, b1 = upper(b), b2 = b - b1;
        return {p, ((a1 * b1 - p) + a1 * b2 + a2 * b1) + a2 * b2};
#endif
    }

  public:
    constexpr DoubleDouble() = default;
    template <class T, class = std::enable_if_t<std::is_arithmetic_v<T>>>
    constexpr DoubleDouble(T x) : high(static_cast<double>(x)) {}
    explicit operator double() const { return high; }

    friend DoubleDouble operator-(DoubleDouble a) { return {-a.high, -a.low}; }
    friend DoubleDouble operator+(DoubleDouble a, DoubleDouble b) {
        const DoubleDouble s = sum(a.high, b.high), t = sum(a.low, b.low), u = packed(s.high, s.low + t.high);
        return packed(u.high, u.low + t.low);
    }
    friend DoubleDouble operator-(DoubleDouble a, DoubleDouble b) { return a + -b; }
    friend DoubleDouble operator*(DoubleDouble a, DoubleDouble b) {
        const DoubleDouble p = product(a.high, b.high);
        return packed(p.high, p.low + (a.high * b.low + a.low * b.high));
    }
    friend DoubleDouble operator/(DoubleDouble a, DoubleDouble b) {
        const double first = a.high / b.high;
        const DoubleDouble rest = a - b * first;
        const double second = rest.high / b.high;
        return packed(first, second) + (rest - b * second).high / b.high;
    }
    DoubleDouble& operator+=(DoubleDouble b) { return *this = *this + b; }
    DoubleDouble& operator-=(DoubleDouble b) { return *this = *this - b; }
    DoubleDouble& operator*=(DoubleDouble b) { return *this = *this * b; }
    DoubleDouble& operator/=(DoubleDouble b) { return *this = *this / b; }

    friend bool operator==(DoubleDouble a, DoubleDouble b) { return a.high == b.high && a.low == b.low; }
    friend bool operator!=(DoubleDouble a, DoubleDouble b) { return !(a == b); }
    friend bool operator<(DoubleDouble a, DoubleDouble b) { return a.high < b.high || (a.high == b.high && a.low < b.low); }
    friend bool operator>(DoubleDouble a, DoubleDouble b) { return b < a; }
    friend bool operator<=(DoubleDouble a, DoubleDouble b) { return a < b || a == b; }
    friend bool operator>=(DoubleDouble a, DoubleDouble b) { return b <= a; }
    friend DoubleDouble fabs(DoubleDouble a) { return a.high < 0 ? -a : a; }
};

} // namespace JoSIM::domains
#endif // JOSIM_DOUBLE_DOUBLE_HPP
