// Copyright (c) 2026 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)

// The numbers in output files: fixed examples, and a comparison with the standard library for difficult values.

#include "../src/NumberText.hpp"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>

using JoSIM::detail::NumberText;

std::string scientific(double value) {
    char text[NumberText::longest];
    return {text, NumberText::get().scientific(text, value)};
}

std::string general(double value) {
    char text[NumberText::longest];
    return {text, NumberText::get().general(text, value)};
}

void expect(double value, const std::string& with_six_decimals, const std::string& with_six_digits) {
    if (scientific(value) != with_six_decimals || general(value) != with_six_digits) {
        throw std::runtime_error("Expected " + with_six_decimals + " and " + with_six_digits + " but got " + scientific(value) + " and " +
                                 general(value));
    }
}

void examples() {
    expect(0., "0.000000e+00", "0");
    expect(-0., "-0.000000e+00", "-0");
    expect(1., "1.000000e+00", "1");
    expect(-2.5e-13, "-2.500000e-13", "-2.5e-13");
    expect(2.067833848e-15, "2.067834e-15", "2.06783e-15");
    expect(6.283185307179586, "6.283185e+00", "6.28319");
    expect(1e-4, "1.000000e-04", "0.0001");
    expect(1.234567e-5, "1.234567e-05", "1.23457e-05");
    expect(-0.0312, "-3.120000e-02", "-0.0312");
    expect(120., "1.200000e+02", "120");
    expect(100000., "1.000000e+05", "100000");
    expect(1e6, "1.000000e+06", "1e+06");
    // Rounded up to the next power of ten.
    expect(9.99999951e-7, "1.000000e-06", "1e-06");
    expect(999999.6, "9.999996e+05", "1e+06");
    expect(99999.96, "9.999996e+04", "100000");
    expect(9.9999949e99, "9.999995e+99", "9.99999e+99");
    expect(9.9999996e99, "1.000000e+100", "1e+100");
    // Exactly between two texts: the last digit becomes even.
    expect(1048576.5, "1.048576e+06", "1.04858e+06");
    expect(1048577.5, "1.048578e+06", "1.04858e+06");
    expect(104857.5, "1.048575e+05", "104858");
    expect(104858.5, "1.048585e+05", "104858");
    expect(10000005., "1.000000e+07", "1e+07");
    expect(10000015., "1.000002e+07", "1e+07");
    // Above the middle, but by less than 10^-12 of the last digit.
    expect(2.4160165e-14, "2.416017e-14", "2.41602e-14");
    expect(0.0003655245, "3.655245e-04", "0.000365525");
    expect(1.217935e-24, "1.217935e-24", "1.21794e-24");
    expect(5.955545e-28, "5.955545e-28", "5.95555e-28");
    // The extremes, and values that are not numbers.
    expect(std::numeric_limits<double>::max(), "1.797693e+308", "1.79769e+308");
    expect(std::numeric_limits<double>::min(), "2.225074e-308", "2.22507e-308");
    expect(-std::numeric_limits<double>::denorm_min(), "-4.940656e-324", "-4.94066e-324");
    expect(std::numeric_limits<double>::infinity(), "inf", "inf");
    expect(-std::numeric_limits<double>::infinity(), "-inf", "-inf");
    expect(std::numeric_limits<double>::quiet_NaN(), "nan", "nan");
}

void compare(double value) {
    char with_six_decimals[64], with_six_digits[64];
    std::snprintf(with_six_decimals, sizeof(with_six_decimals), "%.6e", value);
    std::snprintf(with_six_digits, sizeof(with_six_digits), "%.6g", value);
    expect(value, with_six_decimals, with_six_digits);
}

double neighbour(double value, int64_t distance) {
    int64_t bits;
    std::memcpy(&bits, &value, sizeof(bits));
    bits += distance;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

void against_the_library() {
    std::mt19937_64 random(82218);
    // Around the powers of ten and of two, where the exponent changes.
    for (int exponent = -307; exponent <= 308; ++exponent) {
        const double power = std::strtod(("1e" + std::to_string(exponent)).c_str(), nullptr);
        for (int64_t distance = -3; distance <= 3; ++distance) { compare(neighbour(power, distance)); }
    }
    for (int exponent = -1074; exponent < 1024; ++exponent) {
        compare(std::ldexp(1., exponent));
        compare(neighbour(std::ldexp(1., exponent), 1));
    }
    for (int i = 0; i < 40000; ++i) {
        const uint64_t bits = random();
        double any;
        std::memcpy(&any, &bits, sizeof(any));
        if (std::isfinite(any)) { compare(any); }
        // Of the size of phases, voltages, currents and times.
        compare(std::ldexp(static_cast<double>(static_cast<int64_t>(bits)), -static_cast<int>(random() % 128)));
        // Almost halfway between two texts, where the last digit is decided.
        const auto digits = std::to_string(1000000 + bits % 9000000) + "5e" + std::to_string(static_cast<int>(random() % 600) - 307);
        compare(neighbour(std::strtod(digits.c_str(), nullptr), static_cast<int64_t>(random() % 5) - 2));
    }
}

int main() {
    try {
        examples();
        against_the_library();
        std::cout << "Numbers are written like the standard library writes them\n";
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
