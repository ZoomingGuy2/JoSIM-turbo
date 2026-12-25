// Copyright (c) 2025 Johannes Delport
// This code is licensed under MIT license (see LICENSE for details)
#ifndef JOSIM_NUMBER_TEXT_HPP
#define JOSIM_NUMBER_TEXT_HPP

// Writes doubles with the same characters as printf("%.6e") and printf("%.6g"), several times faster. Output files hold
// millions of numbers, and std::to_chars, which is fast too, is missing in the libraries that some packages are built
// with.
//
// A number is multiplied by the power of ten that puts all digits to be printed before the point, in 128-bit integers.
// The powers from 10^0 to 10^27 fit into 64 bits, so for numbers from 10^-21 to 10^7 the product has no error at all.
// Other powers are cut to 64 bits. If that leaves the last digit undecided, the standard library writes the number.

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <locale>
#include <sstream>
#include <string>

namespace JoSIM::detail {

class NumberText {
  public:
    static constexpr size_t longest = 16; // "-1.234567e-308"
    static const NumberText& get() {
        static const NumberText instance;
        return instance;
    }
    // Both write to a buffer for `longest` characters and return the end of the text.
    char* scientific(char* to, double value) const { // one digit before the point and six after it
        const Decimal number = round_to<7>(value);
        if (!number.decided) { return library(to, value, true); }
        if (std::signbit(value)) { *to++ = '-'; }
        *to++ = static_cast<char>('0' + number.digits / 1000000);
        *to++ = '.';
        return exponent(six_digits(to, number.digits % 1000000), number.exponent);
    }
    char* general(char* to, double value) const { // six significant digits without zeros at the end
        const Decimal number = round_to<6>(value);
        if (!number.decided) { return library(to, value, false); }
        if (std::signbit(value)) { *to++ = '-'; }
        char digits[6];
        six_digits(digits, number.digits);
        int length = 6;
        while (length > 1 && digits[length - 1] == '0') { --length; }
        const bool with_exponent = number.exponent < -4 || number.exponent >= 6;
        int before = 1; // digits before the point
        if (!with_exponent && number.exponent >= 0) { before = number.exponent + 1; }
        if (!with_exponent && number.exponent < 0) {
            *to++ = '0';
            *to++ = '.';
            for (int i = number.exponent + 1; i < 0; ++i) { *to++ = '0'; }
            before = length; // no other point
        }
        for (int i = 0; i < before || i < length; ++i) {
            if (i == before) { *to++ = '.'; }
            *to++ = digits[i];
        }
        return with_exponent ? exponent(to, number.exponent) : to;
    }
    // 10^k is significand(k), or up to one more, times 2^(binary_exponent(k) - 63).
    static constexpr int first_power = -323, last_power = 330;
    uint64_t significand(int k) const { return powers_[static_cast<size_t>(k - first_power)]; }
    static constexpr int binary_exponent(int k) { return (k * 217706) >> 16; } // of 10^k, rounded down

  private:
    struct Decimal {
        uint32_t digits;
        int exponent; // of the first digit
        bool decided;
    };
    struct Product {
        uint64_t high, low;
    };
    std::array<uint64_t, last_power - first_power + 1> powers_;
    std::array<char, 200> pairs_; // 00 01 02 ... 99

    // Big integers of 32-bit digits, the lowest first: 5^k for the positive powers, 2^895 / 5^k for the negative ones.
    static constexpr size_t big = 28;
    static uint64_t highest_bits(const std::array<uint32_t, big>& number) {
        size_t top = big - 1;
        while (number[top] == 0) { --top; }
        const auto digit = [&](size_t below) { return below > top ? uint64_t(0) : uint64_t(number[top - below]); };
        uint64_t bits = digit(0) << 32 | digit(1), next = digit(2) << 32;
        for (; !(bits >> 63); next <<= 1) { bits = bits << 1 | next >> 63; }
        return bits;
    }
    NumberText() {
        std::array<uint32_t, big> number{};
        number[0] = 1;
        for (int k = 0; k <= last_power; ++k) {
            powers_[static_cast<size_t>(k - first_power)] = highest_bits(number);
            uint64_t carry = 0;
            for (auto& digit : number) {
                carry += uint64_t(digit) * 5;
                digit = static_cast<uint32_t>(carry);
                carry >>= 32;
            }
        }
        number.fill(0);
        number[big - 1] = uint32_t(1) << 31;
        for (int k = -1; k >= first_power; --k) {
            uint64_t rest = 0;
            for (size_t i = big; i-- > 0;) {
                rest = rest << 32 | number[i];
                number[i] = static_cast<uint32_t>(rest / 5);
                rest %= 5;
            }
            powers_[static_cast<size_t>(k - first_power)] = highest_bits(number);
        }
        for (size_t i = 0; i < 100; ++i) {
            pairs_[2 * i] = static_cast<char>('0' + i / 10);
            pairs_[2 * i + 1] = static_cast<char>('0' + i % 10);
        }
    }

    static Product multiply(uint64_t a, uint64_t b) {
#ifdef __SIZEOF_INT128__
        __extension__ typedef unsigned __int128 Wide;
        const Wide product = static_cast<Wide>(a) * b;
        return {static_cast<uint64_t>(product >> 64), static_cast<uint64_t>(product)};
#else
        const uint64_t mask = 0xffffffff, a0 = a & mask, a1 = a >> 32, b0 = b & mask, b1 = b >> 32;
        const uint64_t low = a0 * b0, middle = a1 * b0 + (low >> 32), other = a0 * b1 + (middle & mask);
        return {a1 * b1 + (middle >> 32) + (other >> 32), other << 32 | (low & mask)};
#endif
    }
    // Rounds to a number of significant digits, a tie to the even last digit. The sign is ignored.
    template <int Count> Decimal round_to(double value) const {
        uint64_t bits;
        std::memcpy(&bits, &value, sizeof(bits));
        int binary = static_cast<int>(bits >> 52 & 0x7ff);
        // The value is x * 2^(binary - 63), and x has its highest bit set.
        uint64_t x = bits << 11;
        if (binary == 0) { // zero, or too small for a normal double
            if (x == 0) { return {0, 0, true}; }
            for (binary = 1; !(x >> 63); --binary) { x <<= 1; }
        }
        if (binary == 0x7ff) { return {0, 0, false}; } // not finite
        x |= uint64_t(1) << 63;
        binary -= 1023;
        int decimal = (binary * 315653) >> 20; // log10(2^binary), rounded down: right or one too small
        const int next = binary_exponent(decimal + 1);
        decimal += binary > next || (binary == next && x >= significand(decimal + 1));

        const int power = Count - 1 - decimal;
        const Product product = multiply(x, significand(power));
        const int shift = 62 - binary - binary_exponent(power);
        const uint64_t half = uint64_t(1) << (shift - 1), rest = product.high & (2 * half - 1);
        auto digits = static_cast<uint32_t>(product.high >> shift);
        const bool exact = power >= 0 && power <= 27;
        // The upper half of an inexact product is right or one too small.
        if (rest == half - 1 && !exact) { return {0, 0, false}; }
        digits += rest > half || (rest == half && (!exact || product.low != 0 || (digits & 1)));
        constexpr uint32_t limit = Count == 7 ? 10000000 : 1000000;
        static_assert(Count == 6 || Count == 7);
        if (digits == limit) { return {limit / 10, decimal + 1, true}; }
        return {digits, decimal, true};
    }
    char* two_digits(char* to, uint32_t number) const {
        std::memcpy(to, &pairs_[2 * number], 2);
        return to + 2;
    }
    char* six_digits(char* to, uint32_t number) const {
        return two_digits(two_digits(two_digits(to, number / 10000), number / 100 % 100), number % 100);
    }
    char* exponent(char* to, int number) const { // with at least two digits
        *to++ = 'e';
        *to++ = number < 0 ? '-' : '+';
        auto size = static_cast<uint32_t>(number < 0 ? -number : number);
        if (size >= 100) {
            *to++ = static_cast<char>('0' + size / 100);
            size %= 100;
        }
        return two_digits(to, size);
    }
    static char* library(char* to, double value, bool scientific) {
        std::ostringstream stream;
        stream.imbue(std::locale::classic());
        if (scientific) { stream << std::scientific; }
        stream << std::setprecision(6) << value;
        const std::string text = stream.str();
        std::memcpy(to, text.data(), text.size());
        return to + text.size();
    }
};

} // namespace JoSIM::detail
#endif
