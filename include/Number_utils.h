#pragma once
#include <concepts>
#include <cstdint>
#include <expected>
#include <string_view>
#include <utility>   
#include "Errors.h"


template<std::unsigned_integral T>
constexpr T modmul(T a, T b, T mod) noexcept {
    return static_cast<T>( (static_cast<__uint128_t>(a) % mod) * (static_cast<__uint128_t>(b) % mod) % static_cast<__uint128_t>(mod) );
}

template<std::unsigned_integral T>
constexpr T modpow(T base, T exp, T mod) noexcept {
    if (mod == T{ 1 }) {
        return T{ 0 };
    }

    T result{ 1 };
    base %= mod;
    while (exp > T{ 0 }) {
        if (exp & T{ 1 }) {
            result = modmul(result, base, mod);
        }
        base = modmul(base, base, mod);
        exp >>= T{ 1 };
    }
    return result;
}

template<std::unsigned_integral T>
constexpr T gcd(T a, T b) noexcept {
    while (b != T{ 0 }) {
        const T r = a % b;
        a = b;
        b = r;
    }
    return a;
}

template<std::unsigned_integral T>
constexpr T abs_diff(T a, T b) noexcept {
    return (a >= b) ? (a - b) : (b - a);
}

int jacobi_symbol(uint64_t a, uint64_t n) noexcept;

std::expected<uint64_t, Error> parse_number(std::string_view s) noexcept;

uint64_t isqrt_u64(uint64_t n) noexcept;