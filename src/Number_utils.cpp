#include "../include/Number_utils.h"
#include <cmath>
#include <utility>


int jacobi_symbol(uint64_t a, uint64_t n) noexcept {
    if (n == 1u) return 1;
    a %= n;
    int result = 1;
    while (a != 0u) {
        while ((a & 1u) == 0u) {
            a >>= 1u;
            const uint64_t r8 = n & 7u;         
            if (r8 == 3u || r8 == 5u) result = -result;
        }
        std::swap(a, n);
        if ((a & 3u) == 3u && (n & 3u) == 3u) result = -result;
        a %= n;
    }
    return (n == 1u) ? result : 0;
}


std::expected<uint64_t, Error> parse_number(std::string_view s) noexcept {
    while (!s.empty() && (s.front() == ' ' || s.front() == '\t')) {
        s.remove_prefix(1u);
    }
    while (!s.empty() && (s.back() == ' ' || s.back() == '\t')) {
        s.remove_suffix(1u);
    }
    if (s.empty()) {
        return std::unexpected(Error::InvalidInput);
    }

    int base = 10;

    if (s.size() >= 2u && s[0] == '0') {
        if (s[1] == 'x' || s[1] == 'X') {
            base = 16;
            s.remove_prefix(2u);
        }
        else if (s[1] == 'b' || s[1] == 'B') {
            base = 2;
            s.remove_prefix(2u);
        }
    }

    if (s.empty()) {
        return std::unexpected(Error::ParseError);
    }

    __uint128_t value = 0u;
    constexpr __uint128_t kMax64 = static_cast<__uint128_t>(UINT64_MAX);

    for (const char c : s) {
        int digit = -1;
        if (c >= '0' && c <= '9') {
            digit = c - '0';
        }
        else if (base == 16 && c >= 'a' && c <= 'f') {
            digit = c - 'a' + 10;
        }
        else if (base == 16 && c >= 'A' && c <= 'F') {
            digit = c - 'A' + 10;
        }

        if (digit < 0 || digit >= base) {
            return std::unexpected(Error::NotANumber);
        }

        value = value * static_cast<unsigned>(base) + static_cast<unsigned>(digit);

        if (value > kMax64) {
            return std::unexpected(Error::Overflow);
        }
    }
    return static_cast<uint64_t>(value);
}


uint64_t isqrt_u64(uint64_t n) noexcept {
    if (n == 0u) return 0u;
    uint64_t x = static_cast<uint64_t>(std::sqrt(static_cast<double>(n)));
    while (x > 0u && static_cast<__uint128_t>(x) * x > static_cast<__uint128_t>(n)) {
        --x;
    }

    while (static_cast<__uint128_t>(x + 1u) * (x + 1u) <= static_cast<__uint128_t>(n)) {
        ++x;
    }
    return x;
}