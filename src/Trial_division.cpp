#include "../include/Trial_division.h"
#include <array>

std::expected<uint64_t, Error> trial_division(uint64_t n) noexcept {
    if (n < 2u) return std::unexpected(Error::InvalidInput);
    for (const uint64_t p : SMALL_PRIMES) {
        if (n % p == 0u && p < n) return p;
    }
    return std::unexpected(Error::FactorNotFound);
}

static constexpr uint64_t kBase = 1000000u; 

bool pascal_divisible(uint64_t n, uint64_t m) noexcept {
    if (m == 0u) return false;
    if (m == 1u) return true;

    uint64_t remainder = 0u;
    uint64_t r = 1u;

    uint64_t tmp = n;
    while (tmp > 0u) {
        const uint64_t digit = tmp % kBase;
        tmp /= kBase;

        remainder = (remainder + (digit % m) * (r % m)) % m;

        r = (r * (kBase % m)) % m;
    }
    return remainder == 0u;
}

std::expected<uint64_t, Error> trial_division_pascal(uint64_t n) noexcept {
    if (n < 2u) {
        return std::unexpected(Error::InvalidInput);
    }

    for (const uint64_t p : SMALL_PRIMES) {
        if (pascal_divisible(n, p) && p < n) return p;
    }
    return std::unexpected(Error::FactorNotFound);
}