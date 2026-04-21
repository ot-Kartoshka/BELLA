#pragma once
#include <array>
#include <cstdint>
#include <expected>
#include "Errors.h"


inline constexpr std::array<uint64_t, 15> SMALL_PRIMES{
    2u, 3u, 5u, 7u, 11u, 13u, 17u, 19u, 23u, 29u, 31u, 37u, 41u, 43u, 47u
};

std::expected<uint64_t, Error> trial_division(uint64_t n) noexcept;

bool pascal_divisible(uint64_t n, uint64_t m) noexcept;

std::expected<uint64_t, Error> trial_division_pascal(uint64_t n) noexcept;