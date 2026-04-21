#pragma once
#include <cstdint>
#include <expected>
#include "Errors.h"

std::expected<uint64_t, Error> quadratic_sieve(uint64_t n) noexcept;