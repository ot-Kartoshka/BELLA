#pragma once
#include <cstdint>
#include <expected>
#include "Errors.h"


std::expected<uint64_t, Error> pollard_rho_once(uint64_t n, uint64_t x0 = 2u, uint64_t c = 1u) noexcept;

std::expected<uint64_t, Error> pollard_rho(uint64_t n, uint32_t max_attempts = 50u) noexcept;