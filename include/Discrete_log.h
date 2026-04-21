#pragma once
#include <cstdint>
#include <expected>
#include "Errors.h"
#include <chrono>

std::expected<uint64_t, Error> brute_force_dlp(uint64_t p, uint64_t alpha, uint64_t beta) noexcept;

std::expected<uint64_t, Error> sph(uint64_t p, uint64_t alpha, uint64_t beta) noexcept;

uint64_t modinv(uint64_t a, uint64_t m) noexcept;