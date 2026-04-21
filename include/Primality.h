#pragma once
#include <cstdint>


bool miller_rabin(uint64_t n) noexcept;

bool solovay_strassen(uint64_t n, int k = 20) noexcept;

bool is_prime(uint64_t n) noexcept;