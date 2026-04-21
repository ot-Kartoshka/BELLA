#include "../include/Primality.h"
#include "../include/Number_utils.h"
#include <array>
#include <random>

static bool mr_proof_ok(uint64_t n, uint64_t a, uint64_t d, int s) noexcept {
    uint64_t x = modpow(a, d, n);

    if (x == 1u || x == n - 1u) return true;

    for (int r = 1; r < s; ++r) {
        x = modmul(x, x, n);
        if (x == n - 1u) return true;
        if (x == 1u)     return false;
    }

    return false;
}

bool miller_rabin(uint64_t n) noexcept {
    if (n < 2u) return false;
    if (n == 2u || n == 3u) return true;
    if ((n & 1u) == 0u) return false;

    uint64_t d = n - 1u;
    int s = 0;
    while ((d & 1u) == 0u) { 
        d >>= 1u;
        ++s; 
    }

    static constexpr std::array<uint64_t, 12> kproof{
        2u, 3u, 5u, 7u, 11u, 13u, 17u, 19u, 23u, 29u, 31u, 37u
    };

    for (const uint64_t a : kproof) {
        if (a >= n) continue;
        if (!mr_proof_ok(n, a, d, s)) return false;
    }
    return true;
}

static bool ss_proof_ok(uint64_t n, uint64_t a) noexcept {
    if (gcd(a, n) > 1u) return false;

    const uint64_t lhs = modpow(a, (n - 1u) / 2u, n);

    const int jac = jacobi_symbol(a, n);

    if (jac == 0) return false;

    const uint64_t rhs = (jac == -1) ? n - 1u : 1u;

    return lhs == rhs;
}

bool solovay_strassen(uint64_t n, int k) noexcept {
    if (n < 2u) return false;
    if (n == 2u || n == 3u) return true;
    if ((n & 1u) == 0u) return false; 

    std::mt19937_64 rng{ std::random_device{}() };
    std::uniform_int_distribution<uint64_t> dist{ 2u, n - 2u };

    for (int i = 0; i < k; ++i) {
        const uint64_t x = dist(rng);
        if (!ss_proof_ok(n, x)) return false;
    }
    return true;
}


bool is_prime(uint64_t n) noexcept {
    return miller_rabin(n);
}