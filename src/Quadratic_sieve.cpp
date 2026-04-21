#include "../include/Quadratic_sieve.h"
#include "../include/Number_utils.h"
#include <algorithm>
#include <cmath>
#include <vector>


static void compute_params(uint64_t n, uint32_t& out_B, uint32_t& out_M) noexcept {
    const double ln_n = std::log(static_cast<double>(n));
    const double ln_ln_n = std::log(ln_n > 1.0 ? ln_n : 2.0);
    const double L = std::sqrt(ln_n * ln_ln_n); 

    const double B_d = std::exp(0.5 * L); 
    const double M_d = std::exp(L);  

    out_B = static_cast<uint32_t>(std::clamp(B_d, 50.0, 50000.0));
    out_M = static_cast<uint32_t>(std::clamp(M_d, 200.0, 500000.0));
}

static std::vector<uint32_t> sieve_primes_up_to(uint32_t B) {
    std::vector<bool> is_prime(B + 1u, true);
    is_prime[0] = is_prime[1] = false;
    for (uint32_t i = 2u; (uint64_t)i * i <= B; ++i) {
        if (is_prime[i]) {
            for (uint32_t j = i * i; j <= B; j += i) {
                is_prime[j] = false;
            }
        }
    }
    std::vector<uint32_t> primes;
    for (uint32_t i = 2u; i <= B; ++i) {
        if (is_prime[i]) primes.push_back(i);
    }
    return primes;
}

static int legendre(uint64_t n, uint32_t p) noexcept {
    if (p == 2u) {
        const uint64_t r = n % 8u;
        return (r == 1u || r == 7u) ? 1 : (r == 0u || r == 4u) ? 0 : -1;
    }
    const uint64_t a = n % static_cast<uint64_t>(p);
    if (a == 0u) return 0;
    const uint64_t e = modpow(a, (static_cast<uint64_t>(p) - 1u) / 2u,
        static_cast<uint64_t>(p));
    return (e == 1u) ? 1 : -1;
}


static std::vector<int> gf2_find_dependency(
    std::vector<std::vector<uint8_t>>& mat, int rows, int cols) {
    const int aug = cols + rows;
    std::vector<std::vector<uint8_t>> A( rows, std::vector<uint8_t>(aug, 0u));
    for (int i = 0; i < rows; ++i) {
        for (int j = 0; j < cols; ++j) {
            A[i][j] = mat[i][j];
        }
        A[i][cols + i] = 1u;
    }
    std::vector<std::vector<int>> history(rows);
    for (int i = 0; i < rows; ++i) {
        history[i] = { i };
    }

    int pivot = 0;
    for (int col = 0; col < cols && pivot < rows; ++col) {
        int found = -1;
        for (int r = pivot; r < rows; ++r) {
            if (A[r][col]) { 
                found = r; 
                break; 
            }
        }
        if (found < 0) continue;

        std::swap(A[found], A[pivot]);
        std::swap(history[found], history[pivot]);

        for (int r = 0; r < rows; ++r) {
            if (r == pivot || !A[r][col]) continue;
            for (int c = 0; c < aug; ++c) {
                A[r][c] ^= A[pivot][c];
            }
            for (int idx : history[pivot]) {
                history[r].push_back(idx);
            }
        }
        ++pivot;
    }

    for (int r = 0; r < rows; ++r) {
        bool zero = true;
        for (int c = 0; c < cols; ++c) {
            if (A[r][c]) { 
                zero = false; 
                break;
            }
        }
        if (zero && !history[r].empty())
            return history[r];
    }
    return {};
}


std::expected<uint64_t, Error> quadratic_sieve(uint64_t n) noexcept {
    if (n < 4u) {
        return std::unexpected(Error::TrivialFactor);
    }

    { 
        const uint64_t sq = isqrt_u64(n); 
        if (sq * sq == n) return sq; 
    }

    const uint64_t floor_sqrt_n = isqrt_u64(n);

    uint32_t B, M;
    compute_params(n, B, M);

    const auto candidates = sieve_primes_up_to(B);
    std::vector<uint32_t> primes_fb; 
    primes_fb.reserve(candidates.size());
    for (uint32_t p : candidates) {
        if (legendre(n % p ? n % p : p, p) == 1) {
            primes_fb.push_back(p);
        }
    }

    const int fb_size = 1 + static_cast<int>(primes_fb.size()); 
    if (fb_size < 6) return std::unexpected(Error::FactorNotFound);

    const int need = fb_size + 20;

    struct SmoothEntry {
        uint64_t a;               
        std::vector<int> alpha;     
        std::vector<uint8_t> alpha_mod2;   
    };

    std::vector<SmoothEntry> smooth;
    smooth.reserve(need + 4);

    for (int64_t x = -static_cast<int64_t>(M); x <= static_cast<int64_t>(M) && static_cast<int>(smooth.size()) < need; ++x) {
        const int64_t a_signed = static_cast<int64_t>(floor_sqrt_n) + x;
        if (a_signed <= 0) continue;
        const uint64_t a = static_cast<uint64_t>(a_signed);

        const __uint128_t a2 = (__uint128_t)a * a;
        const __uint128_t N = (__uint128_t)n;

        const bool q_negative = (a2 < N);
        const __uint128_t q_abs = q_negative ? (N - a2) : (a2 - N);

        if (q_abs == 0u) continue;  
        if (q_abs >> 63u) continue;   

        std::vector<int> alpha(fb_size, 0);
        alpha[0] = q_negative ? 1 : 0;

        uint64_t rem = static_cast<uint64_t>(q_abs);
        for (int i = 0; i < static_cast<int>(primes_fb.size()) && rem > 1u; ++i) {
            while (rem % primes_fb[i] == 0u) {
                rem /= primes_fb[i];
                ++alpha[1 + i];   
            }
        }
        if (rem != 1u) continue;   

        SmoothEntry e;
        e.a = a;
        e.alpha = alpha;
        e.alpha_mod2.resize(fb_size);
        for (int i = 0; i < fb_size; ++i) {
            e.alpha_mod2[i] = static_cast<uint8_t>(alpha[i] & 1);
        }
        smooth.push_back(std::move(e));
    }

    if (static_cast<int>(smooth.size()) < fb_size + 2) {
        return std::unexpected(Error::FactorNotFound);
    }

    const int R = static_cast<int>(smooth.size());
    std::vector<std::vector<uint8_t>> mat(R, std::vector<uint8_t>(fb_size));
    for (int i = 0; i < R; ++i) {
        mat[i] = smooth[i].alpha_mod2;
    }

    for (int attempt = 0; attempt < 8; ++attempt) {
        for (int i = 0; i < R; ++i) {
            mat[i] = smooth[i].alpha_mod2;
        }
        if (attempt > 0) {
            for (int i = 0; i < R; i += attempt + 1) {
                if (i + 1 < R) std::swap(mat[i], mat[i + 1]);
            }
        }

        const auto subset = gf2_find_dependency(mat, R, fb_size);
        if (subset.empty()) continue;

        __uint128_t x_val = 1u;
        std::vector<int> total_alpha(fb_size, 0);
        for (int idx : subset) {
            x_val = (x_val * (__uint128_t)smooth[idx].a) % (__uint128_t)n;
            for (int c = 0; c < fb_size; ++c) {
                total_alpha[c] += smooth[idx].alpha[c];
            }
        }

        __uint128_t y_val = 1u;
        for (int j = 1; j < fb_size; ++j) {
            if (total_alpha[j] == 0) continue;
            const uint64_t half = static_cast<uint64_t>(total_alpha[j] / 2);
            y_val = (y_val * (__uint128_t)modpow( static_cast<uint64_t>(primes_fb[j - 1]), half, n)) % (__uint128_t)n;
        }

        if ((total_alpha[0] / 2) % 2 == 1) {
            y_val = (__uint128_t)n - y_val % (__uint128_t)n;
        }

        const uint64_t xv = static_cast<uint64_t>(x_val % n);
        const uint64_t yv = static_cast<uint64_t>(y_val % n);

        if (xv == yv || xv == n - yv) continue;

        const uint64_t diff = xv >= yv ? xv - yv : yv - xv;
        const uint64_t sum = static_cast<uint64_t>(((__uint128_t)xv + yv) % n);
        for (uint64_t cand : {gcd(diff, n), gcd(sum, n)}) {
            if (cand > 1u && cand < n) return cand;
        }
    }
    return std::unexpected(Error::FactorNotFound);
}