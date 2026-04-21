#include "../include/Brillhart_morrison.h"
#include "../include/Number_utils.h"
#include <algorithm>
#include <cmath>
#include <unordered_map>
#include <vector>
#include <span>


static std::vector<uint64_t> sieve_primes(uint64_t bound) {
    if (bound < 2u) return {};

    std::vector<bool> is_p(static_cast<size_t>(bound + 1u), true);
    is_p[0] = is_p[1] = false;

    for (uint64_t i = 2u; i * i <= bound; ++i) {
        if (is_p[static_cast<size_t>(i)]) {
            for (uint64_t j = i * i; j <= bound; j += i) {
                is_p[static_cast<size_t>(j)] = false;
            }
        }
    }

    std::vector<uint64_t> primes;

    for (uint64_t i = 2u; i <= bound; ++i) {
        if (is_p[static_cast<size_t>(i)]) {
            primes.push_back(i);
        }
    }
    return primes;
}


static int legendre(uint64_t a, uint64_t p) noexcept {
    a %= p;
    if (a == 0u) return 0;

    const uint64_t r = modpow(a, (p - 1u) / 2u, p);

    if (r == 1u) return  1;
    if (r == p - 1u) return -1;

    return 0; 
}


static uint64_t factor_base_bound(uint64_t n) noexcept {
    const double ln_n = std::log(static_cast<double>(n));
    const double ln_ln_n = std::log(ln_n > 1.0 ? ln_n : 1.0);
    const double exponent = std::sqrt(ln_n * ln_ln_n) / std::sqrt(2.0);
    const double bound_d = std::exp(exponent);
    return static_cast<uint64_t>(std::max(bound_d, 100.0));
}


std::vector<uint64_t> build_factor_base(uint64_t n) {
    const uint64_t bound = factor_base_bound(n);
    const auto candidates = sieve_primes(bound);

    std::vector<uint64_t> fb;
    fb.reserve(candidates.size() / 2u + 1u);

    for (const uint64_t p : candidates) {
        if (legendre(n % p, p) == 1) fb.push_back(p);
    }
    return fb;
}


static bool try_factor( uint64_t v, std::span<const uint64_t> fb_primes, int sign_bit, std::vector<int>& exps) noexcept {
    const size_t fb_sz = fb_primes.size();
    exps.assign(1u + fb_sz, 0);
    exps[0] = sign_bit;

    for (size_t j = 0u; j < fb_sz; ++j) {
        const uint64_t p = fb_primes[j];

        while (v % p == 0u) { 
            ++exps[j + 1u]; 
            v /= p; 
        }
        if (v == 1u) return true;
    }
    return v == 1u;
}


static std::vector<std::vector<uint8_t>> gauss_gf2( const std::vector<std::vector<uint8_t>>& M,  int num_rows, int num_cols) {
    const int aug_cols = num_cols + num_rows;

    std::vector<std::vector<uint8_t>> aug( static_cast<size_t>(num_rows), std::vector<uint8_t>(static_cast<size_t>(aug_cols), 0u));

    for (int i = 0; i < num_rows; ++i) {
        for (int j = 0; j < num_cols; ++j) {
            aug[static_cast<size_t>(i)][static_cast<size_t>(j)] = M[static_cast<size_t>(i)][static_cast<size_t>(j)];
        }

        aug[static_cast<size_t>(i)][static_cast<size_t>(num_cols + i)] = 1u;
    }

    int pivot_row = 0;
    for (int col = 0; col < num_cols && pivot_row < num_rows; ++col) {
        int p = -1;

        for (int r = pivot_row; r < num_rows; ++r) {
            if (aug[static_cast<size_t>(r)][static_cast<size_t>(col)] == 1u) {
                p = r; 
                break;
            }
        }
        if (p == -1) continue; 

        if (p != pivot_row) {
            std::swap(aug[static_cast<size_t>(pivot_row)], aug[static_cast<size_t>(p)]);
        }

        for (int r = 0; r < num_rows; ++r) {
            if (r == pivot_row) continue;
            if (aug[static_cast<size_t>(r)][static_cast<size_t>(col)] == 1u) {
                for (int c = 0; c < aug_cols; ++c) {
                    aug[static_cast<size_t>(r)][static_cast<size_t>(c)] ^= aug[static_cast<size_t>(pivot_row)][static_cast<size_t>(c)];
                }
            }
        }
        ++pivot_row;
    }

    std::vector<std::vector<uint8_t>> solutions;

    for (int r = 0; r < num_rows; ++r) {
        bool is_zero_left = true;
        for (int j = 0; j < num_cols; ++j) {
            if (aug[static_cast<size_t>(r)][static_cast<size_t>(j)] != 0u) {
                is_zero_left = false; 
                break;
            }
        }
        if (!is_zero_left) continue;

        std::vector<uint8_t> sol(static_cast<size_t>(num_rows));
        for (int i = 0; i < num_rows; ++i) {
            sol[static_cast<size_t>(i)] = aug[static_cast<size_t>(r)][static_cast<size_t>(num_cols + i)];
        }

        bool all_zero = true;
        for (uint8_t v : sol) {
            if (v) { 
                all_zero = false; 
                break; 
            }
        }
        if (!all_zero) {
            solutions.push_back(std::move(sol));
        }
    }
    return solutions;
}

static uint64_t try_solution( const std::vector<SmoothRelation>& relations, const std::vector<uint8_t>& sol, uint64_t n, std::span<const uint64_t> fb_primes) noexcept {
    const size_t m = relations.size();
    const size_t fb_sz = fb_primes.size();
    uint64_t X = 1u;

    for (size_t i = 0u; i < m; ++i) {
        if (sol[i] == 0u) continue;
        X = modmul(X, relations[i].b_i, n);
    }

    std::vector<int> gamma(1u + fb_sz, 0);
    for (size_t i = 0u; i < m; ++i) {
        if (sol[i] == 0u) continue;
        for (size_t j = 0u; j < 1u + fb_sz; ++j) {
            gamma[j] += relations[i].exps[j];
        }
    }

    for (int g : gamma) {
        if (g % 2 != 0) return 0u;
    }

    uint64_t Y = 1u;
    for (size_t j = 0u; j < fb_sz; ++j) {
        const uint64_t exp_half = static_cast<uint64_t>(gamma[j + 1u] / 2);
        if (exp_half == 0u) continue;
        Y = modmul(Y, modpow(fb_primes[j], exp_half, n), n);
    }

    if ((gamma[0] / 2) % 2 == 1) {
        Y = n - Y;
    }

    if (X == Y || X == n - Y || X == 0u || Y == 0u) {
        return 0u;
    }

    const uint64_t sum_mod = (X + Y >= n) ? (X + Y - n) : (X + Y);
    const uint64_t d1 = gcd(sum_mod, n);

    if (d1 > 1u && d1 < n) return d1;

    const uint64_t diff_mod = abs_diff(X, Y);
    const uint64_t d2 = gcd(diff_mod, n);

    if (d2 > 1u && d2 < n) return d2;

    return 0u;
}

std::expected<uint64_t, Error> brillhart_morrison(uint64_t n, uint32_t max_steps) {

    if (n < 4u) {
        return std::unexpected(Error::InvalidInput);
    }

    {
        const uint64_t sq = isqrt_u64(n);
        if (sq * sq == n) return sq;
    }

    const std::vector<uint64_t> fb = build_factor_base(n);
    if (fb.empty()) {
        return std::unexpected(Error::FactorNotFound);
    }

    const int fb_sz = static_cast<int>(fb.size());
    const int num_cols = fb_sz + 1;
    const int need_rel = fb_sz + 2;
    const uint64_t a0 = isqrt_u64(n); 

    const auto run_batch = [&](uint64_t& u, uint64_t& v, uint64_t& b_prev2, uint64_t& b_prev1, uint64_t& b_curr, uint32_t steps_budget) noexcept -> uint64_t {
            std::vector<SmoothRelation> relations;
            relations.reserve(static_cast<size_t>(need_rel) + 4u);
            std::vector<std::vector<uint8_t>> gf2_matrix;
            gf2_matrix.reserve(static_cast<size_t>(need_rel) + 4u);

            std::unordered_map < std::vector<uint8_t>, int, decltype([](const std::vector<uint8_t>& key) {
                size_t h = 0u;
                for (uint8_t b : key) {
                    h = h * 131u + b;
                }

                return h;
                }) > seen_vectors;
            seen_vectors.reserve(static_cast<size_t>(need_rel) * 2u);

            for (uint32_t step = 0u; step < steps_budget; ++step) {
                const uint64_t v_next = (n - u * u) / v;

                if (v_next == 0u) break;

                const int sign_bit = (step % 2u == 0u) ? 1 : 0;

                std::vector<int> exps;
                if (try_factor(v_next, fb, sign_bit, exps)) {

                    std::vector<uint8_t> gf2_row(static_cast<size_t>(num_cols));

                    for (int j = 0; j < num_cols; ++j) {
                        gf2_row[static_cast<size_t>(j)] = static_cast<uint8_t>(exps[static_cast<size_t>(j)] % 2);
                    }

                    bool all_zero = true;

                    for (uint8_t bit : gf2_row) {
                        if (bit) { 
                            all_zero = false; 
                            break; 
                        }
                    }
                    if (all_zero) {
                        SmoothRelation rel{ b_curr, v_next, exps, static_cast<int>(step) };
                        relations.push_back(rel);
                        gf2_matrix.push_back(gf2_row);
                        const int idx = static_cast<int>(relations.size()) - 1;
                        std::vector<uint8_t> sol(static_cast<size_t>(idx + 1), 0u);
                        sol[static_cast<size_t>(idx)] = 1u;
                        uint64_t d = try_solution(relations, sol, n, fb);
                        if (d) return d;
                    }

                    else if (auto it = seen_vectors.find(gf2_row); it != seen_vectors.end()) {
                        const int dup_idx = it->second;
                        SmoothRelation rel{ b_curr, v_next, exps, static_cast<int>(step) };
                        const int new_idx = static_cast<int>(relations.size());
                        relations.push_back(rel);
                        gf2_matrix.push_back(gf2_row);
                        std::vector<uint8_t> sol(static_cast<size_t>(new_idx + 1), 0u);
                        sol[static_cast<size_t>(dup_idx)] = 1u;
                        sol[static_cast<size_t>(new_idx)] = 1u;
                        uint64_t d = try_solution(relations, sol, n, fb);
                        if (d) return d;

                    }
                    else {
                        seen_vectors.emplace(gf2_row, static_cast<int>(relations.size()));
                        SmoothRelation rel{ b_curr, v_next, exps, static_cast<int>(step) };
                        relations.push_back(rel);
                        gf2_matrix.push_back(gf2_row);
                    }

                    if (static_cast<int>(relations.size()) >= need_rel) {
                        const int num_r = static_cast<int>(relations.size());
                        auto solutions = gauss_gf2(gf2_matrix, num_r, num_cols);
                        for (const auto& sol : solutions) {
                            uint64_t d = try_solution(relations, sol, n, fb);
                            if (d) return d;
                        }
                        return 0u;
                    }
                }

                const uint64_t a_next = (a0 + u) / v_next;

                const uint64_t u_next = a_next * v_next - u;

                const uint64_t b_next = (modmul(a_next % n, b_curr, n) + b_prev1) % n;

                v = v_next;
                u = u_next;
                b_prev2 = b_prev1; 
                b_prev1 = b_curr;  
                b_curr = b_next;  
            }
            return 0u;
        };

    uint64_t u = a0, v = 1u;
    uint64_t b_prev2 = 0u, b_prev1 = 1u, b_curr = a0;
    uint32_t steps_used = 0u;

    const uint32_t batch_steps = static_cast<uint32_t>(need_rel) * 20u + 1000u;

    while (steps_used < max_steps) {
        const uint32_t budget = std::min(batch_steps, max_steps - steps_used);
        uint64_t d = run_batch(u, v, b_prev2, b_prev1, b_curr, budget);
        if (d) return d;
        steps_used += budget;
    }

    return std::unexpected(Error::FactorNotFound);
}