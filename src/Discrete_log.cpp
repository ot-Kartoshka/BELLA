#include "../include/Discrete_log.h"
#include "../include/Number_utils.h"
#include "../include/Primality.h"
#include "../include/Pollard_rho.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <optional>
#include <unordered_map>
#include <vector>


uint64_t modinv( uint64_t a, uint64_t m ) noexcept {

    __int128 r0 = static_cast<__int128>(m), r1 = static_cast<__int128>(a % m);
    __int128 s0 = 0, s1 = 1;

    while (r1 != 0) {

        __int128 q = r0 / r1;
        __int128 r2 = r0 - q * r1, s2 = s0 - q * s1;
        r0 = r1; r1 = r2;
        s0 = s1; s1 = s2;

    }

    if (s0 < 0) s0 += static_cast<__int128>(m);

    return static_cast<uint64_t>(s0);
}


using Factors = std::vector<std::pair<uint64_t, int>>;

static void collect_factors(uint64_t n, Factors& out) noexcept {

    if (n <= 1u) return;

    if (miller_rabin(n)) {

        for (auto& [p, e] : out) { if (p == n) { ++e; return; } }
        out.emplace_back(n, 1);
        return;
    }

    const auto d = pollard_rho(n);

    if (!d.has_value()) { out.emplace_back(n, 1); return; }

    collect_factors(*d, out);
    collect_factors(n / *d, out);

}

static Factors factor_order(uint64_t n) noexcept {

    Factors result;

    for (uint64_t d = 2u; d < 1000000u && d * d <= n; ++d) {

        if (n % d == 0u) {

            int cnt = 0;

            while (n % d == 0u) { n /= d; ++cnt; }

            result.emplace_back(d, cnt);
        }
    }

    if (n > 1u) collect_factors(n, result);

    std::ranges::sort(result, {}, &std::pair<uint64_t, int>::first);

    return result;
}


static uint64_t CTL( const std::vector<uint64_t>& r, const std::vector<uint64_t>& m) noexcept {

    __uint128_t x = r[0], M = m[0];

    for (std::size_t i = 1u; i < r.size(); ++i) {

        __uint128_t mi = m[i];
        __uint128_t diff = (static_cast<__uint128_t>(r[i]) + mi - x % mi) % mi;
        __uint128_t Minv = modinv(static_cast<uint64_t>(M % mi), static_cast<uint64_t>(mi));
        x += M * (diff * Minv % mi);
        M *= mi;
    }

    return static_cast<uint64_t>(x);
}

struct BsgsTable {

    std::unordered_map<uint64_t, uint64_t> baby{};
    uint64_t m = 0u;
    uint64_t gamma_neg_m = 0u;

    BsgsTable() = default;

    BsgsTable(uint64_t gamma, uint64_t p, uint64_t order) {

        m = static_cast<uint64_t>(std::ceil(std::sqrt(static_cast<double>(order)))) + 1u;
        baby.reserve(m + 4u);
        uint64_t cur = 1u;

        for (uint64_t j = 0u; j < m; ++j) {

            baby.try_emplace(cur, j);
            cur = modmul(cur, gamma, p);
        }

        gamma_neg_m = modpow(modinv(gamma, p), m, p);

    }

    std::optional<uint64_t> lookup(uint64_t target, uint64_t p, uint64_t order) const noexcept {

        if (target == 1u) return 0u;

        uint64_t g = target;

        for (uint64_t i = 0u; i <= m; ++i) {

            if (auto it = baby.find(g); it != baby.end()) {

                uint64_t x = i * m + it->second;

                if (x < order) return x;

            }

            g = modmul(g, gamma_neg_m, p);

        }

        return std::nullopt;
    }
};



std::expected<uint64_t, Error> brute_force_dlp( uint64_t p, uint64_t alpha, uint64_t beta) noexcept {

    if (p < 3u || alpha == 0u || alpha >= p || beta == 0u || beta >= p)
        return std::unexpected(Error::InvalidInput);

    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    const auto limit = std::chrono::seconds{ 300 };

    uint64_t cur = 1u;

    for (uint64_t x = 0u; x < p - 1u; ++x) {

        if (cur == beta) return x;
        cur = modmul(cur, alpha, p);

        if ((x & 0xF'FFFFu) == 0u && x > 0u) {

            if (std::chrono::duration_cast<std::chrono::seconds>( Clock::now() - start) >= limit )

                return std::unexpected(Error::DiscreteLogNotFound);
        }
    }

    return std::unexpected(Error::DiscreteLogNotFound);
}



std::expected<uint64_t, Error> sph( uint64_t p, uint64_t alpha, uint64_t beta) noexcept {

    if (p < 3u || alpha == 0u || alpha >= p || beta == 0u || beta >= p)
        return std::unexpected(Error::InvalidInput);


    if (beta == 1u) return 0u; 
    if (beta == alpha) return 1u;  

    const uint64_t n = p - 1u; 
    const auto factors = factor_order(n);

    std::vector<uint64_t> remainders, moduli;

    for (auto [pi, li] : factors) {

        uint64_t q = 1u;
        for (int k = 0; k < li; ++k) q *= pi;

        const uint64_t gamma = modpow(alpha, n / pi, p);

        const BsgsTable table(gamma, p, pi);

        uint64_t alpha_neg_pk = modinv(alpha, p);


        uint64_t beta_cur = beta;
        uint64_t x_acc = 0u;
        uint64_t pk = 1u; 

        for (int k = 0; k < li; ++k) {

            const uint64_t pik1 = static_cast<uint64_t>(static_cast<__uint128_t>(pi) * pk);
            const uint64_t h = modpow(beta_cur, n / pik1, p);


            const auto dk_opt = table.lookup(h, p, pi);
            if (!dk_opt) return std::unexpected(Error::DiscreteLogNotFound);
            const uint64_t dk = *dk_opt;

            x_acc += dk * pk;

            if (dk > 0u)
                beta_cur = modmul(beta_cur, modpow(alpha_neg_pk, dk, p), p);

            alpha_neg_pk = modpow(alpha_neg_pk, pi, p);
            pk *= pi;
        }

        remainders.push_back(x_acc % q);
        moduli.push_back(q);
    }

    if (remainders.empty()) return std::unexpected(Error::DiscreteLogNotFound);

    const uint64_t x = CTL(remainders, moduli);

    if (modpow(alpha, x, p) != beta) return std::unexpected(Error::DiscreteLogNotFound);

    return x;
}