#include "../include/Pollard_rho.h"
#include "../include/Number_utils.h"


static constexpr uint64_t f_iter(uint64_t x, uint64_t c, uint64_t n) noexcept {
    return (modmul(x, x, n) + c) % n;
}

std::expected<uint64_t, Error>
pollard_rho_once(uint64_t n, uint64_t x0, uint64_t c) noexcept {
    if (n < 4u) {
        return std::unexpected(Error::InvalidInput);
    }
    if (c == 0u || c == n - 2u) {
        return std::unexpected(Error::FactorNotFound);
    }

    uint64_t x = x0 % n;
    uint64_t y = x0 % n;
    uint64_t d = 1u;

    do {
        x = f_iter(x, c, n);
        y = f_iter(f_iter(y, c, n), c, n);

        d = gcd(abs_diff(x, y), n);

        if (x == y) {
            return std::unexpected(Error::FactorNotFound);
        }

    } while (d == 1u);

    if (d == n) {
        return std::unexpected(Error::TrivialFactor);
    }

    return d;
}


std::expected<uint64_t, Error>
pollard_rho(uint64_t n, uint32_t max_attempts) noexcept {
    if (n < 4u) {
        return std::unexpected(Error::InvalidInput);
    }

    for (uint32_t attempt = 0u; attempt < max_attempts; ++attempt) {
        const uint64_t c = static_cast<uint64_t>(attempt + 1u);

        if (c == 0u || c == n - 2u) continue;

        const uint64_t x0 = 2u;

        auto result = pollard_rho_once(n, x0, c);

        if (result.has_value()) return result;

    }

    return std::unexpected(Error::FactorNotFound);
}