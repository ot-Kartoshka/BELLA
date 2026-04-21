#include "../include/Factorization.h"
#include "../include/Primality.h"
#include "../include/Trial_division.h"
#include "../include/Pollard_rho.h"
#include "../include/Brillhart_morrison.h"
#include "../include/Quadratic_sieve.h"
#include <print>
#include <algorithm>
#include <chrono>
#include <string>


static FactorizationConfig g_cfg;

using Clock = std::chrono::steady_clock;
using TimePoint = Clock::time_point;


static std::size_t utf8_width(const std::string& s) noexcept {
    std::size_t n = 0u;
    for (unsigned char c : s) {
        if ((c & 0xC0u) != 0x80u) ++n;
    }
    return n;
}

static std::string make_bullets(std::size_t n) {
    std::string r; r.reserve(4u * n);
    for (std::size_t i = 0u; i < n; ++i) { 
        if (i) r += ' ';
        r += "•";
    }
    return r;
}

static std::string make_border(std::size_t W) {
    return make_bullets((W + 1u) / 2u);
}

static std::string str_center(const std::string& s, std::size_t w) {
    const std::size_t v = utf8_width(s);
    if (v >= w) return s;
    const std::size_t pad = w - v;
    return std::string(pad / 2u, ' ') + s + std::string(pad - pad / 2u, ' ');
}


static std::pair<std::string, std::size_t> make_section_title(
    const std::string& title, std::size_t min_w = 0u) {
    const std::size_t tv = utf8_width(title);
    const std::size_t min_bullets = 3u;
    const std::size_t L = std::max(min_bullets, min_w > tv ? (min_w - tv + 4u) / 4u : min_bullets);
    std::size_t W = 4u * L + tv;
    const std::string extra = (W % 2u == 0u) ? " " : "";
    if (W % 2u == 0u) ++W;
    return { make_bullets(L) + ' ' + extra + title + ' ' + make_bullets(L), W };
}


static double elapsed_ms(TimePoint start) noexcept {
    return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

static void log_found_factor(uint64_t factor, AlgoTag algo, TimePoint start) noexcept {
    std::println("[{:>7.3f} ms]  {:>12}   {}", elapsed_ms(start), factor, algo_name(algo, g_cfg));
}

static void add_factor(FactorList& fl, uint64_t prime) noexcept {
    for (auto& e : fl) {
        if (e.prime == prime) { 
            ++e.exponent; 
            return; }
    }
    fl.push_back(FactorEntry{ prime, 1u });
}

static bool is_prime_cfg(uint64_t n) noexcept {
    using P = FactorizationConfig::Primality;
    return (g_cfg.primality == P::SolovayStrassen) ? solovay_strassen(n, 20) : miller_rabin(n);
}


static bool step3a(uint64_t n, FactorList& fl, TimePoint start) noexcept;
static bool step3b(uint64_t n, FactorList& fl, TimePoint start) noexcept;
static bool step3c(uint64_t n, FactorList& fl, TimePoint start) noexcept;
static bool step3d(uint64_t n, FactorList& fl, TimePoint start) noexcept;
static bool step3e(uint64_t n, FactorList& fl, TimePoint start) noexcept;

static bool step3a(uint64_t n, FactorList& fl, TimePoint start) noexcept {
    if (n <= 1u) return true;
    if (is_prime_cfg(n)) {
        log_found_factor(n, AlgoTag::PrimalityCheck, start);
        add_factor(fl, n);
        return true;
    }
    return step3b(n, fl, start);
}

static bool step3b(uint64_t n, FactorList& fl, TimePoint start) noexcept {
    using T = FactorizationConfig::TrialDiv;
    while (true) {
        auto res = (g_cfg.trial_div == T::Pascal) ? trial_division_pascal(n) : trial_division(n);
        if (!res.has_value()) break;

        const uint64_t a = *res;
        log_found_factor(a, AlgoTag::TrialDivision, start);
        add_factor(fl, a);
        n /= a;
        if (n <= 1u) return true;
        if (is_prime_cfg(n)) {
            log_found_factor(n, AlgoTag::PrimalityCheck, start);
            add_factor(fl, n);
            return true;
        }
    }
    return step3c(n, fl, start);
}

static bool step3c(uint64_t n, FactorList& fl, TimePoint start) noexcept {
    auto res = pollard_rho(n);
    if (!res.has_value()) return step3e(n, fl, start);

    const uint64_t a = *res;
    log_found_factor(a, AlgoTag::PollardRho, start);
    add_factor(fl, a);
    return step3d(n / a, fl, start);
}

static bool step3d(uint64_t n, FactorList& fl, TimePoint start) noexcept {
    if (n <= 1u) return true;
    if (is_prime_cfg(n)) {
        log_found_factor(n, AlgoTag::PrimalityCheck, start);
        add_factor(fl, n);
        return true;
    }
    return step3e(n, fl, start);
}

static bool step3e(uint64_t n, FactorList& fl, TimePoint start) noexcept {
    using L = FactorizationConfig::LargeAlgo;

    std::expected<uint64_t, Error> res;
    AlgoTag tag;

    if (g_cfg.large_algo == L::Pomeranz) {
        res = quadratic_sieve(n); tag = AlgoTag::Pomeranz;
        if (!res.has_value()) { res = brillhart_morrison(n); tag = AlgoTag::BrillhartMorrison; }
    }
    else {
        res = brillhart_morrison(n); tag = AlgoTag::BrillhartMorrison;
        if (!res.has_value()) { res = quadratic_sieve(n); tag = AlgoTag::Pomeranz; }
    }

    if (!res.has_value()) {
        std::println("[{:>7.3f} ms]  Не вдалося знайти дільник", elapsed_ms(start));
        return false;
    }

    const uint64_t a = *res;
    log_found_factor(a, tag, start);
    add_factor(fl, a);
    return step3d(n / a, fl, start);
}

std::string_view algo_name(AlgoTag tag, const FactorizationConfig& cfg) noexcept {
    switch (tag) {
    case AlgoTag::PrimalityCheck:
        return (cfg.primality == FactorizationConfig::Primality::SolovayStrassen) ? "Перевірка простоти (SS)" : "Перевірка простоти (MR)";
    case AlgoTag::TrialDivision:
        return (cfg.trial_div == FactorizationConfig::TrialDiv::Pascal) ? "Пробні ділення (Паскаль)" : "Пробні ділення (прості 47)";
    case AlgoTag::PollardRho: return "ρ-метод Полларда";
    case AlgoTag::BrillhartMorrison: return "Брілхарт–Морісон (CFRAC)";
    case AlgoTag::Pomeranz: return "Метод Померанця (QS)";
    default: return "Невідомо";
    }
}

std::expected<FactorList, Error> canonicalize(uint64_t n, const FactorizationConfig& cfg) noexcept {
    if (n <= 1u) return std::unexpected(Error::InvalidInput);
    g_cfg = cfg;

    const TimePoint start = Clock::now();

    const std::size_t min_w = std::max(std::size_t{ 52u }, utf8_width(std::to_string(n)) + 10u);
    auto [title_line, title_w] = make_section_title("Алгоритм факторизації", min_w);
    std::println("{}", title_line);
    std::println("{}", str_center(std::to_string(n), title_w));
    std::println("[{:>7.3f} ms]  СТАРТ", 0.0);

    FactorList fl;
    const bool ok = step3a(n, fl, start);

    std::println("[{:>7.3f} ms]  {}", elapsed_ms(start), ok ? "ФІНІШ" : "ФІНІШ (неповний розклад)");
    std::println("{}", make_border(title_w));

    if (!ok && fl.empty()) return std::unexpected(Error::FactorNotFound);

    std::ranges::sort(fl, {}, &FactorEntry::prime);
    return fl;
}

std::string factors_to_string(const FactorList& fl) {
    if (fl.empty()) return "(порожньо)";
    std::string result;
    bool first = true;
    for (const auto& e : fl) {
        if (!first) result += " * ";
        first = false;
        result += std::to_string(e.prime);
        if (e.exponent > 1u) { 
            result += '^'; 
            result += std::to_string(e.exponent); 
        }
    }
    return result;
}

bool verify_factorization(const FactorList& fl, uint64_t n) noexcept {
    __uint128_t product = 1u;
    for (const auto& e : fl) {
        for (uint32_t k = 0u; k < e.exponent; ++k) {
            product *= static_cast<__uint128_t>(e.prime);
            if (product > static_cast<__uint128_t>(n)) return false;
        }
    }
    return product == static_cast<__uint128_t>(n);
}