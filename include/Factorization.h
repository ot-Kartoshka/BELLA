#pragma once
#include <cstdint>
#include <expected>
#include <string_view>
#include <vector>
#include "Errors.h"


struct FactorizationConfig {
    enum class Primality : uint8_t { MillerRabin, SolovayStrassen };
    enum class TrialDiv : uint8_t { Small, Pascal };
    enum class LargeAlgo : uint8_t { BrillhartMorrison, Pomeranz };

    Primality  primality = Primality::MillerRabin;
    TrialDiv   trial_div = TrialDiv::Small;
    LargeAlgo  large_algo = LargeAlgo::BrillhartMorrison;
};

struct FactorEntry {
    uint64_t prime = 0u;
    uint32_t exponent = 0u;
};

using FactorList = std::vector<FactorEntry>;

enum class AlgoTag : uint8_t {
    PrimalityCheck,
    TrialDivision,
    PollardRho,
    BrillhartMorrison,
    Pomeranz,
};

std::string_view algo_name(AlgoTag tag, const FactorizationConfig& cfg = {}) noexcept;

std::expected<FactorList, Error> canonicalize(uint64_t n, const FactorizationConfig& cfg = {}) noexcept;

std::string factors_to_string(const FactorList& fl);

bool verify_factorization(const FactorList& fl, uint64_t n) noexcept;