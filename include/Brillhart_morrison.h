#pragma once
#include <cstdint>
#include <expected>
#include <vector>
#include "Errors.h"


std::expected<uint64_t, Error> brillhart_morrison(uint64_t n, uint32_t max_steps = 500000u);

struct SmoothRelation {
    uint64_t b_i;
    uint64_t v_next;
    std::vector<int> exps;
    int step_index;
};

std::vector<uint64_t> build_factor_base(uint64_t n);