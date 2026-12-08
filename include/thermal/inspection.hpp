#pragma once
#include "thermal/mesh.hpp"

namespace thermal {

struct SliceSummary {
    double start = 0, end = 0;
    double planned_heat = 0, rasterized_heat = 0;
    std::array<double, 4> nominal_inward_watts{};
    std::array<std::size_t, 4> modeled_faces{};
    double largest_decay_rate = 0, suggested_step = 0;
    std::size_t controlling_cell = 0;
};

struct LayoutSummary {
    double capacity = 0;
    double smallest_capacity = 0, largest_capacity = 0;
    double lowest_k = 0, highest_k = 0;
    double total_planned_heat = 0;
    std::size_t cells = 0;
    std::vector<SliceSummary> stages;
};

LayoutSummary inspect(const Case& input);
void write_plan(std::ostream& out, const Case& input, const LayoutSummary& summary);

} // namespace thermal
