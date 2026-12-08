#include "thermal/inspection.hpp"
#include "thermal/numeric.hpp"
#include <algorithm>
#include <iomanip>
#include <ostream>

namespace thermal {
namespace {

SliceSummary summarize(const Mesh& mesh, const Phase& phase, const Forcing& forcing,
                       const Field& initial, double end, double requested_step) {
    SliceSummary s{};
    s.start = phase.start;
    s.end = end;
    Sum nominal;
    for (const auto& load : phase.loads)
        nominal.add(load.watts);
    s.planned_heat = nominal.get();
    s.rasterized_heat = forcing.injected_watts;
    s.nominal_inward_watts = mesh.face_power(initial, forcing);
    for (const auto& face : forcing.faces)
        ++s.modeled_faces[static_cast<std::size_t>(face.edge)];
    for (std::size_t i = 0; i < mesh.size(); ++i) {
        const double rate = (mesh.diagonal[i] + forcing.loss[i]) / mesh.mass[i];
        if (rate > s.largest_decay_rate) {
            s.largest_decay_rate = rate;
            s.controlling_cell = i;
        }
    }
    // Sufficient for the explicit half of the centered step to have
    // nonnegative entries. The solve still accepts a larger supplied step.
    s.suggested_step = s.largest_decay_rate == 0. ? requested_step
                     : std::min(requested_step, 2. / s.largest_decay_rate);
    return s;
}
} // namespace

LayoutSummary inspect(const Case& input) {
    const Mesh mesh(input);
    const Field initial(mesh.size(), input.initial);
    LayoutSummary summary{};
    summary.cells = mesh.size();
    const auto cv = std::minmax_element(mesh.mass.begin(), mesh.mass.end());
    const auto k = std::minmax_element(mesh.conductivity.begin(), mesh.conductivity.end());
    summary.smallest_capacity = *cv.first;
    summary.largest_capacity = *cv.second;
    summary.lowest_k = *k.first;
    summary.highest_k = *k.second;
    Sum mass;
    Sum input_heat;
    for (double value : mesh.mass)
        mass.add(value);
    summary.capacity = mass.get();
    summary.stages.reserve(input.phases.size());
    for (std::size_t i = 0; i < input.phases.size(); ++i) {
        const auto& phase = input.phases[i];
        const auto end = i + 1 < input.phases.size() ? input.phases[i + 1].start : input.numerics.end;
        auto stage = summarize(mesh, phase, mesh.forcing(phase), initial, end, input.numerics.step);
        input_heat.add(stage.planned_heat * (stage.end - stage.start));
        summary.stages.push_back(stage);
    }
    summary.total_planned_heat = input_heat.get();
    return summary;
}

void write_plan(std::ostream& out, const Case& input, const LayoutSummary& summary) {
    out << std::setprecision(12) << "case_key " << case_key(input) << '\n'
        << "cells " << summary.cells << '\n'
        << "capacity_j_per_k " << summary.capacity << '\n'
        << "cell_capacity_j_per_k " << summary.smallest_capacity << ' ' << summary.largest_capacity << '\n'
        << "conductivity_w_per_mk " << summary.lowest_k << ' ' << summary.highest_k << '\n'
        << "planned_total_load_j " << summary.total_planned_heat << '\n';
    out << "phase,start_s,end_s,load_w,mapped_w,limiting_cell,"
           "max_diagonal_per_capacity_hz,suggested_step_s,west_in_w,east_in_w,south_in_w,north_in_w"
           ",west_faces,east_faces,south_faces,north_faces\n";
    std::size_t number = 0;
    for (const auto& p : summary.stages) {
        out << number++ << ',' << p.start << ',' << p.end << ',' << p.planned_heat << ','
            << p.rasterized_heat << ',' << p.controlling_cell << ',' << p.largest_decay_rate << ',' << p.suggested_step;
        for (double watts : p.nominal_inward_watts) out << ',' << watts;
        for (auto faces : p.modeled_faces) out << ',' << faces;
        out << '\n';
    }
}

} // namespace thermal
