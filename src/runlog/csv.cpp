#include "thermal/run.hpp"
#include <iomanip>
#include <limits>
#include <ostream>
#include <stdexcept>

namespace thermal {

void write_header(std::ostream& out, const Case& c) {
    out << "frame,second,phase,min_c,max_c,hot_cell,energy_j,stored_delta_j,load_j"
           ",west_j,east_j,south_j,north_j,signed_step_balance_j,field_balance_j"
           ",max_step_balance_j,steps,total_pcg_iterations,max_pcg_iterations,max_pcg_residual";
    for (const auto& p : c.probes)
        out << ',' << p.name << "_c," << p.name << "_min_c," << p.name << "_max_c,"
            << p.name << "_above_s," << p.name << "_crossed_at_s";
    out << '\n';
}

void write_frame(std::ostream& out, const Frame& frame, const State& state) {
    const auto& b = state.balance;
    if (frame.ordinal != state.ordinal || frame.time != state.time)
        throw std::logic_error("frame does not describe supplied state");
    out << std::setprecision(std::numeric_limits<double>::max_digits10)
        << frame.ordinal << ',' << frame.time << ',' << frame.stage << ','
        << frame.extrema.low << ',' << frame.extrema.high << ',' << frame.extrema.hottest
        << ',' << frame.energy << ',' << b.stored << ',' << b.load;
    for (double edge : b.edges)
        out << ',' << edge;
    out << ',' << b.signed_error << ',' << frame.recomputed_balance
        << ',' << b.largest_step_error << ',' << b.steps << ',' << b.iterations
        << ',' << b.max_iterations << ',' << b.worst_residual;
    for (const auto& p : state.probes) {
        out << ',' << p.last << ',' << p.low << ',' << p.high << ',' << p.seconds_above << ',';
        if (p.first_above >= 0.) out << p.first_above;
    }
    out << '\n';
    if (!out) throw std::runtime_error("cannot write report frame");
}

void write_field(std::ostream& out, const Run& run) {
    out << "cell,x_center_m,y_center_m,temperature_c,capacity_j_per_k\n"
        << std::setprecision(std::numeric_limits<double>::max_digits10);
    const auto& mesh = run.mesh();
    const auto& state = run.state();
    for (std::size_t i = 0; i < mesh.size(); ++i) {
        const auto r = mesh.bounds(i);
        out << i << ',' << (r.x0 + r.x1) * 0.5 << ',' << (r.y0 + r.y1) * 0.5 << ','
            << state.field[i] << ',' << mesh.mass[i] << '\n';
    }
    if (!out) throw std::runtime_error("cannot write temperature field");
}

} // namespace thermal
