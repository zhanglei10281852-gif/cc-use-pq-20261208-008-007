#include "thermal/run.hpp"
#include "thermal/numeric.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace thermal {
namespace {

Case checked(Case c) {
    validate(c);
    return c;
}

bool close(double first, double second) {
    const double scale = std::max({std::abs(first), std::abs(second), 1e-8});
    return std::abs(first - second) <= 8. * std::numeric_limits<double>::epsilon() * scale;
}
} // namespace

Run::Run(Case input)
    : input_(checked(std::move(input))), mesh_(input_), monitor_(mesh_, input_.probes),
      integrator_(mesh_, input_.numerics), phase_cache_(input_.phases.size()), initial_energy_(0.) {
    state_.field.assign(mesh_.size(), input_.initial);
    state_.probes = monitor_.initial(state_.field);
    initial_energy_ = mesh_.energy(state_.field);
}

std::size_t Run::phase_index(double time) const {
    if (!std::isfinite(time) || time < 0. || time > input_.numerics.end)
        throw std::invalid_argument("time outside project clock");
    const auto& phases = input_.phases;
    auto next = std::upper_bound(phases.begin(), phases.end(), time,
        [](double instant, const Phase& phase) { return instant < phase.start; });
    return static_cast<std::size_t>(next - phases.begin() - 1);
}

double Run::report_time(std::size_t ordinal) const {
    if (ordinal > max_steps) throw std::invalid_argument("report ordinal outside budget");
    const double nominal = double(ordinal) * input_.numerics.output;
    const double final_time = input_.numerics.end;
    return nominal < final_time && !close(nominal, final_time) ? nominal : final_time;
}

void Run::select_phase(std::size_t number) {
    if (phase_cache_ == number) return;
    forcing_ = mesh_.forcing(input_.phases[number]);
    phase_cache_ = number;
}

Frame Run::frame() const {
    const double energy = mesh_.energy(state_.field);
    Sum received;
    received.add(state_.balance.load);
    for (double edge : state_.balance.edges)
        received.add(edge);
    return {state_.time, state_.ordinal, phase_index(state_.time), extrema(state_.field),
            energy, (energy - initial_energy_) - received.get()};
}

Frame Run::next() {
    if (done()) throw std::logic_error("cannot advance a completed run");
    const double goal = report_time(state_.ordinal + 1);
    while (state_.time < goal) {
        if (state_.balance.steps == max_steps)
            throw std::runtime_error("run exceeded step budget");
        const auto phase = phase_index(state_.time);
        const double phase_end = phase + 1 < input_.phases.size()
                               ? input_.phases[phase + 1].start : input_.numerics.end;
        const double next_time = std::min({goal, phase_end, state_.time + input_.numerics.step});
        select_phase(phase);
        try {
            const auto heat = integrator_.step(forcing_, state_.time, next_time, state_.field);
            monitor_.accept(heat, state_.field, state_.balance, state_.probes);
        } catch (const std::exception& failure) {
            throw std::runtime_error("phase " + std::to_string(phase) +
                                     " at time " + std::to_string(state_.time) + ": " + failure.what());
        }
        state_.time = next_time;
    }
    ++state_.ordinal;
    return frame();
}

void Run::resume(State state) {
    if (!std::isfinite(state.time) || state.time < 0. ||
        state.time != report_time(state.ordinal) || (state.ordinal != 0 && report_time(state.ordinal - 1) == state.time))
        throw std::runtime_error("checkpoint is not at its declared report boundary");
    if (state.field.size() != mesh_.size())
        throw std::runtime_error("checkpoint grid size differs");
    if (state.balance.steps < state.ordinal)
        throw std::runtime_error("checkpoint stored fewer steps than reports");
    all_finite(state.field, "checkpoint temperature is not finite");
    monitor_.validate_history(state.field, state.time, state.balance, state.probes);
    const auto& audit = state.balance;
    const double final_energy = mesh_.energy(state.field);
    Sum exchanges;
    exchanges.add(audit.load);
    double scale = std::max({1., std::abs(initial_energy_), std::abs(final_energy), std::abs(audit.stored)});
    for (double edge : audit.edges) {
        exchanges.add(edge);
        scale = std::max(scale, std::abs(edge));
    }
    const double drift = 512. * std::numeric_limits<double>::epsilon() * scale
                       * (1. + std::sqrt(double(audit.steps)));
    if (!std::isfinite(final_energy) ||
        std::abs((final_energy - initial_energy_) - audit.stored) > drift ||
        std::abs((audit.stored - exchanges.get()) - audit.signed_error) > drift)
        throw std::runtime_error("checkpoint thermal inventory disagrees with ledger");
    state_ = std::move(state);
}

} // namespace thermal
