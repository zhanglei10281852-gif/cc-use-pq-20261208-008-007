#include "thermal/monitor.hpp"
#include "thermal/numeric.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace thermal {
namespace {

bool finite(double f) { return std::isfinite(f); }

double fraction(double level, double old, double fresh) {
    return std::clamp((level - old) / (fresh - old), 0., 1.);
}

void add(HeatStep step, Balance& balance) {
    balance.load += step.load_joules;
    balance.stored += step.stored_joules;
    for (std::size_t edge = 0; edge < balance.edges.size(); ++edge)
        balance.edges[edge] += step.edge_joules[edge];
    balance.signed_error += step.balance_error;
    balance.largest_step_error = std::max(balance.largest_step_error, std::abs(step.balance_error));
    balance.worst_residual = std::max(balance.worst_residual, step.relative_residual);
    ++balance.steps;
    balance.iterations += step.iterations;
    balance.max_iterations = std::max(balance.max_iterations, step.iterations);
}
} // namespace

Monitor::Monitor(const Mesh& mesh, const std::vector<Probe>& probes) {
    sensors_.reserve(probes.size());
    std::size_t occupied = 0;
    for (const auto& probe : probes) {
        Sensor sensor;
        sensor.ceiling = probe.ceiling;
        Sum area;
        for (std::size_t i = 0; i < mesh.size(); ++i) {
            const double fragment = overlap(mesh.bounds(i), probe.region);
            if (fragment <= 0.) continue;
            // Fix a global bound before inserting, even if probes coincide.
            if (++occupied > 3 * max_cells)
                throw std::runtime_error("probe footprint exceeds shared memory budget");
            sensor.footprint.emplace_back(i, fragment);
            area.add(fragment);
        }
        sensor.size = area.get();
        if (sensor.size <= 0.) throw std::runtime_error("empty probe footprint");
        sensors_.push_back(std::move(sensor));
    }
}

double Monitor::Sensor::read(const Field& field) const {
    Sum result;
    for (auto [cell, weight] : footprint)
        result.add(field.at(cell) * weight);
    return result.get() / size;
}

void Monitor::Sensor::accept(double from, double until, double current, ProbeState& prior) const {
    const double before = prior.last;
    prior.low = std::min(prior.low, current);
    prior.high = std::max(prior.high, current);
    prior.last = current;
    const bool was_above = before > ceiling;
    const bool is_above = current > ceiling;
    const double dt = until - from;
    if (was_above && is_above) {
        prior.seconds_above += dt;
        if (prior.first_above < 0.) prior.first_above = from;
    } else if (was_above) {
        prior.seconds_above += dt * fraction(ceiling, before, current);
        if (prior.first_above < 0.) prior.first_above = from;
    } else if (is_above) {
        const double crossing = fraction(ceiling, before, current);
        prior.seconds_above += dt * (1. - crossing);
        if (prior.first_above < 0.) prior.first_above = from + dt * crossing;
    }
}

std::vector<ProbeState> Monitor::initial(const Field& field) const {
    std::vector<ProbeState> history;
    history.reserve(sensors_.size());
    for (const auto& sensor : sensors_) {
        const double value = sensor.read(field);
        history.push_back(ProbeState{value, value, value, 0., value > sensor.ceiling ? 0. : -1.});
    }
    return history;
}

void Monitor::accept(const HeatStep& heat, const Field& field, Balance& balance,
                     std::vector<ProbeState>& history) const {
    if (history.size() != sensors_.size()) throw std::logic_error("history size mismatch");
    add(heat, balance);
    for (std::size_t index = 0; index < history.size(); ++index) {
        const double value = sensors_[index].read(field);
        if (!finite(value)) throw std::runtime_error("probe reading is not finite");
        sensors_[index].accept(heat.started, heat.ended, value, history[index]);
    }
}

std::vector<double> Monitor::temperatures(const Field& field) const {
    std::vector<double> result;
    result.reserve(sensors_.size());
    for (const auto& sensor : sensors_)
        result.push_back(sensor.read(field));
    return result;
}

void Monitor::validate_history(const Field& field, double seconds, const Balance& balance,
                               const std::vector<ProbeState>& history) const {
    if (history.size() != sensors_.size()) throw std::runtime_error("checkpoint probe count differs");
    if (!(finite(balance.load) && balance.load >= 0 && finite(balance.stored) &&
          finite(balance.signed_error) && finite(balance.largest_step_error) &&
          balance.largest_step_error >= 0 && finite(balance.worst_residual) &&
          balance.worst_residual >= 0 && balance.steps <= max_steps &&
          balance.max_iterations <= balance.iterations &&
          balance.iterations <= std::size_t(20000) * balance.steps))
        throw std::runtime_error("checkpoint ledger is out of range");
    for (double edge : balance.edges)
        if (!finite(edge)) throw std::runtime_error("checkpoint edge ledger is not finite");
    const auto samples = temperatures(field);
    for (std::size_t i = 0; i < samples.size(); ++i) {
        const auto& h = history[i];
        const double tolerance = 1e-10 * std::max(1., std::abs(samples[i]));
        if (!(finite(h.low) && finite(h.high) && finite(h.last) &&
              h.low <= h.last && h.last <= h.high &&
              std::abs(h.last - samples[i]) <= tolerance &&
              finite(h.seconds_above) && h.seconds_above >= 0. &&
              h.seconds_above <= seconds + 1e-10 * std::max(1., seconds) &&
              (h.first_above == -1. || (h.first_above >= 0. && h.first_above <= seconds)) &&
              (h.first_above != -1. || h.seconds_above == 0.)))
            throw std::runtime_error("checkpoint probe state disagrees with field or time");
    }
}

Extremum extrema(const Field& field) {
    if (field.empty()) throw std::invalid_argument("empty thermal field");
    const auto low = std::min_element(field.begin(), field.end());
    const auto high = std::max_element(field.begin(), field.end());
    return {*low, *high, static_cast<std::size_t>(high - field.begin())};
}

} // namespace thermal
