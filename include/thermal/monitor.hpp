#pragma once
#include "thermal/step.hpp"
#include <utility>

namespace thermal {

struct ProbeState {
    double last = 0, low = 0, high = 0;
    double seconds_above = 0, first_above = -1;
};

struct Balance {
    double load = 0, stored = 0;
    std::array<double, 4> edges{};
    double signed_error = 0, largest_step_error = 0;
    double worst_residual = 0;
    std::size_t steps = 0, iterations = 0, max_iterations = 0;
};

struct Extremum {
    double low = 0, high = 0;
    std::size_t hottest = 0;
};

class Monitor {
public:
    Monitor(const Mesh& mesh, const std::vector<Probe>& probes);
    std::vector<ProbeState> initial(const Field& field) const;
    void accept(const HeatStep& heat, const Field& field, Balance& balance,
                std::vector<ProbeState>& histories) const;
    std::vector<double> temperatures(const Field& field) const;
    void validate_history(const Field& field, double seconds, const Balance& balance,
                          const std::vector<ProbeState>& histories) const;

private:
    struct Sensor {
        double ceiling = 0;
        std::vector<std::pair<std::size_t, double>> footprint;
        double size = 0.;
        double read(const Field& field) const;
        void accept(double from, double until, double current, ProbeState& prior) const;
    };
    std::vector<Sensor> sensors_;
};

Extremum extrema(const Field& field);

} // namespace thermal
