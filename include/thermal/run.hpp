#pragma once
#include "thermal/monitor.hpp"
#include <filesystem>

namespace thermal {

struct State {
    double time = 0;
    std::size_t ordinal = 0;
    Field field;
    Balance balance;
    std::vector<ProbeState> probes;
};

struct Frame {
    double time;
    std::size_t ordinal;
    std::size_t stage;
    Extremum extrema;
    double energy;
    double recomputed_balance;
};

class Run {
public:
    explicit Run(Case input);
    const State& state() const noexcept { return state_; }
    const Case& config() const noexcept { return input_; }
    const Mesh& mesh() const noexcept { return mesh_; }
    bool done() const noexcept { return state_.time >= input_.numerics.end; }
    std::size_t phase_index(double time) const;
    double report_time(std::size_t ordinal) const;
    Frame frame() const;
    Frame next();
    void resume(State state);
private:
    void select_phase(std::size_t number);
    Case input_;
    Mesh mesh_;
    Monitor monitor_;
    Integrator integrator_;
    State state_;
    Forcing forcing_;
    std::size_t phase_cache_;
    double initial_energy_;
};

void write_header(std::ostream& out, const Case& input);
void write_frame(std::ostream& out, const Frame& frame, const State& state);
void write_field(std::ostream& out, const Run& run);
void save_checkpoint(const std::filesystem::path& target, const Run& run);
State read_checkpoint(std::istream& in, const Case& input);

} // namespace thermal
