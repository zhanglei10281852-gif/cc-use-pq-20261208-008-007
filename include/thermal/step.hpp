#pragma once
#include "thermal/mesh.hpp"

namespace thermal {

struct HeatStep {
    double started = 0;
    double ended = 0;
    double load_joules = 0;
    std::array<double, 4> edge_joules{};
    double stored_joules = 0;
    double balance_error = 0;
    double relative_residual = 0;
    std::size_t iterations = 0;
};

class Integrator {
public:
    Integrator(const Mesh& mesh, Numerics settings);
    HeatStep step(const Forcing& phase, double from, double to, Field& state);
private:
    void multiply(const Field& x, Field& result) const;
    double check_residual();
    void reset_direction();
    void solve(HeatStep& audit);

    const Mesh& mesh_;
    Numerics settings_;
    Field diagonal_, rhs_, candidate_, residual_, scaled_, direction_, product_;
    double half_dt_ = 0;
    double measure_ = 0;
};

} // namespace thermal
