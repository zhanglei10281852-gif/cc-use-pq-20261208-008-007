#include "test_util.hpp"
#include "thermal/step.hpp"
#include <algorithm>
#include <array>
#include <iomanip>

using namespace thermal;
using testing::check;
using testing::near;

namespace {

const double pi = std::acos(-1.);

struct ModeRun {
    double error = 0.;
    double worst_step_balance = 0.;
    double final_energy_error = 0.;
};

double eigenvalue(const Case& c, unsigned k, unsigned l, bool semidiscrete) {
    const double dx = c.width / double(c.nx), dy = c.height / double(c.ny);
    const double diffusivity = c.substrate.conductivity / c.substrate.volumetric_capacity;
    if (!semidiscrete) {
        const double x = double(k) * pi / c.width, y = double(l) * pi / c.height;
        return diffusivity * (x * x + y * y);
    }
    const double x = std::sin(double(k) * pi / (2. * double(c.nx))) / dx;
    const double y = std::sin(double(l) * pi / (2. * double(c.ny))) / dy;
    return 4. * diffusivity * (x * x + y * y);
}

ModeRun modal(std::size_t nx, std::size_t ny, std::size_t steps, bool semidiscrete) {
    auto c = testing::basic(nx, ny);
    c.width = 1.6;
    c.height = 1.2;
    c.substrate = {2., 25.};
    c.numerics.relative_tolerance = 1e-13;
    const double duration = .4;
    const Mesh mesh(c);
    const auto phase = mesh.forcing(c.phases[0]);
    Field expected(mesh.size()), state(mesh.size());
    const double expected_drop = std::exp(-duration * eigenvalue(c, 2, 1, semidiscrete));
    for (std::size_t j = 0; j < c.ny; ++j) {
        const double eta = (double(j) + .5) / double(c.ny);
        for (std::size_t i = 0; i < c.nx; ++i) {
            const double xi = (double(i) + .5) / double(c.nx);
            const double mode = 7. * std::cos(2. * pi * xi) * std::cos(pi * eta);
            state[mesh.cell(i, j)] = 20. + mode;
            expected[mesh.cell(i, j)] = 20. + expected_drop * mode;
        }
    }
    const double original = mesh.energy(state);
    Integrator solver(mesh, c.numerics);
    ModeRun result{};
    for (std::size_t j = 0; j < steps; ++j) {
        const double from = duration * double(j) / double(steps);
        const double to = duration * double(j + 1) / double(steps);
        const auto report = solver.step(phase, from, to, state);
        check(report.relative_residual <= c.numerics.relative_tolerance, "unverified modal solver residual");
        check(report.load_joules == 0., "insulated mode picked up load");
        result.worst_step_balance = std::max(result.worst_step_balance, std::abs(report.balance_error));
    }
    long double squared = 0.;
    for (std::size_t k = 0; k < state.size(); ++k) {
        const long double delta = double(state[k] - expected[k]);
        squared += delta * delta;
    }
    result.error = std::sqrt(double(squared / state.size()));
    result.final_energy_error = std::abs(mesh.energy(state) - original);
    return result;
}

void verify_spatial_order() {
    const std::array<ModeRun, 3> results{
        modal(12, 9, 80, false), modal(24, 18, 80, false), modal(48, 36, 80, false)};
    for (const auto& level : results) {
        check(level.error > 0., "spatial test unexpectedly exact with finite grid");
        check(level.worst_step_balance < 2e-8, "insulated modal step violates energy balance");
        check(level.final_energy_error < 1e-7, "insulated modal final energy changed");
    }
    const double ratio_a = results[0].error / results[1].error;
    const double ratio_b = results[1].error / results[2].error;
    check(ratio_a > 3.8 && ratio_a < 4.3 && ratio_b > 3.7 && ratio_b < 4.3,
          "spatial refinement does not show second-order decay");
    check(results[2].error < .004, "fine spatial error above 0.004 C rms");
    std::cout << std::setprecision(10) << "space rms=" << results[0].error << ','
              << results[1].error << ',' << results[2].error
              << " ratios=" << ratio_a << ',' << ratio_b << '\n';
}

void verify_temporal_order() {
    const auto coarse = modal(25, 19, 4, true);
    const auto middle = modal(25, 19, 8, true);
    const auto fine = modal(25, 19, 16, true);
    const double ratio_a = coarse.error / middle.error;
    const double ratio_b = middle.error / fine.error;
    check(ratio_a > 3.9 && ratio_a < 4.2 && ratio_b > 3.9 && ratio_b < 4.2,
          "implicit centered update does not show second-order time convergence");
    check(fine.error < .001, "fine timestep error above 0.001 C rms");
    std::cout << std::setprecision(10) << "time rms=" << coarse.error << ',' << middle.error
              << ',' << fine.error << " ratios=" << ratio_a << ',' << ratio_b << '\n';
}

void reference_resistances() {
    auto c = testing::basic(20, 3);
    c.height = 1.2;
    c.thickness = .7;
    c.substrate = {2., 9.};
    c.tiles = {{{1., 0., 2., c.height}, {10., 17.}}};
    const double hot = 40., cold = 12., film = 5.;
    auto& phase = c.phases[0];
    phase.boundaries[0] = {BoundaryKind::film, hot, film};
    phase.boundaries[1] = {BoundaryKind::temperature, cold, 0.};

    // Series resistance of two slabs and one external fluid film, per unit face area.
    const double heat = (hot - cold) / (1. / film + 1. / 2. + 1. / 10.);
    const double area = c.height * c.thickness;
    Mesh mesh(c);
    Field equilibrium(mesh.size());
    for (std::size_t i = 0; i < mesh.size(); ++i) {
        const auto region = mesh.bounds(i);
        const double x = (region.x0 + region.x1) * .5;
        const double resistance = std::min(1., x) / 2. + std::max(0., x - 1.) / 10.;
        equilibrium[i] = hot - heat * (1. / film + resistance);
    }
    Field state = equilibrium;
    const auto forcing = mesh.forcing(phase);
    Integrator solver(mesh, c.numerics);
    const auto first = solver.step(forcing, 0., .14, state);
    near(first.edge_joules[0], heat * area * .14, 5e-12, "steady heat through film");
    near(first.edge_joules[1], -heat * area * .14, 5e-12, "steady heat through fixed-temperature edge");
    for (std::size_t i = 0; i < state.size(); ++i)
        near(state[i], equilibrium[i], 1e-10, "steady heterogeneous field preserved");
    near(first.stored_joules, 0., 5e-12, "steady field gained energy");

    const auto insulated = mesh.forcing(Phase{});
    const auto second = solver.step(insulated, .14, .16, state);
    check(second.iterations > 0, "isolating steady flow did not drive internal relaxation");
    near(second.stored_joules, 0., 2e-10, "insulated relaxation changes total heat");
    for (const auto edge : second.edge_joules)
        near(edge, 0., 0., "insulated boundary transfers heat");
    std::cout << "series heat_w=" << heat * area
              << " west_j=" << first.edge_joules[0] << " east_j=" << first.edge_joules[1] << '\n';
}

void source_only_uniform_reference() {
    auto c = testing::basic(17, 13);
    c.thickness = .25;
    c.substrate = {.5, 12.};
    c.initial = 18.5;
    c.numerics.relative_tolerance = 1e-13;
    auto& p = c.phases[0];
    p.loads = {{"area", {0., 0., c.width, c.height}, 21.}};
    const Mesh mesh(c);
    auto forcing = mesh.forcing(p);
    Field u(mesh.size(), c.initial);
    const double energy0 = mesh.energy(u);
    Integrator solver(mesh, c.numerics);
    const std::array<double, 4> stops{0., .13, .4, .73};
    for (std::size_t i = 1; i < stops.size(); ++i) {
        const auto heat = solver.step(forcing, stops[i - 1], stops[i], u);
        near(heat.load_joules, 21. * (stops[i] - stops[i - 1]), 2e-12, "right integrated source");
        near(heat.balance_error, 0., 2e-10, "source-only balance");
    }
    const double exact = c.initial + 21. * stops.back() / (c.width * c.height * c.thickness * 12.);
    for (const double temperature : u)
        near(temperature, exact, 2e-11, "closed form uniform source temperature");
    near(mesh.energy(u) - energy0, 21. * stops.back(), 2e-10, "uniform source total joules");
    std::cout << "uniform hot_c=" << exact << " injected_j=" << 21. * stops.back() << '\n';
}
} // namespace

int main() {
    return testing::suite([] {
        verify_spatial_order();
        verify_temporal_order();
        reference_resistances();
        source_only_uniform_reference();
    });
}
