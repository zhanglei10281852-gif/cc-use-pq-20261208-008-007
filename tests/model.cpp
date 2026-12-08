#include "test_util.hpp"
#include "thermal/inspection.hpp"
#include "thermal/monitor.hpp"
#include <limits>
#include <numeric>

using namespace thermal;
using testing::check;
using testing::fails;
using testing::near;

namespace {

const std::string fixture =
    "# Cooling coupon\n"
    "grid 8 6 2 2 .1\n"
    "initial 23\n"
    "substrate 4 3500\n"
    "clock .02 .11 .38 1e-11 200\n"
    "tile .2 .3 .7 .9 10 4500\n"
    "probe upstream 0 0 .7 .8 27\n"
    "phase 0\n"
    "side west temperature 18\n"
    "side east film 35 12\n"
    "side south flux 5\n"
    "load rack1 .03 .04 1.7 1.9 14\n"
    "phase .18\n"
    "load rack1 .2 .6 1.7 1.9 10\n";

Case read(const std::string& text) {
    std::istringstream input(text);
    return read_case(input);
}

void format_contract() {
    const auto parsed = read(fixture);
    check(parsed.nx == 8 && parsed.ny == 6 && parsed.phases.size() == 2, "case parsed wrong topology");
    check(parsed.phases[0].boundaries[1].kind == BoundaryKind::film, "film boundary not parsed");
    near(parsed.phases[0].boundaries[1].film_coefficient, 12., 0., "film coefficient");
    check(parsed.phases[1].boundaries[1].kind == BoundaryKind::insulated, "phase inherited a prior side");
    check(parsed.phases[1].loads.size() == 1, "prior phase's loads were retained");
    std::ostringstream canonical;
    write_case(canonical, parsed);
    const auto reread = read(canonical.str());
    check(case_key(parsed) == case_key(reread), "case round trip changes identity");
    check(case_key(parsed) == case_key(read("# ignored formatting\n" + fixture)), "comment changes identity");
    auto changed = reread;
    changed.phases.back().loads[0].watts += .01;
    check(case_key(changed) != case_key(parsed), "power edit did not change identity");
    fails([&] { read(fixture + "side east film 27\n"); }, "expected film coefficient");
    fails([&] { read(fixture + "grid 2 2 1 1 1\n"); }, "must precede");
    fails([&] { read("initial 1\ninitial 2\n" + fixture); }, "duplicate plate setting");
    fails([&] { read(fixture + "side north insulated\nside north insulated\n"); }, "duplicate side");
    fails([&] { read(fixture + "phase .1\n"); }, "strictly increasing");
    fails([&] { read(fixture + "load rack1 0 0 .2 .4 12\n"); }, "duplicate load");
    fails([&] { read(fixture + "side north insulated extra\n"); }, "unexpected tokens");
    fails([] { read("grid 2 3 1 1 1\n"); }, "needs grid");
    auto invalid = testing::basic();
    invalid.substrate.conductivity = std::numeric_limits<double>::infinity();
    fails([&] { validate(invalid); }, "conductivity");
    invalid = testing::basic();
    invalid.numerics.step = 1e-8;
    fails([&] { validate(invalid); }, "step budget");
    invalid = testing::basic();
    invalid.probes = {{"p", {-1., 0., 1., 1.}, 14.}};
    fails([&] { validate(invalid); }, "rectangle");
    invalid = testing::basic();
    invalid.nx = std::numeric_limits<std::size_t>::max();
    fails([&] { validate(invalid); }, "grid size");
}

void geometry_and_power() {
    auto plan = testing::basic(4, 2);
    plan.tiles = {{{0, 0, 1, 2}, {5, 11}}, {{.4, 0, 1, 1}, {12, 3}}};
    plan.phases[0].loads = {{"narrow", {.4, .15, .41, 1.83}, 7.3},
                            {"wide", {.2, .4, 1.65, 1.4}, 4.8}};
    const Mesh mesh(plan);
    const auto i = mesh.cell(1, 0);
    near(mesh.conductivity[i], 12., 0., "overlapping material precedence");
    near(mesh.mass[i], 1.5, 0., "cell thermal capacity");
    near(mesh.conductivity[mesh.cell(0, 1)], 5., 0., "underlying material");
    near(mesh.east[i], 48. / 7., 2e-14, "harmonic conductance across material boundary");
    near(mesh.north[i], (2. / (1. / 12. + 1. / 5.)) * .5, 2e-14, "harmonic upward");
    near(mesh.east.back(), 0, 0, "outside east conductance");
    near(mesh.north.back(), 0, 0, "outside north conductance");

    const auto power = mesh.forcing(plan.phases[0]);
    near(power.injected_watts, 12.1, 2e-13, "overlapping loads retain total watts");
    near(std::accumulate(power.power.begin(), power.power.end(), 0.),
         power.injected_watts, 2e-13, "load shares add up");
    check(power.power[mesh.cell(0, 0)] > power.power[mesh.cell(3, 0)], "thin load mapped to wrong column");
    check(power.faces.empty(), "insulated borders have no exchange face");

    Field arbitrary(mesh.size()), loss(mesh.size());
    for (std::size_t cursor = 0; cursor < arbitrary.size(); ++cursor)
        arbitrary[cursor] = 13 + double(cursor * cursor) * .03;
    mesh.loss(arbitrary, power, loss);
    near(std::accumulate(loss.begin(), loss.end(), 0.), 0., 2e-13, "internal face energy cancels");
    mesh.loss(Field(mesh.size(), 4.), power, loss);
    for (const double row : loss) near(row, 0., 0., "constant insulating mode");
    fails([&] { mesh.bounds(mesh.size()); }, "cell index");
}

void boundary_projection() {
    auto plan = testing::basic(3, 5);
    auto& p = plan.phases[0];
    p.boundaries[0] = {BoundaryKind::temperature, 23., 0.};
    p.boundaries[1] = {BoundaryKind::film, 18., 7.};
    p.boundaries[2] = {BoundaryKind::flux, 3., 0.};
    p.boundaries[3] = {BoundaryKind::flux, -11., 0.};
    const Mesh mesh(plan);
    const auto forcing = mesh.forcing(p);
    const auto face_power = mesh.face_power(Field(mesh.size(), 20.), forcing);
    const double area = plan.height * plan.thickness;
    const double half_cell_resistance = (mesh.dx / 2.) / plan.substrate.conductivity;
    near(face_power[0], 3. * area / half_cell_resistance, 2e-13, "Dirichlet half-cell resistance");
    near(face_power[1], -2. * area / (half_cell_resistance + 1. / 7.), 2e-13, "Robin series resistance");
    near(face_power[2], 6., 2e-13, "inward flux sign");
    near(face_power[3], -22., 2e-13, "outward flux sign");
    auto summary = inspect(plan);
    near(summary.capacity, 4., 3e-14, "report total capacity");
    check(summary.stages[0].suggested_step <= plan.numerics.step, "advisory step exceeds request");
    check(summary.stages[0].modeled_faces[0] == 5 && summary.stages[0].modeled_faces[2] == 3,
          "corner belongs to both physical faces");
    std::ostringstream report;
    write_plan(report, plan, summary);
    check(report.str().find("max_diagonal_per_capacity_hz") != std::string::npos, "missing report column");
}

void area_probe() {
    const Mesh mesh(testing::basic(2, 2));
    const std::vector<Probe> sensors{{"edge", {.75, .5, 1.25, 1.5}, 31.}};
    const Field field{20., 30., 35., 45.};
    Monitor monitor(mesh, sensors);
    const auto values = monitor.temperatures(field);
    near(values.at(0), 32.5, 2e-14, "exact probe fraction average");
    auto history = monitor.initial(field);
    near(history[0].first_above, 0., 0., "initial excursion");
    HeatStep advanced{};
    advanced.started = 0.;
    advanced.ended = 2.;
    Balance balance;
    monitor.accept(advanced, Field{18., 28., 30., 38.}, balance, history);
    near(history[0].last, 28.5, 2e-14, "updated measurement");
    near(history[0].seconds_above, .75, 2e-14, "linearly interpolated down-crossing");
    near(history[0].high, 32.5, 2e-14, "earlier hottest probe sample retained");
    monitor.validate_history(Field{18., 28., 30., 38.}, 2., balance, history);
    fails([&] { monitor.validate_history(field, 2., balance, history); }, "probe state disagrees");
}

} // namespace

int main() {
    return testing::suite([] {
        format_contract();
        geometry_and_power();
        boundary_projection();
        area_probe();
        std::cout << "validated case grammar, face resistance, power raster and probe history\n";
    });
}
