#include "test_util.hpp"
#include "thermal/run.hpp"
#include <algorithm>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iterator>

using namespace thermal;
using testing::check;
using testing::fails;
using testing::near;

namespace {

namespace fs = std::filesystem;

class TestDirectory {
public:
    TestDirectory() {
        const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
        location = fs::temp_directory_path() / ("coldplate-operations-" + std::to_string(now));
        if (!fs::create_directory(location)) throw std::runtime_error("cannot create test directory");
    }
    ~TestDirectory() {
        std::error_code ignored;
        fs::remove_all(location, ignored);
    }
    fs::path location;
};

Case switching_case() {
    auto c = testing::basic(2, 2);
    c.numerics = {.2, .25, 1.03, 1e-12, 400};
    c.initial = 20.;
    c.probes = {{"bulk", {0., 0., 2., 2.}, 20.3}, {"top", {.15, .2, .37, 1.2}, 21.2}};
    c.phases[0].loads = {{"first", {0., 0., 2., 2.}, 8.}};
    c.phases.push_back(Phase{.37, {}, {}});
    c.phases.push_back(Phase{.8, {}, {{"last", {0., 0., 2., 2.}, 4.}}});
    return c;
}

State load(const fs::path& file, const Case& c) {
    std::ifstream input(file, std::ios::binary);
    return read_checkpoint(input, c);
}

std::string contents(const fs::path& file) {
    std::ifstream input(file, std::ios::binary);
    return {std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};
}

std::string csv_row(Run& run) {
    std::ostringstream report;
    write_frame(report, run.frame(), run.state());
    return report.str();
}

void check_switching() {
    auto c = switching_case();
    Run run(c);
    near(run.frame().energy, 80., 0., "initial ledger reference");
    near(run.frame().recomputed_balance, 0., 0., "initial audit closure");
    const auto next = run.next();
    check(next.ordinal == 1 && next.stage == 0, "first report");
    near(next.extrema.high, 20.5, 1e-11, "first report temperature");
    near(run.state().probes[0].first_above, .15, 2e-11, "crossing inside step localized");
    near(run.state().probes[0].seconds_above, .1, 2e-11, "first observed hot dwell");

    const auto hold_start = run.next();
    near(hold_start.time, .5, 0., "report lattice stable over phase change");
    near(hold_start.extrema.high, 20.74, 1e-10, "stage split honored despite nonaligned time");
    check(hold_start.stage == 1, "first hold phase visible");
    near(run.state().balance.load, 2.96, 2e-12, "variable duty joules");
    const auto hold = run.next();
    near(hold.extrema.high, hold_start.extrema.high, 1e-10, "power cut keeps energy under insulation");
    near(run.state().balance.load, 2.96, 2e-12, "power cut no stale forcing");
    const auto restart = run.next();
    check(restart.stage == 2, "second branch live after its phase edge");
    near(restart.extrema.low, 20.94, 2e-10, "second load integrated after phase switch");
    auto end = run.next();
    check(run.done() && end.ordinal == 5, "failed to include shortened final report");
    near(end.time, 1.03, 0., "short final report time");
    near(end.extrema.high, 20.97, 1e-10, "restarted thermal load analytic result");
    near(run.state().probes[0].seconds_above, .88, 2e-11, "over-limit seconds across three phases");
    check(run.state().probes[1].first_above < 0., "unreached test ceiling reported a trigger");
    near(run.state().balance.load, 3.88, 2e-11, "total planned heat");
    near(end.recomputed_balance, 0., 1e-10, "field energy closes");
    fails([&] { run.next(); }, "completed run");
    std::cout << "three-phase hot_c=" << end.extrema.high << " joules=" << run.state().balance.load
              << " hot_seconds=" << run.state().probes[0].seconds_above << '\n';
}

void check_checkpoint() {
    TestDirectory scratch;
    const auto target = scratch.location / "thermal.run";
    auto config = switching_case();
    Run continuous(config);
    for (int i = 0; i < 2; ++i) continuous.next();
    save_checkpoint(target, continuous);
    const std::string saved = contents(target);
    check(!saved.empty() && saved.find("coldplate 1") == 0, "failed to publish checkpoint");
    Run restored(config);
    restored.resume(load(target, config));
    check(csv_row(continuous) == csv_row(restored), "roundtrip CRM detail differs");

    std::size_t checked = 0;
    while (!continuous.done()) {
        continuous.next();
        restored.next();
        check(csv_row(continuous) == csv_row(restored), "resumed reports differ from uninterrupted run");
        check(continuous.state().field == restored.state().field, "resumed field differs");
        ++checked;
    }
    check(checked == 3 && restored.done(), "checkpoint missed future report");
    save_checkpoint(target, restored);
    check(load(target, config).ordinal == 5, "checkpoint replace did not take place");

    fs::path stage = target;
    stage += ".stage";
    fs::create_directory(stage);
    const auto before_collision = contents(target);
    fails([&] { save_checkpoint(target, restored); }, "staging path already exists");
    check(contents(target) == before_collision, "conflicting writer altered valid checkpoint");
    fs::remove(stage);

    auto bytes = saved;
    auto audit_pos = bytes.find("audit ") + std::string("audit ").size();
    check(audit_pos < bytes.size() && bytes[audit_pos] >= '0' && bytes[audit_pos] <= '9', "audit not found");
    bytes[audit_pos] = bytes[audit_pos] == '1' ? '2' : '1';
    fails([&] { std::istringstream corrupted(bytes); read_checkpoint(corrupted, config); },
          "checksum mismatch");
    fails([&] { std::istringstream truncated(saved.substr(0, saved.size() - 1)); read_checkpoint(truncated, config); },
          "ended early");
    fails([&] { std::istringstream trail(saved + "garbage"); read_checkpoint(trail, config); },
          "after checkpoint");

    auto altered = config;
    altered.phases.back().loads[0].watts = 3.;
    fails([&] { load(target, altered); }, "case key differs");
    auto malformed = load(target, config);
    malformed.probes[0].last += 1.;
    fails([&] { restored.resume(malformed); }, "probe state disagrees");
    malformed = load(target, config);
    malformed.balance.stored += 1.;
    fails([&] { restored.resume(malformed); }, "inventory disagrees");
    malformed = load(target, config);
    malformed.ordinal -= 1;
    fails([&] { restored.resume(malformed); }, "declared report boundary");
    std::cout << "checkpoint replayed " << checked << " final reports byte-identically with corruption checks\n";
}

void rejected_step_is_retryable() {
    auto c = testing::basic(12, 8);
    c.substrate = {600., 13.};
    c.numerics.iterations = 1;
    auto& p = c.phases[0];
    p.boundaries[2] = {BoundaryKind::temperature, 40., 0.};
    p.boundaries[3] = {BoundaryKind::film, 5., 25.};
    p.loads = {{"p", {.04, .02, .5, .64}, 5.8}};
    Mesh mesh(c);
    const auto forcing = mesh.forcing(p);
    Integrator solver(mesh, c.numerics);
    Field state(mesh.size(), c.initial);
    const Field prior = state;
    fails([&] { solver.step(forcing, 0., .1, state); }, "iteration limit");
    check(state == prior, "nonconvergent trial published state");
    fails([&] { solver.step(forcing, .5, .5, state); }, "invalid integration interval");
    c.numerics.iterations = 1000;
    Integrator good(mesh, c.numerics);
    const auto accepted = good.step(forcing, 0., .1, state);
    check(accepted.iterations > 1 && accepted.relative_residual <= c.numerics.relative_tolerance,
          "retry did not produce a true converged solution");
    check(accepted.edge_joules[2] > 0. && accepted.edge_joules[3] < 0., "mixed boundary heat sign");
    near(accepted.balance_error, 0., 1e-9, "successful retry conserves energy");
}

void report_snap_and_tie() {
    auto config = testing::basic(2, 2);
    config.numerics = {.06, .1, .3, 1e-12, 100};
    config.phases.push_back(Phase{.1, {}, {{"late", {0., 0., 2., 2.}, 4.}}});
    Run run(config);
    const auto start = run.frame();
    check(start.extrema.hottest == 0, "ties must choose first row-major cell");
    const auto boundary = run.next();
    check(boundary.stage == 1, "reported phase must correspond to the right-sided schedule");
    near(boundary.extrema.high, 20., 0., "right-sided forcing leaked into old interval");
    near(run.state().balance.load, 0., 0., "new load claimed early");
    const auto heating = run.next();
    near(heating.extrema.high, 20.1, 2e-13, "post-boundary heating");
    const auto final = run.next();
    near(final.time, config.numerics.end, 0., "decimal report lattice near end");
    check(run.done() && final.ordinal == 3, "duplicate almost-equal terminal report");
    std::ostringstream pixels;
    write_field(pixels, run);
    const auto csv = pixels.str();
    check(std::count(csv.begin(), csv.end(), '\n') == 5, "field export missed a cell");
    check(csv.find("0,0.5,0.5,") != std::string::npos, "wrong cell coordinate");
}
} // namespace

int main() {
    return testing::suite([] {
        check_switching();
        check_checkpoint();
        rejected_step_is_retryable();
        report_snap_and_tie();
    });
}
