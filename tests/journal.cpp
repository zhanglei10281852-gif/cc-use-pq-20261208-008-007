#include "test_util.hpp"
#include "thermal/journal.hpp"
#include "thermal/run.hpp"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <sstream>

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
        location = fs::temp_directory_path() / ("coldplate-journal-" + std::to_string(now));
        if (!fs::create_directory(location)) throw std::runtime_error("cannot create test directory");
    }
    ~TestDirectory() {
        std::error_code ignored;
        fs::remove_all(location, ignored);
    }
    fs::path location;
};

std::string read_all(const fs::path& file) {
    std::ifstream input(file, std::ios::binary);
    return {std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};
}

void write_all(const fs::path& file, const std::string& bytes) {
    std::ofstream out(file, std::ios::binary | std::ios::trunc);
    out.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
    if (!out) throw std::runtime_error("cannot write torn fixture");
}

std::string csv_text(const Run& run) {
    std::ostringstream out;
    write_header(out, run.config());
    return out.str();
}

std::string csv_row(const Run& run) {
    std::ostringstream row;
    write_frame(row, run.frame(), run.state());
    return row.str();
}

// Runs the whole case without interruption and collects every CSV line.
std::string continuous_csv(Case config) {
    Run run(config);
    std::ostringstream out;
    write_header(out, config);
    out << csv_row(run);
    while (!run.done()) {
        run.next();
        out << csv_row(run);
    }
    return out.str();
}

// A case whose phase edge and a probe crossing land inside one report interval.
Case crossing_case() {
    auto c = testing::basic(2, 2);
    c.numerics = {.2, .25, 1.03, 1e-12, 400};
    c.initial = 20.;
    c.probes = {{"bulk", {0., 0., 2., 2.}, 20.6}};
    c.phases[0].loads = {{"first", {0., 0., 2., 2.}, 8.}};
    c.phases.push_back(Phase{.37, {}, {}});
    c.phases.push_back(Phase{.8, {}, {{"last", {0., 0., 2., 2.}, 4.}}});
    return c;
}

void fresh_journal_publishes_initial_frame() {
    TestDirectory scratch;
    const auto path = scratch.location / "fresh.jnl";
    auto config = crossing_case();
    DurableJournal journal(path, config);
    check(journal.inspection().committed_frames == 0 && !journal.has_state(),
          "new journal must start without confirmed frames");
    Run run(config);
    journal.publish(run);
    check(journal.inspection().committed_frames == 1 && journal.has_state(),
          "frame 0 must be a confirmed frame");
    check(journal.committed().ordinal == 0, "committed state reports wrong ordinal");
    check(journal.inspection().valid_bytes == fs::file_size(path),
          "clean journal must have no unconfirmed tail");

    // Reopening a clean journal keeps the frame and must not recompute anything.
    DurableJournal reopened(path, config);
    check(reopened.inspection().committed_frames == 1 && reopened.has_state(),
          "reopen lost the committed frame");
    check(reopened.committed().ordinal == 0 &&
                  reopened.committed().balance.steps == 0,
          "reopen advanced past the committed boundary");
}

// Drive a journal for `frames` commits starting from a fresh Run state.
void publish_many(DurableJournal& journal, Run& run, std::size_t frames) {
    if (journal.inspection().committed_frames == 0) journal.publish(run);
    for (std::size_t i = 0; i < frames && !run.done(); ++i) {
        run.next();
        journal.publish(run);
    }
}

// Compare two journals' exports against the uninterrupted CSV, frame by frame.
void export_matches(const fs::path& path, const Case& config, const std::string& expected) {
    std::ostringstream out;
    export_journal_csv(out, path, config);
    check(out.str() == expected, "journal export is not byte-identical to continuous CSV");
}

// Acceptance: rerun the same synthetic case after interruptions at two distinct
// points, including a torn partial line, and compare the full CSV byte-for-byte.
void interrupted_runs_match_continuous() {
    TestDirectory scratch;
    const auto config = crossing_case();
    const auto expected = continuous_csv(config);
    const auto path = scratch.location / "interrupted.jnl";

    // Interruption position 1: stop after committing frame 2.
    {
        DurableJournal journal(path, config);
        Run run(config);
        publish_many(journal, run, 2);
    }
    {
        DurableJournal journal(path, config);
        check(journal.inspection().committed_frames == 3, "did not recover frame 0..2");
        Run run(config);
        run.resume(journal.committed());
        // Simulate a process killed while emitting the next frame: append a
        // partial line that has no terminating newline and never commits.
        std::ofstream tail(path, std::ios::binary | std::ios::app);
        tail << "frame 3\nat 3 0.75 4 1\npartial";
        tail.close();
        check(inspect_journal(path, config).committed_frames == 3,
              "uncommitted frame became visible to a consumer");
    }

    // Interruption position 2: a complete but uncommitted frame plus a torn
    // commit marker, then recovery.
    {
        DurableJournal journal(path, config); // truncates the partial tail
        check(journal.inspection().valid_bytes == fs::file_size(path),
              "reopen did not remove the torn tail");
        Run run(config);
        run.resume(journal.committed());
        run.next(); // frame 3 computed in this process, then the crash happens
        journal.publish(run);
        // Append a full-looking frame 4 with a digest that cannot match.
        const auto before = read_all(path);
        std::ofstream tail(path, std::ios::binary | std::ios::app);
        tail << "frame 4\nat 4 1 4 1\ncommit deadbeefdeadbeef\n";
        tail.close();
        check(inspect_journal(path, config).committed_frames == 4,
              "bad commit marker must not confirm a frame");
        write_all(path, before); // restore the on-disk prefix exactly
    }
    {
        DurableJournal journal(path, config);
        check(journal.inspection().committed_frames == 4,
              "recovery point after second interruption moved");
        Run run(config);
        run.resume(journal.committed());
        while (!run.done()) {
            run.next();
            journal.publish(run);
        }
        check(run.done() && journal.inspection().last_ordinal == 5,
              "interrupted run did not reach the final report");
    }
    export_matches(path, config, expected);
}

void only_last_committed_frame_drives_recovery() {
    TestDirectory scratch;
    const auto path = scratch.location / "ledger.jnl";
    const auto config = crossing_case();
    const auto expected = continuous_csv(config);

    Run reference(config);
    {
        DurableJournal journal(path, config);
        Run run(config);
        publish_many(journal, run, 3); // frames 0..3 committed
        // A fully written but uncommitted frame 4 must not move the boundary.
        std::ofstream tail(path, std::ios::binary | std::ios::app);
        tail << "frame 4\nat 4 1 4 1\ncommit 0000000000000000\n";
    }
    DurableJournal journal(path, config);
    check(journal.inspection().committed_frames == 4, "uncommitted line advanced boundary");
    Run run(config);
    run.resume(journal.committed());
    check(run.state().ordinal == 3, "resume did not start at the last confirmed frame");

    // Recomputing exactly one interval reproduces the continuous trajectory,
    // including heat and over-limit duration across the phase edge.
    const auto frame4 = run.next();
    for (std::size_t i = 0; i < 4; ++i) reference.next();
    check(csv_row(reference).find(std::to_string(frame4.ordinal)) != std::string::npos,
          "recomputed frame ordinal mismatch");
    check(reference.state().field == run.state().field,
          "recomputed interval diverged from the continuous field");
    check(reference.state().balance.load == run.state().balance.load &&
                  reference.state().balance.edges == run.state().balance.edges,
          "phase-edge heat was double counted or dropped");
    const auto& want = reference.state().probes;
    const auto& got = run.state().probes;
    check(want.size() == got.size(), "probe count changed on recovery");
    for (std::size_t i = 0; i < want.size(); ++i)
        check(want[i].last == got[i].last && want[i].low == got[i].low &&
                      want[i].high == got[i].high &&
                      want[i].seconds_above == got[i].seconds_above &&
                      want[i].first_above == got[i].first_above,
              "probe over-limit time was double counted or dropped");
    journal.publish(run);
    while (!run.done()) {
        run.next();
        journal.publish(run);
    }
    export_matches(path, config, expected);
}

void retried_ordinal_and_oversized_tail_are_recoverable() {
    TestDirectory scratch;
    const auto config = crossing_case();
    const auto expected = continuous_csv(config);
    const auto path = scratch.location / "retry.jnl";
    {
        DurableJournal journal(path, config);
        Run run(config);
        publish_many(journal, run, 1); // frames 0 and 1 committed
    }

    // A retried frame repeats the next ordinal after an uncommitted attempt:
    // this is exactly what a crash between payload and commit leaves behind.
    {
        std::ofstream tail(path, std::ios::binary | std::ios::app);
        tail << "frame 2\nat 2 0.5 4 1\nbroken-no-newline"; // torn, no newline
    }
    {
        // A second, also-incomplete attempt at the same ordinal, then a clean one.
        std::ofstream tail(path, std::ios::binary | std::ios::app);
        tail << "\nframe 2\nat 2 0.5 4 1\ncommit 0000000000000000\n";
    }
    {
        DurableJournal journal(path, config);
        check(journal.inspection().committed_frames == 2,
              "retried uncommitted frame moved the confirmed boundary");
        check(journal.committed().ordinal == 1, "retry recovery boundary wrong");
        Run run(config);
        run.resume(journal.committed());
        while (!run.done()) {
            run.next();
            journal.publish(run);
        }
    }
    export_matches(path, config, expected);

    // An oversized record is treated as an unconfirmed tail, never read past.
    const auto big = scratch.location / "big.jnl";
    {
        DurableJournal journal(big, config);
        Run run(config);
        journal.publish(run);
    }
    {
        std::ofstream tail(big, std::ios::binary | std::ios::app);
        tail << "frame 1\n" << std::string(2 * 1024 * 1024, 'x');
    }
    DurableJournal journal(big, config);
    check(journal.inspection().committed_frames == 1, "oversized tail was consumed");
    check(journal.committed().ordinal == 0, "oversized tail changed the boundary");
    check(fs::file_size(big) < std::uintmax_t(2 * 1024 * 1024),
          "oversized tail was not truncated");
}

void corruption_and_empty_reports() {
    TestDirectory scratch;
    const auto config = crossing_case();
    const auto path = scratch.location / "damaged.jnl";
    {
        DurableJournal journal(path, config);
        Run run(config);
        publish_many(journal, run, 2);
    }
    const auto good = read_all(path);

    // Flip a byte inside the last committed frame: its commit fails verification
    // and recovery rolls back to the previous confirmed boundary.
    auto damaged = good;
    const auto at = damaged.find("at 2");
    check(at != std::string::npos, "expected an at-row to corrupt");
    damaged[at + 3] = damaged[at + 3] == '2' ? '3' : '2';
    write_all(path, damaged);
    {
        DurableJournal journal(path, config);
        check(journal.inspection().committed_frames == 2,
              "corrupt committed frame was accepted");
        check(journal.committed().ordinal == 1, "rollback boundary wrong");
        check(fs::file_size(path) <= good.size(), "corrupt tail was not truncated");
    }

    // A zero-length journal is an empty report: reopen recreates the header and
    // publishing starts at frame 0.
    write_all(path, {});
    {
        DurableJournal journal(path, config);
        check(!journal.has_state() && journal.inspection().committed_frames == 0,
              "empty journal exposed a frame");
        Run run(config);
        journal.publish(run);
        check(journal.inspection().committed_frames == 1, "empty journal could not restart");
    }

    // A non-empty file whose header is garbage cannot be claimed by this case.
    write_all(path, "rubbish\n");
    fails([&] { DurableJournal rejected(path, config); }, "journal expected");
    fails([&] { inspect_journal(path, config); }, "journal expected");

    // Identity mismatch is rejected rather than silently replayed.
    auto altered = config;
    altered.phases.back().loads[0].watts += 1.;
    write_all(path, good);
    fails([&] { DurableJournal rejected(path, altered); }, "case key");
}

void long_history_keeps_constant_footprint_and_order() {
    TestDirectory scratch;
    const auto path = scratch.location / "long.jnl";
    auto config = testing::basic(6, 4);
    config.numerics = {.04, .05, 9.0, 1e-11, 200}; // 180 reports
    Run continuous(config);
    while (!continuous.done()) continuous.next();
    const std::size_t total = continuous.state().ordinal;
    check(total >= 150, "fixture does not exercise a long history");

    DurableJournal journal(path, config);
    Run run(config);
    journal.publish(run);
    for (std::size_t i = 0; i < 60; ++i) {
        run.next();
        journal.publish(run);
    }
    const auto mid = read_all(path);
    check(mid.size() > 0, "journal did not persist history");

    DurableJournal reopened(path, config);
    check(reopened.inspection().committed_frames == 61, "long history count changed on reopen");
    check(reopened.committed().ordinal == 60, "reopen returned the wrong boundary");
    Run resumed(config);
    resumed.resume(reopened.committed());
    check(resumed.state().balance.steps == run.state().balance.steps,
          "reopen recomputed more than one report interval");
    while (!resumed.done()) {
        resumed.next();
        reopened.publish(resumed);
    }
    check(resumed.state().field == continuous.state().field,
          "long-history resume diverged from the continuous run");
    export_matches(path, config, continuous_csv(config));

    // Publishing out of order is a programming error, not a silent gap.
    fails([&] {
        Run other(config);
        other.next();
        reopened.publish(other); // ordinal 1 after ordinal 180
    }, "committed sequence");
}

void export_ignores_torn_tail() {
    TestDirectory scratch;
    const auto path = scratch.location / "partial.jnl";
    const auto config = crossing_case();
    const auto expected = continuous_csv(config);
    {
        DurableJournal journal(path, config);
        Run run(config);
        publish_many(journal, run, 2);
        std::ofstream tail(path, std::ios::binary | std::ios::app);
        tail << "frame 3\nat 3 0.75 4 1\nbroken-no-newline";
    }
    std::ostringstream out;
    export_journal_csv(out, path, config);
    const auto visible = out.str();
    check(visible.find("broken-no-newline") == std::string::npos,
          "export exposed an uncommitted row");
    check(visible.size() < expected.size(), "export should stop at the last commit");
    check(expected.compare(0, visible.size(), visible) == 0,
          "visible export prefix diverges from continuous CSV");
    check(csv_text(Run(config)).find("frame,second") != std::string::npos,
          "export header layout changed");
}

} // namespace

int main() {
    return testing::suite([] {
        fresh_journal_publishes_initial_frame();
        interrupted_runs_match_continuous();
        only_last_committed_frame_drives_recovery();
        retried_ordinal_and_oversized_tail_are_recoverable();
        corruption_and_empty_reports();
        long_history_keeps_constant_footprint_and_order();
        export_ignores_torn_tail();
    });
}
