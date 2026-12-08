#pragma once
#include "thermal/run.hpp"
#include <cstddef>
#include <filesystem>
#include <iosfwd>
#include <memory>

namespace thermal {

// Snapshot of what a consumer can confirm from a durable journal. Only frames
// whose commit marker is present and whose checksum verifies are counted; a
// partial trailing frame is never visible here.
struct JournalInspection {
    std::size_t committed_frames = 0; // number of consumer-visible frames
    std::size_t last_ordinal = 0;     // ordinal of the last committed frame
    std::uintmax_t valid_bytes = 0;   // byte length of the confirmed prefix
    std::uintmax_t file_bytes = 0;    // byte length on disk (may include a torn tail)
};

// Crash-interruptible report output.
//
// A frame is published atomically with respect to readers: the frame lines are
// flushed and synced first, and only then is the trailing "commit" line made
// durable. Reopening a journal discards (truncates) every byte past the last
// verified commit, whether the next frame was partially written or fully
// written but never committed. Recovery resumes from the last committed frame,
// so at most one report interval is recomputed. The scan streams the file and
// retains only the last confirmed frame, so ordinary-build peak memory does not
// grow with the number of historical reports.
class DurableJournal {
public:
    // Opens an existing journal or creates a new one for the given case.
    DurableJournal(const std::filesystem::path& path, const Case& input);
    ~DurableJournal();
    DurableJournal(const DurableJournal&) = delete;
    DurableJournal& operator=(const DurableJournal&) = delete;

    const JournalInspection& inspection() const noexcept { return inspection_; }
    bool has_state() const noexcept { return has_state_; }
    // Full state of the last committed frame; valid only when has_state().
    const State& committed() const;

    // Durably publishes one frame together with the run state behind it.
    // The frame must describe run.state() and its ordinal must continue the
    // committed sequence without gaps.
    void publish(const Run& run);
private:
    struct Sink;
    JournalInspection inspection_;
    State state_;
    bool has_state_ = false;
    std::unique_ptr<Sink> sink_;
};

// Streams the committed prefix of a journal and renders it with the legacy CSV
// layout, byte-for-byte identical to an uninterrupted "run --csv" output. Any
// uncommitted tail is ignored. Throws if the journal does not belong to input.
void export_journal_csv(std::ostream& out, const std::filesystem::path& path, const Case& input);

// Reads only the committed prefix metadata without reconstructing a state.
JournalInspection inspect_journal(const std::filesystem::path& path, const Case& input);

} // namespace thermal
