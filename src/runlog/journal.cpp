#include "thermal/journal.hpp"
#include "digest.hpp"
#include <algorithm>
#include <cerrno>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <string>
#ifdef __linux__
#include <fcntl.h>
#include <unistd.h>
#endif

namespace thermal {
namespace {

constexpr auto precision = std::numeric_limits<double>::max_digits10;
constexpr std::size_t block = 32;
constexpr std::size_t max_line = 1u << 20;
constexpr const char* magic = "coldplate-journal";

using detail::Integrity;

// Reads newline-delimited records while counting every byte consumed, so the
// caller can truncate the file at the last confirmed boundary.
class LineReader {
public:
    explicit LineReader(std::istream& in) : in_(in) {}
    enum class Status { line, clean_eof, torn_line, line_too_long };
    Status next(std::string& line) {
        line.clear();
        for (;;) {
            const int byte = in_.get();
            if (byte == std::char_traits<char>::eof())
                return line.empty() && in_.eof() ? Status::clean_eof : Status::torn_line;
            ++total_bytes_;
            if (byte == '\n') return Status::line;
            if (line.size() == max_line) return Status::line_too_long;
            line += static_cast<char>(byte);
        }
    }
    std::uintmax_t bytes() const noexcept { return total_bytes_; }
private:
    std::istream& in_;
    std::uintmax_t total_bytes_ = 0;
};

struct ScanResult {
    std::uintmax_t valid_bytes = 0;     // bytes covered by verified commits
    std::uintmax_t total_bytes = 0;
    std::size_t committed = 0;
    std::size_t last_ordinal = 0;
};

std::istringstream parse(const std::string& raw, const char* expected) {
    std::istringstream row(raw);
    row.imbue(std::locale::classic());
    std::string tag;
    if (!(row >> tag) || tag != expected)
        throw std::runtime_error(std::string("journal expected ") + expected);
    return row;
}

void no_extra(std::istringstream& row) {
    std::string leftover;
    if (row >> leftover) throw std::runtime_error("extra data on journal row");
    if (row.fail() && !row.eof()) throw std::runtime_error("invalid journal field");
}

// A frame is accumulated while its lines stream through; it only becomes
// visible to the visitor when its commit digest verifies.
struct PendingFrame {
    State state;
    std::size_t cells = 0, probe_count = 0;
    std::string csv;
    std::size_t next_block = 0;
    bool have_at = false, have_audit = false, have_csv = false;
    std::size_t probe_rows = 0;
};

void begin_frame(PendingFrame& pending) {
    pending = PendingFrame{};
}

void accept_at(PendingFrame& pending, const std::string& raw) {
    auto row = parse(raw, "at");
    row >> pending.state.ordinal >> pending.state.time >> pending.cells >> pending.probe_count;
    no_extra(row);
    pending.have_at = true;
}

void accept_audit(PendingFrame& pending, const std::string& raw) {
    auto row = parse(raw, "audit");
    auto& a = pending.state.balance;
    row >> a.load >> a.stored >> a.signed_error >> a.largest_step_error >>
            a.worst_residual >> a.steps >> a.iterations >> a.max_iterations;
    for (double& edge : a.edges) row >> edge;
    no_extra(row);
    pending.have_audit = true;
}

void accept_probe(PendingFrame& pending, const std::string& raw) {
    auto row = parse(raw, "probe");
    std::string label;
    ProbeState value{};
    row >> label >> value.last >> value.low >> value.high >>
            value.seconds_above >> value.first_above;
    no_extra(row);
    pending.state.probes.push_back(value);
    ++pending.probe_rows;
}

void accept_block(PendingFrame& pending, const std::string& raw) {
    auto row = parse(raw, "block");
    std::size_t offset = 0;
    row >> offset;
    if (offset != pending.next_block)
        throw std::runtime_error("journal cell ranges overlap or have a gap");
    const auto stop = std::min(pending.cells, offset + block);
    if (pending.state.field.size() != pending.cells)
        pending.state.field.resize(pending.cells);
    for (std::size_t i = offset; i < stop; ++i)
        row >> pending.state.field[i];
    no_extra(row);
    pending.next_block = stop;
}

void accept_csv(PendingFrame& pending, const std::string& raw) {
    const std::string prefix = "csv ";
    if (raw.compare(0, prefix.size(), prefix) != 0 || raw.size() == prefix.size())
        throw std::runtime_error("journal missing csv payload");
    pending.csv = raw.substr(prefix.size());
    pending.have_csv = true;
}

// A frame visitor reacts when a frame is opened and when it is confirmed:
//   void begin();
//   void line(const std::string&);                          // each frame row
//   void commit(const PendingFrame&, std::string csv);      // verified frame
template <class Visitor>
ScanResult scan_stream(std::istream& in, const Case& input, Visitor& visitor) {
    validate(input);
    LineReader reader(in);
    ScanResult result;
    std::string line;

    auto first = reader.next(line);
    if (first == LineReader::Status::clean_eof) {
        result.total_bytes = reader.bytes();
        return result;
    }
    if (first != LineReader::Status::line)
        throw std::runtime_error("journal header is torn or unreadable");
    auto head = parse(line, magic);
    unsigned version = 0;
    std::string key;
    head >> version >> key;
    no_extra(head);
    if (version != 1 || key != case_key(input))
        throw std::runtime_error("journal header version or case key differs");

    PendingFrame pending;
    bool in_frame = false;
    Integrity frame_digest;
    std::size_t next_expected = 0;
    std::size_t frame_ordinal = 0;

    for (;;) {
        const auto status = reader.next(line);
        if (status == LineReader::Status::clean_eof)
            break;
        if (status != LineReader::Status::line)
            break; // torn final line or oversized record: unconfirmed tail
        result.total_bytes = reader.bytes();

        std::istringstream tag_row(line);
        tag_row.imbue(std::locale::classic());
        std::string tag;
        if (!(tag_row >> tag)) break; // blank line inside a frame is corruption

        if (tag == "frame") {
            std::size_t ordinal = 0;
            try {
                auto numbered = parse(line, "frame");
                numbered >> ordinal;
                no_extra(numbered);
            } catch (const std::exception&) {
                break; // malformed frame marker: stop at the confirmed prefix
            }
            // A frame may repeat the last uncommitted ordinal (a retry after a
            // crash). Anything else is a sequence break: stop at the last
            // verified prefix rather than publishing an unordered frame.
            if (ordinal != next_expected && (!in_frame || ordinal != frame_ordinal))
                break;
            in_frame = true;
            frame_ordinal = ordinal;
            begin_frame(pending);
            frame_digest = Integrity{};
            frame_digest.line(line);
            visitor.begin();
            continue;
        }
        if (tag == "commit") {
            if (!in_frame) break; // stray seal outside a frame: stop at prefix
            try {
                auto committed = parse(line, "commit");
                std::string digest;
                committed >> digest;
                no_extra(committed);
                const bool complete =
                    pending.have_at && pending.have_audit && pending.have_csv &&
                    pending.probe_rows == pending.probe_count &&
                    pending.state.probes.size() == pending.probe_count &&
                    pending.next_block == pending.cells &&
                    pending.cells == input.nx * input.ny;
                // The digest covers the frame payload only; the commit line is
                // the seal, so it must not be mixed in before comparison.
                if (!complete || digest != frame_digest.digest() ||
                    pending.state.ordinal != frame_ordinal ||
                    frame_ordinal != next_expected)
                    break; // frame never confirmed: keep the previous prefix
            } catch (const std::exception&) {
                break; // malformed seal: the frame stays unconfirmed
            }
            frame_digest.line(line);
            visitor.commit(pending, std::move(pending.csv));
            ++result.committed;
            result.last_ordinal = pending.state.ordinal;
            result.valid_bytes = reader.bytes();
            next_expected = pending.state.ordinal + 1;
            in_frame = false;
            continue;
        }
        if (!in_frame) break; // stray content outside a frame
        frame_digest.line(line);
        try {
            if (tag == "at") accept_at(pending, line);
            else if (tag == "audit") accept_audit(pending, line);
            else if (tag == "probe") accept_probe(pending, line);
            else if (tag == "block") accept_block(pending, line);
            else if (tag == "csv") accept_csv(pending, line);
            else break; // unknown record: stop at the confirmed prefix
        } catch (const std::exception&) {
            break; // malformed uncommitted frame: discard the whole tail
        }
        visitor.line(line);
    }
    result.total_bytes = reader.bytes();
    return result;
}

// Recovery visitor: keeps only the most recently committed frame's state.
class RecoveryVisitor {
public:
    void begin() {}
    void line(const std::string&) {}
    void commit(const PendingFrame& pending, std::string /*csv*/) {
        state = pending.state;
        has_state = true;
    }
    State state;
    bool has_state = false;
};

// Export visitor: emits each committed frame's stored CSV row immediately, so
// no historical rows are retained in memory.
class ExportVisitor {
public:
    explicit ExportVisitor(std::ostream& out) : out_(out) {}
    void begin() {}
    void line(const std::string&) {}
    void commit(const PendingFrame&, std::string csv) {
        out_ << csv << '\n';
        if (!out_) throw std::runtime_error("cannot write CSV export");
    }
private:
    std::ostream& out_;
};

// Inspection visitor: counts only.
class CountVisitor {
public:
    void begin() {}
    void line(const std::string&) {}
    void commit(const PendingFrame&, std::string) {}
};

std::string header_line(const Case& input) {
    std::ostringstream line;
    line.imbue(std::locale::classic());
    line << magic << " 1 " << case_key(input) << '\n';
    return line.str();
}

std::string render_csv(const Run& run) {
    std::ostringstream row;
    row.imbue(std::locale::classic());
    write_frame(row, run.frame(), run.state());
    auto text = row.str();
    if (!text.empty() && text.back() == '\n') text.pop_back();
    return text;
}

#ifdef __linux__
class PosixSink {
public:
    explicit PosixSink(int descriptor) : fd_(descriptor) {}
    PosixSink(const std::filesystem::path& path, int flags) {
        fd_ = ::open(path.c_str(), flags, 0644);
        if (fd_ < 0) throw std::runtime_error("cannot open journal for append");
    }
    ~PosixSink() { if (fd_ >= 0) ::close(fd_); }
    PosixSink(const PosixSink&) = delete;
    PosixSink& operator=(const PosixSink&) = delete;
    void append(const std::string& bytes) {
        const char* data = bytes.data();
        std::size_t remaining = bytes.size();
        while (remaining > 0) {
            const auto written = ::write(fd_, data, remaining);
            if (written < 0) {
                if (errno == EINTR) continue;
                throw std::runtime_error("journal write failed");
            }
            if (written == 0) throw std::runtime_error("journal write made no progress");
            data += written;
            remaining -= static_cast<std::size_t>(written);
        }
    }
    void sync() {
        if (::fsync(fd_) != 0) throw std::runtime_error("journal sync failed");
    }
private:
    int fd_ = -1;
};
using JournalSink = PosixSink;
#else
class StreamSink {
public:
    explicit StreamSink(const std::filesystem::path& path)
        : file_(path, std::ios::binary | std::ios::app) {
        if (!file_) throw std::runtime_error("cannot open journal for append");
    }
    void append(const std::string& bytes) {
        file_ << bytes;
        if (!file_) throw std::runtime_error("journal write failed");
    }
    void sync() {
        file_.flush();
        if (!file_) throw std::runtime_error("journal sync failed");
    }
private:
    std::ofstream file_;
};
using JournalSink = StreamSink;
#endif

} // namespace

struct DurableJournal::Sink : JournalSink {
    using JournalSink::JournalSink;
};

DurableJournal::DurableJournal(const std::filesystem::path& path, const Case& input) {
    validate(input);
    std::error_code size_error;
    const bool exists = std::filesystem::exists(path, size_error);
    if (size_error) throw std::runtime_error("cannot stat journal");
    const auto disk_size =
        exists ? std::filesystem::file_size(path, size_error) : std::uintmax_t(0);
    if (size_error) throw std::runtime_error("cannot stat journal");

    if (!exists || disk_size == 0) {
        // Publish the identity header through a freshly (re)created file so a
        // reader can never observe an unnamed journal. An existing zero-byte
        // path is treated as an empty report and reinitialized.
#ifdef __linux__
        const int flags = exists ? (O_WRONLY | O_TRUNC) : (O_WRONLY | O_CREAT | O_EXCL);
        sink_ = std::make_unique<Sink>(path, flags);
#else
        sink_ = std::make_unique<Sink>(path);
#endif
        const auto header = header_line(input);
        sink_->append(header);
        sink_->sync();
        inspection_.file_bytes = inspection_.valid_bytes =
            static_cast<std::uintmax_t>(header.size());
        return;
    }
    inspection_.file_bytes = disk_size;

    RecoveryVisitor visitor;
    ScanResult scanned;
    {
        std::ifstream file(path, std::ios::binary);
        if (!file) throw std::runtime_error("cannot open journal");
        scanned = scan_stream(file, input, visitor);
    }
    if (scanned.valid_bytes != disk_size)
        std::filesystem::resize_file(path, scanned.valid_bytes);
    inspection_.committed_frames = scanned.committed;
    inspection_.last_ordinal = scanned.last_ordinal;
    inspection_.valid_bytes = scanned.valid_bytes;
    inspection_.file_bytes = scanned.valid_bytes;
    if (visitor.has_state) {
        state_ = std::move(visitor.state);
        has_state_ = true;
    }
#ifdef __linux__
    sink_ = std::make_unique<Sink>(path, O_WRONLY | O_APPEND);
#else
    sink_ = std::make_unique<Sink>(path);
#endif
}

DurableJournal::~DurableJournal() = default;

const State& DurableJournal::committed() const {
    if (!has_state_) throw std::logic_error("journal has no committed frame");
    return state_;
}

void DurableJournal::publish(const Run& run) {
    const Frame& frame = run.frame();
    const State& state = run.state();
    if (frame.ordinal != state.ordinal || frame.time != state.time)
        throw std::logic_error("frame does not describe supplied state");
    const std::size_t next_ordinal = has_state_ ? inspection_.last_ordinal + 1 : 0;
    if (frame.ordinal != next_ordinal)
        throw std::logic_error("journal frame would skip the committed sequence");
    if (frame.time != run.report_time(frame.ordinal))
        throw std::logic_error("journal frame is not on its report lattice");

    const Case& input = run.config();
    if (state.field.size() != input.nx * input.ny ||
        state.probes.size() != input.probes.size())
        throw std::logic_error("journal state dimensions differ from case");

    std::ostringstream body;
    body.imbue(std::locale::classic());
    body << std::setprecision(precision);
    Integrity integrity;
    const auto emit = [&](const std::string& content) {
        integrity.line(content);
        body << content << '\n';
    };

    emit("frame " + std::to_string(frame.ordinal));
    {
        std::ostringstream row;
        row.imbue(std::locale::classic());
        row << std::setprecision(precision)
            << "at " << state.ordinal << ' ' << state.time << ' '
            << state.field.size() << ' ' << state.probes.size();
        emit(row.str());
    }
    {
        const auto& a = state.balance;
        std::ostringstream row;
        row.imbue(std::locale::classic());
        row << std::setprecision(precision)
            << "audit " << a.load << ' ' << a.stored << ' ' << a.signed_error << ' '
            << a.largest_step_error << ' ' << a.worst_residual << ' ' << a.steps << ' '
            << a.iterations << ' ' << a.max_iterations;
        for (double edge : a.edges) row << ' ' << edge;
        emit(row.str());
    }
    for (std::size_t i = 0; i < state.probes.size(); ++i) {
        const auto& p = state.probes[i];
        std::ostringstream row;
        row.imbue(std::locale::classic());
        row << std::setprecision(precision)
            << "probe " << input.probes[i].name << ' ' << p.last << ' ' << p.low << ' '
            << p.high << ' ' << p.seconds_above << ' ' << p.first_above;
        emit(row.str());
    }
    for (std::size_t start = 0; start < state.field.size(); start += block) {
        std::ostringstream row;
        row.imbue(std::locale::classic());
        row << std::setprecision(precision) << "block " << start;
        const auto stop = std::min(state.field.size(), start + block);
        for (std::size_t i = start; i < stop; ++i)
            row << ' ' << state.field[i];
        emit(row.str());
    }
    emit("csv " + render_csv(run));

    // The payload is made durable before the commit marker; a reader that
    // never sees the marker must treat every frame byte as unconfirmed.
    sink_->append(body.str());
    sink_->sync();
    std::ostringstream seal;
    seal.imbue(std::locale::classic());
    seal << "commit " << integrity.digest() << '\n';
    sink_->append(seal.str());
    sink_->sync();

    state_ = state;
    has_state_ = true;
    ++inspection_.committed_frames;
    inspection_.last_ordinal = frame.ordinal;
    inspection_.valid_bytes += static_cast<std::uintmax_t>(body.str().size()) +
                               static_cast<std::uintmax_t>(seal.str().size());
    inspection_.file_bytes = inspection_.valid_bytes;
}

void export_journal_csv(std::ostream& out, const std::filesystem::path& path, const Case& input) {
    std::ifstream file(path, std::ios::binary);
    if (!file) throw std::runtime_error("cannot open journal");
    write_header(out, input);
    ExportVisitor visitor(out);
    scan_stream(file, input, visitor);
    out.flush();
    if (!out) throw std::runtime_error("cannot complete CSV export");
}

JournalInspection inspect_journal(const std::filesystem::path& path, const Case& input) {
    std::ifstream file(path, std::ios::binary);
    if (!file) throw std::runtime_error("cannot open journal");
    CountVisitor visitor;
    const auto scanned = scan_stream(file, input, visitor);
    JournalInspection result;
    result.committed_frames = scanned.committed;
    result.last_ordinal = scanned.last_ordinal;
    result.valid_bytes = scanned.valid_bytes;
    std::error_code ignored;
    const auto disk = std::filesystem::file_size(path, ignored);
    result.file_bytes = ignored ? scanned.total_bytes : disk;
    return result;
}

} // namespace thermal
