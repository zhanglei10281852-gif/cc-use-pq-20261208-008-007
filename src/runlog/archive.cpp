#include "thermal/run.hpp"
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>

namespace thermal {
namespace {

constexpr auto precision = std::numeric_limits<double>::max_digits10;
constexpr std::size_t block = 32;

class Integrity {
public:
    void line(const std::string& bytes) {
        for (unsigned char byte : bytes) mix(byte);
        mix('\n');
    }
    std::string digest() const {
        std::ostringstream out;
        out << std::hex << std::setw(16) << std::setfill('0') << sum_;
        return out.str();
    }
private:
    void mix(unsigned char byte) {
        sum_ ^= byte;
        sum_ *= 1099511628211ull;
    }
    std::uint64_t sum_ = 14695981039346656037ull;
};

class Writer {
public:
    explicit Writer(std::ostream& out) : out_(out) {}
    template<class Format>
    void row(Format format) {
        std::ostringstream line;
        line.imbue(std::locale::classic());
        line << std::setprecision(precision);
        format(line);
        const auto content = line.str();
        integrity_.line(content);
        out_ << content << '\n';
    }
    void seal() { out_ << "end " << integrity_.digest() << '\n'; }
private:
    std::ostream& out_;
    Integrity integrity_;
};

class Reader {
public:
    explicit Reader(std::istream& in) : in_(in) {}
    std::istringstream row(const char* expected) {
        const auto line = raw();
        integrity_.line(line);
        return parse(line, expected);
    }
    void verify() {
        auto footer = parse(raw(), "end");
        std::string digest;
        footer >> digest;
        tail(footer);
        if (digest != integrity_.digest())
            throw std::runtime_error("checkpoint checksum mismatch");
        if (in_.peek() != std::char_traits<char>::eof() || !in_.eof())
            throw std::runtime_error("unexpected data after checkpoint");
    }
    static void tail(std::istream& row) {
        if (row.fail()) throw std::runtime_error("invalid checkpoint field");
        std::string extra;
        if (row >> extra) throw std::runtime_error("extra data on checkpoint row");
    }
private:
    std::string raw() {
        std::string line;
        line.reserve(1024);
        for (;;) {
            const int byte = in_.get();
            if (byte == '\n') return line;
            if (byte == std::char_traits<char>::eof() || line.size() == 2048)
                throw std::runtime_error("checkpoint ended early or row exceeds limit");
            line += static_cast<char>(byte);
        }
    }
    static std::istringstream parse(const std::string& raw, const char* expected) {
        std::istringstream row(raw);
        row.imbue(std::locale::classic());
        std::string tag;
        if (!(row >> tag) || tag != expected)
            throw std::runtime_error(std::string("checkpoint expected ") + expected);
        return row;
    }
    std::istream& in_;
    Integrity integrity_;
};

class Stage {
public:
    explicit Stage(const std::filesystem::path& target) : location_(target) {
        location_ += ".stage";
        if (!std::filesystem::create_directory(location_))
            throw std::runtime_error("checkpoint staging path already exists");
    }
    std::filesystem::path file() const { return location_ / "payload"; }
    ~Stage() {
        std::error_code ignored;
        std::filesystem::remove(file(), ignored);
        std::filesystem::remove(location_, ignored);
    }
    Stage(const Stage&) = delete;
    Stage& operator=(const Stage&) = delete;
private:
    std::filesystem::path location_;
};

void write_state(std::ostream& out, const Run& run) {
    const auto& s = run.state();
    Writer writer(out);
    writer.row([&](auto& row) { row << "coldplate 1 " << case_key(run.config()); });
    writer.row([&](auto& row) {
        row << "at " << s.ordinal << ' ' << s.time << ' ' << s.field.size() << ' ' << s.probes.size();
    });
    writer.row([&](auto& row) {
        const auto& a = s.balance;
        row << "audit " << a.load << ' ' << a.stored << ' ' << a.signed_error
            << ' ' << a.largest_step_error << ' ' << a.worst_residual << ' ' << a.steps
            << ' ' << a.iterations << ' ' << a.max_iterations;
        for (double edge : a.edges) row << ' ' << edge;
    });
    for (std::size_t i = 0; i < s.probes.size(); ++i) {
        const auto p = s.probes[i];
        writer.row([&](auto& row) {
            row << "probe " << run.config().probes[i].name << ' ' << p.last << ' '
                << p.low << ' ' << p.high << ' ' << p.seconds_above << ' ' << p.first_above;
        });
    }
    for (std::size_t start = 0; start < s.field.size(); start += block) {
        writer.row([&](auto& row) {
            row << "block " << start;
            const auto stop = std::min(s.field.size(), start + block);
            for (std::size_t i = start; i < stop; ++i)
                row << ' ' << s.field[i];
        });
    }
    writer.seal();
}
} // namespace

void save_checkpoint(const std::filesystem::path& target, const Run& run) {
    Stage stage(target);
    {
        std::ofstream file(stage.file(), std::ios::binary | std::ios::trunc);
        if (!file) throw std::runtime_error("cannot open checkpoint staging file");
        write_state(file, run);
        file.close();
        if (!file) throw std::runtime_error("checkpoint write did not complete");
    }
    std::filesystem::rename(stage.file(), target);
}

State read_checkpoint(std::istream& in, const Case& input) {
    validate(input);
    Reader reader(in);
    auto header = reader.row("coldplate");
    unsigned version = 0;
    std::string key;
    header >> version >> key;
    Reader::tail(header);
    if (version != 1 || key != case_key(input))
        throw std::runtime_error("checkpoint version or case key differs");

    State state;
    std::size_t cells = 0, probes = 0;
    auto at = reader.row("at");
    at >> state.ordinal >> state.time >> cells >> probes;
    Reader::tail(at);
    if (cells != input.nx * input.ny || probes != input.probes.size())
        throw std::runtime_error("checkpoint dimensions differ");

    auto heat = reader.row("audit");
    auto& a = state.balance;
    heat >> a.load >> a.stored >> a.signed_error >> a.largest_step_error >>
            a.worst_residual >> a.steps >> a.iterations >> a.max_iterations;
    for (double& edge : a.edges) heat >> edge;
    Reader::tail(heat);

    state.probes.resize(probes);
    for (std::size_t i = 0; i < probes; ++i) {
        std::string label;
        auto& p = state.probes[i];
        auto row = reader.row("probe");
        row >> label >> p.last >> p.low >> p.high >> p.seconds_above >> p.first_above;
        Reader::tail(row);
        if (label != input.probes[i].name) throw std::runtime_error("checkpoint probe order differs");
    }

    state.field.resize(cells);
    for (std::size_t start = 0; start < cells; start += block) {
        auto row = reader.row("block");
        std::size_t offset = 0;
        row >> offset;
        if (offset != start) throw std::runtime_error("checkpoint cell ranges overlap or have a gap");
        for (std::size_t i = start; i < std::min(cells, start + block); ++i)
            row >> state.field[i];
        Reader::tail(row);
    }
    reader.verify();
    return state;
}

} // namespace thermal
