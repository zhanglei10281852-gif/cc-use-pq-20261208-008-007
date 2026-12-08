#include "thermal/inspection.hpp"
#include "thermal/journal.hpp"
#include "thermal/run.hpp"
#include <charconv>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <locale>
#include <optional>
#include <stdexcept>
#include <string_view>
#include <system_error>
#ifdef __linux__
#include <sys/resource.h>
#endif

namespace {

namespace fs = std::filesystem;

constexpr std::string_view usage =
    "Usage: coldplate inspect CASE\n"
    "       coldplate verify CASE CHECKPOINT\n"
    "       coldplate export CASE JOURNAL [CSV|-]\n"
    "       coldplate run CASE [--csv PATH] [--field PATH] [--checkpoint PATH]\n"
    "                           [--resume PATH] [--journal PATH] [--frames COUNT]\n";

struct Outputs {
    fs::path csv, field, checkpoint, resume, journal;
    std::optional<std::size_t> frames;
};

std::size_t report_count(std::string_view value) {
    std::size_t number = 0;
    const auto read = std::from_chars(value.data(), value.data() + value.size(), number);
    if (read.ec != std::errc{} || read.ptr != value.data() + value.size() || number > thermal::max_steps)
        throw std::invalid_argument("invalid report limit");
    return number;
}

Outputs options(int argc, char** argv) {
    Outputs result;
    for (int i = 3; i < argc; i += 2) {
        const std::string_view flag = argv[i];
        if (i + 1 == argc || std::string_view(argv[i + 1]).empty())
            throw std::invalid_argument("missing value for " + std::string(flag));
        if (flag == "--frames") {
            if (result.frames) throw std::invalid_argument("repeated report limit");
            result.frames = report_count(argv[i + 1]);
            continue;
        }
        fs::path* target = nullptr;
        if (flag == "--csv") target = &result.csv;
        else if (flag == "--field") target = &result.field;
        else if (flag == "--checkpoint") target = &result.checkpoint;
        else if (flag == "--resume") target = &result.resume;
        else if (flag == "--journal") target = &result.journal;
        else throw std::invalid_argument("unknown option " + std::string(flag));
        if (!target->empty()) throw std::invalid_argument("repeated option " + std::string(flag));
        *target = fs::path(argv[i + 1]);
    }
    return result;
}

bool same_file(const fs::path& a, const fs::path& b) {
    if (a.empty() || b.empty()) return false;
    if (fs::weakly_canonical(fs::absolute(a)) == fs::weakly_canonical(fs::absolute(b))) return true;
    return fs::exists(a) && fs::exists(b) && fs::equivalent(a, b);
}

void check_paths(const fs::path& input, const Outputs& out) {
    if (!out.journal.empty()) {
        // The journal is itself the durable report and the recovery state:
        // the legacy independent outputs would split one identity across files.
        if (!out.csv.empty() || !out.checkpoint.empty() || !out.resume.empty())
            throw std::invalid_argument("--journal manages reports and recovery on its own");
        if (same_file(input, out.journal)) throw std::invalid_argument("journal aliases case file");
        if (same_file(out.field, out.journal))
            throw std::invalid_argument("field output aliases journal");
    }
    const fs::path sinks[] = {out.csv, out.field, out.checkpoint};
    for (std::size_t first = 0; first < std::size(sinks); ++first) {
        if (same_file(input, sinks[first])) throw std::invalid_argument("output aliases case file");
        if (first < 2 && same_file(out.resume, sinks[first]))
            throw std::invalid_argument("CSV output aliases resume file");
        for (std::size_t second = first + 1; second < std::size(sinks); ++second)
            if (same_file(sinks[first], sinks[second]))
                throw std::invalid_argument("two outputs refer to the same file");
    }
}

thermal::Case load(const fs::path& path) {
    std::ifstream source(path);
    if (!source) throw std::runtime_error("cannot open case " + path.string());
    return thermal::read_case(source);
}

void restore(thermal::Run& run, const fs::path& path) {
    std::ifstream source(path, std::ios::binary);
    if (!source) throw std::runtime_error("cannot open checkpoint " + path.string());
    run.resume(thermal::read_checkpoint(source, run.config()));
}

void summarize(const thermal::Run& run) {
    const auto f = run.frame();
    std::cerr << "case " << thermal::case_key(run.config()) << " frame " << f.ordinal
              << " second " << f.time << " phase " << f.stage << " hot_c " << f.extrema.high
              << " load_j " << run.state().balance.load << " field_balance_j " << f.recomputed_balance;
#ifdef __linux__
    rusage info{};
    if (getrusage(RUSAGE_SELF, &info) == 0)
        std::cerr << " peak_rss_kib " << info.ru_maxrss;
#endif
    std::cerr << '\n';
}

void check_output(std::ofstream& file, const char* message) {
    file.close();
    if (!file) throw std::runtime_error(message);
}

void run_simulation(const fs::path& input, const Outputs& settings) {
    check_paths(input, settings);
    thermal::Run run(load(input));

    if (!settings.journal.empty()) {
        thermal::DurableJournal journal(settings.journal, run.config());
        const bool fresh = !journal.has_state();
        if (!fresh) run.resume(journal.committed());
        if (fresh && !run.done()) journal.publish(run); // frame 0 of a new identity
        const auto limit = settings.frames.value_or(thermal::max_steps);
        for (std::size_t emitted = 0; emitted < limit && !run.done(); ++emitted) {
            run.next();
            journal.publish(run);
        }
        if (!settings.field.empty()) {
            std::ofstream field(settings.field);
            if (!field) throw std::runtime_error("cannot open field output");
            thermal::write_field(field, run);
            check_output(field, "cannot close field output");
        }
        summarize(run);
        return;
    }

    if (!settings.resume.empty()) restore(run, settings.resume);

    std::ofstream output;
    std::ostream* stream = &std::cout;
    if (!settings.csv.empty()) {
        output.open(settings.csv);
        if (!output) throw std::runtime_error("cannot open CSV output");
        stream = &output;
    }
    thermal::write_header(*stream, run.config());
    if (settings.resume.empty())
        thermal::write_frame(*stream, run.frame(), run.state());
    const auto limit = settings.frames.value_or(thermal::max_steps);
    for (std::size_t emitted = 0; emitted < limit && !run.done(); ++emitted) {
        const auto frame = run.next();
        thermal::write_frame(*stream, frame, run.state());
    }
    stream->flush();
    if (!*stream) throw std::runtime_error("cannot complete CSV output");
    if (output.is_open()) check_output(output, "cannot close CSV output");
    if (!settings.field.empty()) {
        std::ofstream field(settings.field);
        if (!field) throw std::runtime_error("cannot open field output");
        thermal::write_field(field, run);
        check_output(field, "cannot close field output");
    }
    if (!settings.checkpoint.empty()) thermal::save_checkpoint(settings.checkpoint, run);
    summarize(run);
}
} // namespace

int main(int argc, char** argv) {
    std::locale::global(std::locale::classic());
    if (argc == 2 && std::string_view(argv[1]) == "--help") {
        std::cout << usage;
        return 0;
    }
    if (argc < 3) {
        std::cerr << usage;
        return 2;
    }
    try {
        const std::string_view action = argv[1];
        const fs::path input = argv[2];
        if (action == "inspect" && argc == 3) {
            const auto scenario = load(input);
            thermal::write_plan(std::cout, scenario, thermal::inspect(scenario));
        } else if (action == "verify" && argc == 4) {
            thermal::Run run(load(input));
            restore(run, argv[3]);
            summarize(run);
        } else if (action == "export" && (argc == 4 || argc == 5)) {
            const auto scenario = load(input);
            if (argc == 4 || std::string_view(argv[4]) == "-") {
                thermal::export_journal_csv(std::cout, argv[3], scenario);
            } else {
                std::ofstream csv(argv[4], std::ios::binary | std::ios::trunc);
                if (!csv) throw std::runtime_error("cannot open CSV export output");
                thermal::export_journal_csv(csv, argv[3], scenario);
                csv.close();
                if (!csv) throw std::runtime_error("cannot close CSV export output");
            }
        } else if (action == "run") {
            run_simulation(input, options(argc, argv));
        } else {
            throw std::invalid_argument("unrecognized command or argument count");
        }
        return 0;
    } catch (const std::exception& failure) {
        std::cerr << "coldplate: " << failure.what() << '\n';
        return 1;
    }
}
