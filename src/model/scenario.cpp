#include "thermal/types.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <istream>
#include <limits>
#include <locale>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string_view>

namespace thermal {
namespace {

void require(bool ok, const char* why) {
    if (!ok) throw std::runtime_error(why);
}

bool interval(double value, double minimum, double maximum) {
    return std::isfinite(value) && value >= minimum && value <= maximum;
}

bool is_label(const std::string& text) {
    const std::string_view legal = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_-";
    return !text.empty() && text.size() <= 40 && text.find_first_not_of(legal) == std::string::npos;
}

void material_ok(Material material) {
    require(interval(material.conductivity, 1e-6, 1e6), "conductivity outside allowed range");
    require(interval(material.volumetric_capacity, 1., 1e10), "volumetric capacity outside allowed range");
}

void region_ok(Rect region, const Case& input) {
    require(interval(region.x0, 0., input.width) && interval(region.x1, 0., input.width) &&
            interval(region.y0, 0., input.height) && interval(region.y1, 0., input.height) &&
            region.x1 - region.x0 >= 1e-10 && region.y1 - region.y0 >= 1e-10,
            "rectangle must have positive area inside the plate");
}

bool temp_ok(double t) {
    return interval(t, -273.15, 10000.);
}

Rect read_rect(std::istringstream& row) {
    Rect result{};
    require(bool(row >> result.x0 >> result.y0 >> result.x1 >> result.y1), "expected rectangle x0 y0 x1 y1");
    return result;
}

Edge edge_from(const std::string& raw) {
    for (Edge edge : {Edge::west, Edge::east, Edge::south, Edge::north})
        if (raw == name(edge)) return edge;
    throw std::runtime_error("expected west, east, south or north");
}

Boundary read_boundary(std::istringstream& row) {
    std::string kind;
    Boundary value;
    require(bool(row >> kind), "expected boundary kind");
    if (kind == "insulated") return value;
    if (kind == "temperature") value.kind = BoundaryKind::temperature;
    else if (kind == "film") value.kind = BoundaryKind::film;
    else if (kind == "flux") value.kind = BoundaryKind::flux;
    else throw std::runtime_error("unknown boundary kind " + kind);
    require(bool(row >> value.value), "expected boundary temperature or incoming flux");
    if (value.kind == BoundaryKind::film)
        require(bool(row >> value.film_coefficient), "expected film coefficient");
    return value;
}

void print_rect(std::ostream& out, Rect r) {
    out << r.x0 << ' ' << r.y0 << ' ' << r.x1 << ' ' << r.y1;
}

struct CaseReader {
    Case output;
    std::set<std::string> singleton;
    std::array<bool, 4> has_side{};
    std::size_t line = 0;

    Phase& active() {
        require(!output.phases.empty(), "side/load requires a phase");
        return output.phases.back();
    }

    void global(const std::string& tag) {
        require(output.phases.empty(), "plate settings must precede phases");
        require(singleton.insert(tag).second, "duplicate plate setting");
    }

    void read(std::istringstream& row, const std::string& tag) {
        if (tag == "grid") {
            global(tag);
            require(bool(row >> output.nx >> output.ny >> output.width >> output.height >>
                         output.thickness), "expected nx ny width height thickness");
        } else if (tag == "initial") {
            global(tag);
            require(bool(row >> output.initial), "expected initial temperature");
        } else if (tag == "substrate") {
            global(tag);
            require(bool(row >> output.substrate.conductivity >> output.substrate.volumetric_capacity),
                    "expected substrate conductivity and volumetric capacity");
        } else if (tag == "clock") {
            global(tag);
            auto& n = output.numerics;
            require(bool(row >> n.step >> n.output >> n.end >> n.relative_tolerance >> n.iterations),
                    "expected step, output interval, end time, relative tolerance, iteration limit");
        } else if (tag == "tile") {
            require(output.phases.empty(), "tiles must precede phases");
            Tile tile{read_rect(row), {}};
            require(bool(row >> tile.material.conductivity >> tile.material.volumetric_capacity),
                    "expected tile conductivity and volumetric capacity");
            output.tiles.push_back(tile);
        } else if (tag == "probe") {
            require(output.phases.empty(), "probes must precede phases");
            Probe probe{};
            require(bool(row >> probe.name), "expected probe name");
            probe.region = read_rect(row);
            require(bool(row >> probe.ceiling), "expected probe ceiling");
            output.probes.push_back(probe);
        } else if (tag == "phase") {
            Phase phase{};
            require(bool(row >> phase.start), "expected phase start time");
            output.phases.push_back(std::move(phase));
            has_side.fill(false);
        } else if (tag == "side") {
            std::string word;
            require(bool(row >> word), "expected boundary side");
            const auto side = static_cast<std::size_t>(edge_from(word));
            auto& phase = active();
            require(!has_side[side], "duplicate side in phase");
            phase.boundaries[side] = read_boundary(row);
            has_side[side] = true;
        } else if (tag == "load") {
            Load load{};
            require(bool(row >> load.name), "expected load name");
            load.region = read_rect(row);
            require(bool(row >> load.watts), "expected load watts");
            active().loads.push_back(std::move(load));
        } else {
            throw std::runtime_error("unknown directive " + tag);
        }
        std::string leftover;
        require(!(row >> leftover), "unexpected tokens at the end of the line");
    }
};
} // namespace

double overlap(Rect a, Rect b) {
    const double dx = std::min(a.x1, b.x1) - std::max(a.x0, b.x0);
    const double dy = std::min(a.y1, b.y1) - std::max(a.y0, b.y0);
    return std::max(0., dx) * std::max(0., dy);
}

const char* name(Edge edge) {
    switch (edge) {
        case Edge::west: return "west";
        case Edge::east: return "east";
        case Edge::south: return "south";
        case Edge::north: return "north";
    }
    throw std::invalid_argument("invalid edge");
}

const char* name(BoundaryKind kind) {
    switch (kind) {
        case BoundaryKind::insulated: return "insulated";
        case BoundaryKind::temperature: return "temperature";
        case BoundaryKind::film: return "film";
        case BoundaryKind::flux: return "flux";
    }
    throw std::invalid_argument("invalid boundary kind");
}

void validate(const Case& input) {
    require(input.nx >= 2 && input.ny >= 2 && input.nx <= max_cells / input.ny, "grid size outside supported range");
    require(interval(input.width, 1e-4, 1e3) && interval(input.height, 1e-4, 1e3) &&
            interval(input.thickness, 1e-6, 1e2), "plate dimensions outside supported range");
    require(temp_ok(input.initial), "invalid initial temperature");
    material_ok(input.substrate);
    const auto& n = input.numerics;
    require(interval(n.step, 1e-8, 1e7) && interval(n.output, 1e-8, 1e7) &&
            interval(n.end, 1e-8, 1e7), "clock intervals outside supported range");
    require(n.end / std::min(n.step, n.output) <= max_steps / 2, "requested clock exceeds step budget");
    require(interval(n.relative_tolerance, 1e-14, 1e-3) && n.iterations >= 1 && n.iterations <= 20000,
            "invalid linear solver tolerance or iteration limit");
    require(input.tiles.size() <= 256 && input.probes.size() <= 128 && input.phases.size() <= 4096,
            "case exceeds supported counts");
    require(!input.phases.empty() && input.phases.front().start == 0., "first phase must start at zero");
    for (const auto& tile : input.tiles) {
        region_ok(tile.region, input);
        material_ok(tile.material);
    }
    std::set<std::string> labels;
    for (const auto& probe : input.probes) {
        region_ok(probe.region, input);
        require(is_label(probe.name) && labels.insert(probe.name).second, "invalid or duplicate probe name");
        require(temp_ok(probe.ceiling), "invalid probe ceiling");
    }
    double previous = -1.;
    for (const auto& phase : input.phases) {
        require(std::isfinite(phase.start) && phase.start > previous && phase.start < n.end,
                "phase times must be strictly increasing before end");
        previous = phase.start;
        require(phase.loads.size() <= 256, "too many loads in one phase");
        labels.clear();
        for (const auto& load : phase.loads) {
            region_ok(load.region, input);
            require(is_label(load.name) && labels.insert(load.name).second, "invalid or duplicate load name");
            require(interval(load.watts, 0., 1e9), "load power outside supported range");
        }
        for (Boundary boundary : phase.boundaries) {
            switch (boundary.kind) {
                case BoundaryKind::insulated: break;
                case BoundaryKind::temperature:
                    require(temp_ok(boundary.value), "invalid ambient temperature");
                    break;
                case BoundaryKind::film:
                    require(temp_ok(boundary.value) && interval(boundary.film_coefficient, 1e-6, 1e8),
                            "invalid ambient temperature or film coefficient");
                    break;
                case BoundaryKind::flux:
                    require(interval(boundary.value, -1e9, 1e9), "boundary flux outside supported range");
                    break;
                default: throw std::runtime_error("invalid boundary kind");
            }
        }
    }
}

Case read_case(std::istream& stream) {
    CaseReader parser;
    std::string line;
    while (std::getline(stream, line)) {
        ++parser.line;
        if (line.size() > 4096 || parser.line > 100000)
            throw std::runtime_error("case exceeds input size limits");
        const auto comment = line.find('#');
        std::istringstream row(line.substr(0, comment));
        row.imbue(std::locale::classic());
        std::string tag;
        if (!(row >> tag)) continue;
        try {
            parser.read(row, tag);
        } catch (const std::exception& error) {
            throw std::runtime_error("case line " + std::to_string(parser.line) + ": " + error.what());
        }
    }
    require(stream.eof(), "failed to read case");
    require(parser.singleton.size() == 4, "case needs grid, initial, substrate and clock");
    validate(parser.output);
    return parser.output;
}

void write_case(std::ostream& out, const Case& c) {
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
    out << "grid " << c.nx << ' ' << c.ny << ' ' << c.width << ' ' << c.height << ' ' << c.thickness << '\n';
    out << "initial " << c.initial << '\n';
    out << "substrate " << c.substrate.conductivity << ' ' << c.substrate.volumetric_capacity << '\n';
    const auto& n = c.numerics;
    out << "clock " << n.step << ' ' << n.output << ' ' << n.end << ' ' << n.relative_tolerance << ' ' << n.iterations << '\n';
    for (const auto& tile : c.tiles) {
        out << "tile ";
        print_rect(out, tile.region);
        out << ' ' << tile.material.conductivity << ' ' << tile.material.volumetric_capacity << '\n';
    }
    for (const auto& probe : c.probes) {
        out << "probe " << probe.name << ' ';
        print_rect(out, probe.region);
        out << ' ' << probe.ceiling << '\n';
    }
    for (const auto& phase : c.phases) {
        out << "phase " << phase.start << '\n';
        for (Edge edge : {Edge::west, Edge::east, Edge::south, Edge::north}) {
            const auto b = phase.boundaries[static_cast<std::size_t>(edge)];
            out << "side " << name(edge) << ' ' << name(b.kind);
            if (b.kind != BoundaryKind::insulated) out << ' ' << b.value;
            if (b.kind == BoundaryKind::film) out << ' ' << b.film_coefficient;
            out << '\n';
        }
        for (const auto& load : phase.loads) {
            out << "load " << load.name << ' ';
            print_rect(out, load.region);
            out << ' ' << load.watts << '\n';
        }
    }
}

std::string case_key(const Case& input) {
    std::ostringstream contents;
    contents.imbue(std::locale::classic());
    write_case(contents, input);
    std::uint64_t hash = 14695981039346656037ull;
    for (unsigned char byte : contents.str()) {
        hash ^= byte;
        hash *= 1099511628211ull;
    }
    std::ostringstream result;
    result << std::hex << std::setfill('0') << std::setw(16) << hash;
    return result.str();
}

} // namespace thermal
