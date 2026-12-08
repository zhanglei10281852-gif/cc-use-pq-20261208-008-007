#include "thermal/mesh.hpp"
#include "thermal/numeric.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace thermal {
namespace {

double equivalent(double left, double right) {
    return 2. / (1. / left + 1. / right);
}

std::size_t index_of(double coordinate, double spacing, std::size_t count) {
    if (!std::isfinite(coordinate)) throw std::invalid_argument("nonfinite footprint coordinate");
    if (coordinate <= 0.) return 0;
    const double position = coordinate / spacing;
    if (position >= double(count)) return count - 1;
    return static_cast<std::size_t>(position);
}

Face face_at(Edge edge, std::size_t cell, double conductivity, double area,
             double half_spacing, Boundary setting) {
    Face face{cell, edge, 0., 0.};
    switch (setting.kind) {
        case BoundaryKind::insulated:
            break;
        case BoundaryKind::temperature:
            face.loss = area * conductivity / half_spacing;
            face.drive = face.loss * setting.value;
            break;
        case BoundaryKind::film:
            face.loss = area / (half_spacing / conductivity + 1. / setting.film_coefficient);
            face.drive = face.loss * setting.value;
            break;
        case BoundaryKind::flux:
            face.drive = setting.value * area;
            break;
    }
    if (!std::isfinite(face.loss) || !std::isfinite(face.drive))
        throw std::runtime_error("face forcing is not finite");
    return face;
}
} // namespace

Mesh::Mesh(const Case& input)
    : nx(input.nx), ny(input.ny), dx(0), dy(0), thickness(input.thickness) {
    validate(input);
    dx = input.width / double(nx);
    dy = input.height / double(ny);
    const double volume = dx * dy * thickness;
    const auto cells = nx * ny;
    conductivity.assign(cells, input.substrate.conductivity);
    mass.assign(cells, volume * input.substrate.volumetric_capacity);
    for (const auto& tile : input.tiles) {
        const auto& r = tile.region;
        for (std::size_t y = index_of(r.y0, dy, ny); y <= index_of(r.y1, dy, ny); ++y) {
            const double yc = (double(y) + 0.5) * dy;
            if (yc < r.y0 || yc >= r.y1) continue;
            for (std::size_t x = index_of(r.x0, dx, nx); x <= index_of(r.x1, dx, nx); ++x) {
                const double xc = (double(x) + 0.5) * dx;
                if (xc >= r.x0 && xc < r.x1) {
                    conductivity[cell(x, y)] = tile.material.conductivity;
                    mass[cell(x, y)] = volume * tile.material.volumetric_capacity;
                }
            }
        }
    }
    assemble();
}

void Mesh::assemble() {
    east.assign(size(), 0.);
    north.assign(size(), 0.);
    diagonal.assign(size(), 0.);
    const double x_scale = dy * thickness / dx;
    const double y_scale = dx * thickness / dy;
    for (std::size_t y = 0; y < ny; ++y) {
        for (std::size_t x = 0; x < nx; ++x) {
            const auto i = cell(x, y);
            const auto k = conductivity[i];
            if (x + 1 < nx) {
                east[i] = x_scale * equivalent(k, conductivity[i + 1]);
                diagonal[i] += east[i];
                diagonal[i + 1] += east[i];
            }
            if (y + 1 < ny) {
                north[i] = y_scale * equivalent(k, conductivity[i + nx]);
                diagonal[i] += north[i];
                diagonal[i + nx] += north[i];
            }
        }
    }
}

Rect Mesh::bounds(std::size_t index) const {
    if (index >= size()) throw std::out_of_range("cell index");
    const auto x = index % nx;
    const auto y = index / nx;
    return {double(x) * dx, double(y) * dy, double(x + 1) * dx, double(y + 1) * dy};
}

Forcing Mesh::forcing(const Phase& phase) const {
    Forcing result{Field(size()), Field(size()), {}, 0.};
    result.faces.reserve(2 * (nx + ny));
    const auto add_face = [&](Edge edge, std::size_t i, double face_area, double distance) {
        const auto setting = phase.boundaries[static_cast<std::size_t>(edge)];
        if (setting.kind == BoundaryKind::insulated) return;
        const Face face = face_at(edge, i, conductivity[i], face_area, distance, setting);
        result.faces.push_back(face);
        result.power[i] += face.drive;
        result.loss[i] += face.loss;
    };
    for (std::size_t y = 0; y < ny; ++y) {
        add_face(Edge::west, cell(0, y), dy * thickness, dx / 2.);
        add_face(Edge::east, cell(nx - 1, y), dy * thickness, dx / 2.);
    }
    for (std::size_t x = 0; x < nx; ++x) {
        add_face(Edge::south, cell(x, 0), dx * thickness, dy / 2.);
        add_face(Edge::north, cell(x, ny - 1), dx * thickness, dy / 2.);
    }
    Sum distributed;
    for (const auto& load : phase.loads) {
        const auto& r = load.region;
        if (!(r.x1 > r.x0 && r.y1 > r.y0 && r.x0 >= 0. && r.y0 >= 0. &&
              r.x1 <= dx * double(nx) * (1. + 4e-16) &&
              r.y1 <= dy * double(ny) * (1. + 4e-16) &&
              std::isfinite(load.watts) && load.watts >= 0.))
            throw std::invalid_argument("forcing rectangle or watts outside mesh");
        const double density = load.watts / ((r.x1 - r.x0) * (r.y1 - r.y0));
        for (std::size_t y = index_of(r.y0, dy, ny); y <= index_of(r.y1, dy, ny); ++y) {
            for (std::size_t x = index_of(r.x0, dx, nx); x <= index_of(r.x1, dx, nx); ++x) {
                const auto i = cell(x, y);
                const double share = density * overlap(bounds(i), r);
                distributed.add(share);
                result.power[i] += share;
            }
        }
    }
    all_finite(result.power, "phase forcing overflow");
    result.injected_watts = distributed.get();
    return result;
}

void Mesh::loss(const Field& field, const Forcing& forcing, Field& result) const {
    if (field.size() != size() || result.size() != size() || forcing.loss.size() != size())
        throw std::logic_error("loss field size mismatch");
    for (std::size_t i = 0; i < size(); ++i)
        result[i] = forcing.loss[i] * field[i];
    for (std::size_t i = 0; i < size(); ++i) {
        if (east[i] != 0.) {
            const double delta = east[i] * (field[i] - field[i + 1]);
            result[i] += delta;
            result[i + 1] -= delta;
        }
        if (north[i] != 0.) {
            const double delta = north[i] * (field[i] - field[i + nx]);
            result[i] += delta;
            result[i + nx] -= delta;
        }
    }
}

double Mesh::energy(const Field& field) const {
    return dot(mass, field);
}

std::array<double, 4> Mesh::face_power(const Field& field, const Forcing& forcing) const {
    if (field.size() != size()) throw std::logic_error("face field size mismatch");
    std::array<Sum, 4> edges{};
    for (const auto& face : forcing.faces)
        edges[static_cast<std::size_t>(face.edge)].add(face.drive - face.loss * field[face.cell]);
    std::array<double, 4> flows{};
    for (std::size_t i = 0; i < flows.size(); ++i)
        flows[i] = edges[i].get();
    return flows;
}

} // namespace thermal
