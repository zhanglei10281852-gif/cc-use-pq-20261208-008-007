#pragma once
#include "thermal/types.hpp"

namespace thermal {

struct Face {
    std::size_t cell;
    Edge edge;
    double loss;
    double drive;
};

struct Forcing {
    Field power;
    Field loss;
    std::vector<Face> faces;
    double injected_watts = 0;
};

class Mesh {
public:
    explicit Mesh(const Case& input);
    std::size_t size() const noexcept { return mass.size(); }
    std::size_t cell(std::size_t x, std::size_t y) const noexcept { return y * nx + x; }
    Rect bounds(std::size_t index) const;
    Forcing forcing(const Phase& phase) const;
    void loss(const Field& field, const Forcing& forcing, Field& result) const;
    double energy(const Field& field) const;
    std::array<double, 4> face_power(const Field& field, const Forcing& forcing) const;

    std::size_t nx, ny;
    double dx, dy, thickness;
    Field conductivity;
    Field mass;
    Field east;
    Field north;
    Field diagonal;
private:
    void assemble();
};

} // namespace thermal
