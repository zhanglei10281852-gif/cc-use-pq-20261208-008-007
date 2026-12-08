#pragma once
#include "thermal/types.hpp"
#include <cmath>
#include <stdexcept>

namespace thermal {

class Sum {
public:
    void add(double value) {
        const double updated = sum_ + value;
        if (std::abs(sum_) >= std::abs(value))
            carry_ += (sum_ - updated) + value;
        else
            carry_ += (value - updated) + sum_;
        sum_ = updated;
    }
    double get() const { return sum_ + carry_; }
private:
    double sum_ = 0;
    double carry_ = 0;
};

inline double dot(const Field& left, const Field& right) {
    if (left.size() != right.size()) throw std::logic_error("dot size mismatch");
    Sum result;
    for (std::size_t i = 0; i < left.size(); ++i)
        result.add(left[i] * right[i]);
    return result.get();
}

inline double norm(const Field& field) {
    return std::sqrt(dot(field, field));
}

inline void all_finite(const Field& field, const char* message) {
    for (double value : field)
        if (!std::isfinite(value)) throw std::runtime_error(message);
}

} // namespace thermal
