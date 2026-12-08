#pragma once
#include "thermal/types.hpp"
#include <cmath>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

namespace testing {

inline void check(bool value, const std::string& description) {
    if (!value) throw std::runtime_error(description);
}

inline void near(double actual, double expect, double tolerance, const std::string& description) {
    if (std::isfinite(actual) && std::abs(actual - expect) <= tolerance) return;
    std::ostringstream message;
    message.precision(16);
    message << description << " expected " << expect << " got " << actual << " tol " << tolerance;
    throw std::runtime_error(message.str());
}

template<class Action>
void fails(Action action, const std::string& expected) {
    try {
        action();
    } catch (const std::exception& e) {
        if (std::string(e.what()).find(expected) != std::string::npos) return;
        throw std::runtime_error("wrong rejection: " + std::string(e.what()));
    }
    throw std::runtime_error("unexpected success: " + expected);
}

inline thermal::Case basic(std::size_t nx = 4, std::size_t ny = 4) {
    thermal::Case c;
    c.nx = nx;
    c.ny = ny;
    c.width = 2.;
    c.height = 2.;
    c.thickness = 1.;
    c.initial = 20.;
    c.substrate = {2., 1.};
    c.numerics = {.05, .2, .9, 1e-12, 500};
    c.phases.emplace_back();
    return c;
}

template<class Check>
int suite(Check run) {
    try {
        run();
        return 0;
    } catch (const std::exception& failure) {
        std::cerr << failure.what() << '\n';
        return 1;
    }
}
} // namespace testing
