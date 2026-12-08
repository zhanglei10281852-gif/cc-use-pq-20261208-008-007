#pragma once
#include <cstdint>
#include <iomanip>
#include <sstream>
#include <string>

namespace thermal::detail {

// FNV-1a style running digest shared by checkpoints and the durable journal.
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

} // namespace thermal::detail
