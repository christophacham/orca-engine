#ifndef SLIC3R_MD5_HPP
#define SLIC3R_MD5_HPP

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>

namespace Slic3r::MD5 {

using Digest = std::array<uint8_t, 16>;

// Minimal standalone RFC 1321 MD5 implementation (used for 3MF plate gcode checksums).
class Context {
public:
    Context();

    void        update(const void *data, size_t len);
    Digest      final();
    std::string final_hex_upper();
    std::string final_hex_lower();

private:
    void transform(const uint8_t block[64]);

    uint32_t m_state[4];
    uint64_t m_total_bytes = 0;
    uint8_t  m_buffer[64];
    size_t   m_buffer_len = 0;
};

Digest      digest(const void *data, size_t len);
std::string to_hex_upper(const Digest &d);
std::string to_hex_lower(const Digest &d);
std::string hex_upper(const void *data, size_t len);
std::string hex_lower(const void *data, size_t len);

} // namespace Slic3r::MD5

#endif // SLIC3R_MD5_HPP
