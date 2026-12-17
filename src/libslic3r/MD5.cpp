#include "MD5.hpp"

#include <cstring>

namespace Slic3r::MD5 {

namespace {

constexpr uint32_t kShifts[64] = {
    7, 12, 17, 22, 7, 12, 17, 22, 7, 12, 17, 22, 7, 12, 17, 22,
    5,  9, 14, 20, 5,  9, 14, 20, 5,  9, 14, 20, 5,  9, 14, 20,
    4, 11, 16, 23, 4, 11, 16, 23, 4, 11, 16, 23, 4, 11, 16, 23,
    6, 10, 15, 21, 6, 10, 15, 21, 6, 10, 15, 21, 6, 10, 15, 21
};

constexpr uint32_t kTable[64] = {
    0xd76aa478u, 0xe8c7b756u, 0x242070dbu, 0xc1bdceeeu,
    0xf57c0fafu, 0x4787c62au, 0xa8304613u, 0xfd469501u,
    0x698098d8u, 0x8b44f7afu, 0xffff5bb1u, 0x895cd7beu,
    0x6b901122u, 0xfd987193u, 0xa679438eu, 0x49b40821u,
    0xf61e2562u, 0xc040b340u, 0x265e5a51u, 0xe9b6c7aau,
    0xd62f105du, 0x02441453u, 0xd8a1e681u, 0xe7d3fbc8u,
    0x21e1cde6u, 0xc33707d6u, 0xf4d50d87u, 0x455a14edu,
    0xa9e3e905u, 0xfcefa3f8u, 0x676f02d9u, 0x8d2a4c8au,
    0xfffa3942u, 0x8771f681u, 0x6d9d6122u, 0xfde5380cu,
    0xa4beea44u, 0x4bdecfa9u, 0xf6bb4b60u, 0xbebfbc70u,
    0x289b7ec6u, 0xeaa127fau, 0xd4ef3085u, 0x04881d05u,
    0xd9d4d039u, 0xe6db99e5u, 0x1fa27cf8u, 0xc4ac5665u,
    0xf4292244u, 0x432aff97u, 0xab9423a7u, 0xfc93a039u,
    0x655b59c3u, 0x8f0ccc92u, 0xffeff47du, 0x85845dd1u,
    0x6fa87e4fu, 0xfe2ce6e0u, 0xa3014314u, 0x4e0811a1u,
    0xf7537e82u, 0xbd3af235u, 0x2ad7d2bbu, 0xeb86d391u
};

inline uint32_t rotl32(uint32_t x, uint32_t n)
{
    return (x << n) | (x >> (32u - n));
}

inline uint32_t load_le32(const uint8_t *p)
{
    return uint32_t(p[0])
         | (uint32_t(p[1]) << 8u)
         | (uint32_t(p[2]) << 16u)
         | (uint32_t(p[3]) << 24u);
}

inline void store_le32(uint8_t *p, uint32_t v)
{
    p[0] = uint8_t(v & 0xffu);
    p[1] = uint8_t((v >> 8u) & 0xffu);
    p[2] = uint8_t((v >> 16u) & 0xffu);
    p[3] = uint8_t((v >> 24u) & 0xffu);
}

std::string format_hex(const Digest &d, const char *digits)
{
    std::string out(32, '\0');
    for (size_t i = 0; i < 16; ++i) {
        out[i * 2]     = digits[(d[i] >> 4u) & 0x0fu];
        out[i * 2 + 1] = digits[d[i] & 0x0fu];
    }
    return out;
}

} // namespace

Context::Context()
{
    m_state[0] = 0x67452301u;
    m_state[1] = 0xefcdab89u;
    m_state[2] = 0x98badcfeu;
    m_state[3] = 0x10325476u;
}

void Context::transform(const uint8_t block[64])
{
    uint32_t M[16];
    for (size_t i = 0; i < 16; ++i)
        M[i] = load_le32(block + i * 4);

    uint32_t a = m_state[0];
    uint32_t b = m_state[1];
    uint32_t c = m_state[2];
    uint32_t d = m_state[3];

    for (uint32_t i = 0; i < 64; ++i) {
        uint32_t f = 0;
        uint32_t g = 0;
        if (i < 16) {
            f = (b & c) | ((~b) & d);
            g = i;
        } else if (i < 32) {
            f = (d & b) | ((~d) & c);
            g = (5u * i + 1u) % 16u;
        } else if (i < 48) {
            f = b ^ c ^ d;
            g = (3u * i + 5u) % 16u;
        } else {
            f = c ^ (b | (~d));
            g = (7u * i) % 16u;
        }

        const uint32_t next_b = b + rotl32(a + f + kTable[i] + M[g], kShifts[i]);
        a = d;
        d = c;
        c = b;
        b = next_b;
    }

    m_state[0] += a;
    m_state[1] += b;
    m_state[2] += c;
    m_state[3] += d;
}

void Context::update(const void *data, size_t len)
{
    if (len == 0)
        return;

    const auto *bytes = static_cast<const uint8_t *>(data);
    m_total_bytes += uint64_t(len);

    if (m_buffer_len > 0) {
        const size_t need = 64 - m_buffer_len;
        if (len < need) {
            std::memcpy(m_buffer + m_buffer_len, bytes, len);
            m_buffer_len += len;
            return;
        }
        std::memcpy(m_buffer + m_buffer_len, bytes, need);
        transform(m_buffer);
        bytes += need;
        len -= need;
        m_buffer_len = 0;
    }

    while (len >= 64) {
        transform(bytes);
        bytes += 64;
        len -= 64;
    }

    if (len > 0) {
        std::memcpy(m_buffer, bytes, len);
        m_buffer_len = len;
    }
}

Digest Context::final()
{
    const uint64_t total_bits = m_total_bytes * 8u;
    uint8_t pad[64] = {};
    pad[0] = 0x80u;
    const size_t pad_len = (m_buffer_len < 56) ? (56 - m_buffer_len) : (120 - m_buffer_len);
    update(pad, pad_len);

    uint8_t len_bytes[8];
    store_le32(len_bytes,     uint32_t(total_bits & 0xffffffffu));
    store_le32(len_bytes + 4, uint32_t((total_bits >> 32u) & 0xffffffffu));
    update(len_bytes, 8);

    Digest out;
    for (size_t i = 0; i < 4; ++i)
        store_le32(out.data() + i * 4, m_state[i]);
    return out;
}

std::string Context::final_hex_upper()
{
    return to_hex_upper(final());
}

std::string Context::final_hex_lower()
{
    return to_hex_lower(final());
}

Digest digest(const void *data, size_t len)
{
    Context ctx;
    ctx.update(data, len);
    return ctx.final();
}

std::string to_hex_upper(const Digest &d)
{
    static constexpr char kHexUpper[] = "0123456789ABCDEF";
    return format_hex(d, kHexUpper);
}

std::string to_hex_lower(const Digest &d)
{
    static constexpr char kHexLower[] = "0123456789abcdef";
    return format_hex(d, kHexLower);
}

std::string hex_upper(const void *data, size_t len)
{
    return to_hex_upper(digest(data, len));
}

std::string hex_lower(const void *data, size_t len)
{
    return to_hex_lower(digest(data, len));
}

} // namespace Slic3r::MD5
