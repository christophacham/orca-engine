#include <catch2/catch_all.hpp>

#include "libslic3r/MD5.hpp"

#include <cstring>
#include <string>
#include <vector>

using namespace Slic3r;

TEST_CASE("MD5 matches RFC 1321 test vectors", "[MD5]")
{
    struct Vector {
        const char *input;
        const char *expected_lower;
        const char *expected_upper;
    };
    const Vector vectors[] = {
        {"", "d41d8cd98f00b204e9800998ecf8427e", "D41D8CD98F00B204E9800998ECF8427E"},
        {"a", "0cc175b9c0f1b6a831c399e269772661", "0CC175B9C0F1B6A831C399E269772661"},
        {"abc", "900150983cd24fb0d6963f7d28e17f72", "900150983CD24FB0D6963F7D28E17F72"},
        {"message digest", "f96b697d7cb7938d525a2f31aaf161d0", "F96B697D7CB7938D525A2F31AAF161D0"},
        {"abcdefghijklmnopqrstuvwxyz", "c3fcd3d76192e4007dfb496cca67e13b", "C3FCD3D76192E4007DFB496CCA67E13B"},
        {"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789", "d174ab98d277d9f5a5611c2c9f419d9f", "D174AB98D277D9F5A5611C2C9F419D9F"},
        {"12345678901234567890123456789012345678901234567890123456789012345678901234567890", "57edf4a22be3c955ac49da2e2107b67a", "57EDF4A22BE3C955AC49DA2E2107B67A"},
    };

    for (const Vector &v : vectors) {
        const size_t len = std::strlen(v.input);
        CHECK(MD5::hex_lower(v.input, len) == v.expected_lower);
        CHECK(MD5::hex_upper(v.input, len) == v.expected_upper);
        const MD5::Digest d = MD5::digest(v.input, len);
        CHECK(MD5::to_hex_lower(d) == v.expected_lower);
        CHECK(MD5::to_hex_upper(d) == v.expected_upper);
    }
}

TEST_CASE("MD5 streaming update matches one-shot digest across 64-byte block boundaries", "[MD5]")
{
    const size_t lengths[] = {0, 1, 55, 56, 63, 64, 65, 119, 120, 127, 128, 129, 257};
    for (const size_t len : lengths) {
        std::vector<uint8_t> data(len);
        for (size_t i = 0; i < len; ++i)
            data[i] = static_cast<uint8_t>((i * 31 + 17) & 0xff);

        const std::string expected_upper = MD5::hex_upper(data.data(), data.size());
        const std::string expected_lower = MD5::hex_lower(data.data(), data.size());

        // Feed byte-by-byte and in uneven chunks to exercise partial buffer carry-over.
        MD5::Context byte_ctx;
        for (size_t i = 0; i < len; ++i)
            byte_ctx.update(&data[i], 1);
        CHECK(byte_ctx.final_hex_upper() == expected_upper);

        MD5::Context chunk_ctx;
        size_t offset = 0;
        const size_t chunks[] = {7, 13, 64, 3, 57, 19};
        size_t ci = 0;
        while (offset < len) {
            const size_t step = std::min(chunks[ci++ % 6], len - offset);
            chunk_ctx.update(data.data() + offset, step);
            offset += step;
        }
        CHECK(chunk_ctx.final_hex_lower() == expected_lower);
    }
}
