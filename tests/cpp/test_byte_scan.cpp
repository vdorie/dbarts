// misc_findBytes, which takes 16 bytes at a time where the processor can,
// against the loop that asks each byte: every length to 64 from every offset
// into an aligned block, over the bytes at the ends of their range, a few
// wanted and all of them.

#include "common.hpp"

#include <random>

#include <misc/byteScan.h>

namespace {

struct Wanted {
  const char* name;
  std::vector<std::uint8_t> bytes;
};

std::vector<Wanted> wantedSets() {
  std::vector<std::uint8_t> every;
  for (int b = 255; b >= 0; --b) every.push_back(static_cast<std::uint8_t>(b));
  return {{"0", {0}},
          {"255", {255}},
          {"0 and 255", {255, 0}},
          {"two in the middle", {127, 128}},
          {"five", {0, 3, 128, 254, 255}},
          {"every byte", every}};
}

/// Bytes a \p share of which are wanted, the rest being any at all.
std::vector<std::uint8_t> drawBytes(std::mt19937& gen, std::size_t length,
                                    const std::vector<std::uint8_t>& wanted,
                                    double share) {
  std::vector<std::uint8_t> bytes(length);
  for (std::uint8_t& byte : bytes)
    byte = std::uniform_real_distribution<>()(gen) < share
      ? wanted[gen() % wanted.size()]
      : static_cast<std::uint8_t>(gen() % 256);
  return bytes;
}

bool agreesWithPlainLoop(const std::uint8_t* bytes, std::size_t length,
                         const std::vector<std::uint8_t>& wanted,
                         index_t first) {
  std::vector<index_t> expected;
  for (std::size_t i = 0; i < length; ++i)
    if (std::find(wanted.begin(), wanted.end(), bytes[i]) != wanted.end())
      expected.push_back(first + static_cast<index_t>(i));

  constexpr index_t untouched = 0xdeadbeef;
  const std::size_t room = expected.size() + MISC_FIND_BYTES_SLACK;
  std::vector<index_t> places(room + 8, untouched);
  const std::size_t numFound = misc_findBytes(
    bytes, length, wanted.data(), wanted.size(), first, places.data());
  return numFound == expected.size() &&
         std::equal(expected.begin(), expected.end(), places.begin()) &&
         std::all_of(places.begin() + static_cast<std::ptrdiff_t>(room),
                     places.end(),
                     [](index_t place) { return place == untouched; });
}

}  // namespace

void runByteScanTests() {
  std::mt19937 gen(16);
  for (const Wanted& wanted : wantedSets()) {
    bool same = true;
    for (std::size_t length = 0; length <= 64; ++length)
      for (std::size_t offset = 0; offset < 16; ++offset)
        for (double share : {0.0, 0.5, 1.0}) {
          // no room behind the last byte, so that a read past it is one past
          // the allocation
          const std::vector<std::uint8_t> bytes =
            drawBytes(gen, offset + length, wanted.bytes, share);
          same = same && agreesWithPlainLoop(bytes.data() + offset, length,
                                             wanted.bytes, 1000 * offset + 7);
        }
    const std::string what = "misc_findBytes, " + std::string(wanted.name) +
                             " wanted: the places the plain loop finds";
    check(same, what.c_str());
  }

  // each pattern of 16 bytes at once, a table entry a half
  const std::vector<std::uint8_t> one{9};
  bool same = true;
  for (unsigned pattern = 0; pattern < 0x10000u; ++pattern) {
    std::uint8_t bytes[16];
    for (unsigned k = 0; k < 16; ++k)
      bytes[k] = (pattern >> k & 1u) != 0 ? 9 : 8;
    same = same && agreesWithPlainLoop(bytes, 16, one, pattern);
  }
  check(same, "misc_findBytes: every pattern of 16 bytes");
}
