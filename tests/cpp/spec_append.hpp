#ifndef TESTS_CPP_SPEC_APPEND_HPP
#define TESTS_CPP_SPEC_APPEND_HPP

// How the library of the spec-append target reads the fields append_spec.awk
// adds to dbarts_sampler_spec: the caller's forests at the caller's stride, as
// the records the build already takes several forests from.

#include <algorithm>  // min
#include <cstddef>    // size_t
#include <cstring>    // memcpy
#include <vector>

#include <dbarts/dbarts.h>

#include "bridge_core.hpp"
#include "sampler_build.hpp"

/// The extension of one creation, and what it points into.
struct AppendedForests {
  std::vector<bartcore_bridge::ForestRecord> records;
  bartcore_bridge::SpecExtension extension{};

  explicit AppendedForests(const dbarts_sampler_spec* given) {
    dbarts_sampler_spec spec;
    bartcore_bridge::readSizedStruct(
      &spec, sizeof spec, bartcore_bridge::firstSpecSize, given, "spec",
      "dbarts_sampler_spec", "DBARTS_SAMPLER_SPEC_INIT",
      "dbarts_sampler_create");
    if (spec.numForests == 0) return;
    if (spec.forestStride == 0)
      bartcore_bridge::refuse(DBARTS_INVALID_ARGUMENT,
                              "dbarts_sampler_create: spec.forestStride is 0");
    const unsigned char* elements =
      reinterpret_cast<const unsigned char*>(spec.forests);
    for (std::size_t f = 0; f < spec.numForests; ++f) {
      dbarts_forest_spec forest{};
      std::memcpy(&forest, elements + f * spec.forestStride,
                  std::min(spec.forestStride, sizeof forest));
      bartcore_bridge::ForestRecord& record = records.emplace_back();
      record.numTrees = forest.numTrees;
      record.base = forest.base;
      record.power = forest.power;
      record.sd = forest.sd;
      record.sdMultiple = forest.sdMultiple;
      record.updateAmplitude = forest.updateAmplitude;
      record.amplitudeDf = forest.amplitudeDf;
      record.columns = forest.columns;
      record.numColumns = forest.numColumns;
      record.kind = forest.kind;
      record.basis = forest.basis;
      record.numBasisColumns = forest.numBasisColumns;
    }
    extension.numForests = records.size();
    extension.forests = records.data();
  }
};

#endif  // TESTS_CPP_SPEC_APPEND_HPP
