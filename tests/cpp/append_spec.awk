# Makes dbarts.h, C_interface.cpp or bridge_core.cpp as a later release's would
# be that lets C describe several forests: fields appended to
# dbarts_sampler_spec, dbarts_sampler_info and dbarts_forest_info, and what
# reads and writes them.
# The spec-append target compiles its library from the three. Every line changed
# is found by its text, and the run fails where one is not there once.

function changed(which) { ++count[which]; ++changes }

# --- dbarts.h ---
/^typedef struct dbarts_sampler_spec_t \{$/ {
  print "typedef struct dbarts_forest_spec_t {"
  print "  size_t numTrees;"
  print "  double base, power;"
  print "  double sd, sdMultiple;"
  print "  int updateAmplitude;"
  print "  double amplitudeDf;"
  print "  const size_t* columns;"
  print "  size_t numColumns;"
  print "  int kind;"
  print "  const double* basis;"
  print "  size_t numBasisColumns;"
  print "} dbarts_forest_spec;"
  print ""
  changed("forest_spec")
}
/^\} dbarts_sampler_spec;$/ {
  print "  size_t numForests;"
  print "  size_t forestStride;"
  print "  const dbarts_forest_spec* forests;"
  changed("spec")
}
/^\} dbarts_forest_info;$/ {
  print "  size_t testForestIndex;"
  changed("forest_info")
}
/^\} dbarts_sampler_info;$/ {
  print "  size_t testNumChains;"
  changed("info")
}

# --- C_interface.cpp ---
/^#include "bridge_core.hpp"$/ && FILENAME ~ /C_interface/ {
  print "#include \"spec_append.hpp\""
  changed("include")
}
/^  W\(predictParallelCutoff\) V\(sparseDensityThreshold\)$/ {
  print $0 " \\"
  print "  W(numForests) W(forestStride) W(forests)"
  changed("spec_fields")
  next
}
/^#define DBARTS_FOREST_INFO_FIELDS\(X\) X\(numTrees\)$/ {
  print $0 " X(testForestIndex)"
  changed("forest_info_fields")
  next
}
/^  V\(usesVarianceForest\) V\(usesStudentResidual\)$/ {
  print $0 " W(testNumChains)"
  changed("info_fields")
  next
}
# the append moves the token, which the header's own number must not match
/^static_assert\(dbarts_apiToken\(\) == DBARTS_C_API_HASH,$/ {
  sub(/==/, "!=")
  changed("token")
}
/spec, bartcore_bridge::SpecExtension\{\}, "dbarts_sampler_create"\);$/ {
  sub(/bartcore_bridge::SpecExtension\{\}/, "AppendedForests(spec).extension")
  changed("create")
}

# --- bridge_core.cpp ---
# the second joined by a comma, being all of a loop's body
/^  forests\.resize\(shape\.numForests\);$/ {
  print "  info.testNumChains = shape.numChains;"
  changed("info_facts")
}
/^    forests\[f\]\.numTrees = sampler\.numTreesInForest\(f\);$/ {
  print "    forests[f].testForestIndex = f + 1,"
  changed("facts")
}

{ print }

END {
  if (FILENAME ~ /dbarts\.h$/) expected = "forest_spec spec forest_info info"
  else if (FILENAME ~ /C_interface\.cpp$/)
    expected = "include spec_fields info_fields forest_info_fields token create"
  else expected = "info_facts facts"
  wanted = split(expected, names, " ")
  for (i = 1; i <= wanted; ++i)
    if (count[names[i]] != 1) {
      print "append_spec.awk: " FILENAME " has " (count[names[i]] + 0) \
        " places for '" names[i] "', not 1" > "/dev/stderr"
      exit 1
    }
  if (changes != wanted) exit 1
}
