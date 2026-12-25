#ifndef TESTS_CPP_ROWSCRATCH_HPP
#define TESTS_CPP_ROWSCRATCH_HPP

// What a tree built outside a sampler borrows, for the files that take the data
// and tree layers alone as well as those that take common.hpp.

#include <bartcore/rowtest.hpp>

/// Room for trees over \p numRows rows to move them in: one RowScratch, lent to
/// every tree a test builds.
inline bartcore::RowScratch& rowScratch(std::size_t numRows) {
  static bartcore::RowScratch scratch(numRows);
  if (scratch.numRows() < numRows) scratch.resize(numRows);
  return scratch;
}

#endif  // TESTS_CPP_ROWSCRATCH_HPP
