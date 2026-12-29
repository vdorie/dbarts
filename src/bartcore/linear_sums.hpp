#ifndef BARTCORE_LINEAR_SUMS_HPP
#define BARTCORE_LINEAR_SUMS_HPP

#include <cstddef>
#include <type_traits>
#include <vector>

#include "compiler.hpp"
#include "rowpass.hpp"
#include "rowtest.hpp"

/// \file
/// The covariates of linear leaves as their loops read them, a row's fit, and
/// what a leaf sums over its rows, as consumers of a pass (rowpass.hpp): U'Wz,
/// and U'WU too where that is asked for, u being a row's covariates after a
/// leading 1.
///
/// A leaf has one sum a quantity, which takes its rows in ascending order, each
/// row's w u_a, rounded, times z or u_b by addProduct(). Both consumers do
/// that, over the rows of one leaf or over those of a whole tree, so a leaf's
/// sums are the same to the bit whichever takes them.
///
/// Both fix a batch of one row: the sums of a row are more than there are
/// registers for four rows of them.

namespace bartcore {

/// A covariate's value as a leaf reads it, a missing one at the mean, zero.
inline double standardized(double value, bool isMissing, double mean,
                           double sd) {
  return isMissing ? 0.0 : (value - mean) / sd;
}

/// Writes the first \p numRows values of a covariate's \p column, a reader
/// withColumnCells() takes, to every \p stride th of \p out, standardized.
template <typename Column>
void standardizeColumn(const Column& column, std::size_t numRows, double mean,
                       double sd, std::size_t stride, double* out) {
  withColumnCells(column, [&](auto cells) {
    for (std::size_t i = 0; i < numRows; ++i) {
      const auto cell = cells.at(i);
      out[i * stride] = standardized(cell, cells.missing(cell), mean, sd);
    }
  });
}

/// The rows of a linear leaf's sums.
struct LinearRows {
  const double* covariates;  // row after row, without the leading 1
  const double* weights;     // null where each is 1

  BARTCORE_ALWAYS_INLINE double weight(std::size_t i) const {
    return weights == nullptr ? 1.0 : weights[i];
  }
};

/// The sums of \p numLanes leaves that read \p q covariates, for a pass to
/// hold in registers: an add to a sum in memory waits for the add before it to
/// be written and read again. U'WU is summed for one leaf at a time, there
/// being no registers for more.
template <std::size_t q, std::size_t numLanes, bool withCrossproduct>
struct LinearLanes {
  static_assert(numLanes == 1 || !withCrossproduct);
  static constexpr std::size_t p = q + 1;

  double projection[p][numLanes] = {};
  double crossproduct[withCrossproduct ? p : 1][p] = {};

  /// Writes one leaf's U'Wz to \p itsProjection and the upper triangle of its
  /// U'WU, where it was summed, to the row-major \p itsCrossproduct.
  void copyLane(std::size_t lane, [[maybe_unused]] double* itsCrossproduct,
                double* itsProjection) const {
    for (std::size_t a = 0; a < p; ++a) {
      itsProjection[a] = projection[a][lane];
      if constexpr (withCrossproduct)
        for (std::size_t b = a; b < p; ++b)
          itsCrossproduct[a * p + b] = crossproduct[a][b];
    }
  }
};

/// The lanes of rows that are all of one leaf.
struct OneLane {
  static constexpr double isIn[1] = {1.0};

  BARTCORE_ALWAYS_INLINE const double* operator()(std::size_t) const {
    return isIn;
  }
};

/// The lane of a row's leaf, as a 1 there and 0 in the others, from a table of
/// \p numLanes a node.
template <std::size_t numLanes, typename LeafOf>
struct LaneOfLeaf {
  const double* isIn;
  LeafOf leafOf;

  BARTCORE_ALWAYS_INLINE const double* operator()(std::size_t i) const {
    return isIn + leafOf(i) * numLanes;
  }
};

/// Adds a row to the lane of its leaf and 0 to the others, which changes no
/// value: at most the sign of a sum that is 0. A response that is not finite
/// spoils them all.
template <std::size_t q, std::size_t numLanes, bool withCrossproduct,
          typename LanesOf>
struct AddToLanes {
  static constexpr std::size_t batch = 1;

  LanesOf lanesOf;
  LinearRows rows;
  LinearLanes<q, numLanes, withCrossproduct>& sums;

  BARTCORE_ALWAYS_INLINE void operator()(std::size_t i, std::size_t,
                                         double z) const {
    constexpr std::size_t p = q + 1;
    const double* const isIn = lanesOf(i);
    const double w = rows.weight(i);
    double u[p], zIn[numLanes];
    u[0] = 1.0;
    BARTCORE_UNROLL
    for (std::size_t j = 0; j < q; ++j) u[j + 1] = rows.covariates[i * q + j];
    BARTCORE_UNROLL
    for (std::size_t l = 0; l < numLanes; ++l) zIn[l] = z * isIn[l];
    BARTCORE_UNROLL
    for (std::size_t a = 0; a < p; ++a) {
      const double scaled = w * u[a];
      BARTCORE_UNROLL
      for (std::size_t l = 0; l < numLanes; ++l)
        sums.projection[a][l] =
          addProduct(sums.projection[a][l], scaled, zIn[l]);
      if constexpr (withCrossproduct) {
        BARTCORE_UNROLL
        for (std::size_t b = a; b < p; ++b)
          sums.crossproduct[a][b] =
            addProduct(sums.crossproduct[a][b], scaled, u[b]);
      }
    }
  }
};

template <typename LanesOf, std::size_t q, std::size_t numLanes,
          bool withCrossproduct>
AddToLanes(LanesOf, LinearRows, LinearLanes<q, numLanes, withCrossproduct>&)
  -> AddToLanes<q, numLanes, withCrossproduct, LanesOf>;

/// Adds a row to its leaf's sums in memory, for any number of covariates and of
/// leaves: node slotOf(i) has the \p numPerSlot values from there on, U'Wz and
/// then the upper triangle of the row-major U'WU, which is summed for one leaf
/// at a time (LinearLanes). Count is a std::integral_constant where the number
/// of covariates is known as the loop is compiled.
template <bool withCrossproduct, typename Count, typename SlotOf>
struct AddToSlots {
  static_assert(std::is_same_v<SlotOf, SameNode> || !withCrossproduct);
  static constexpr std::size_t batch = 1;

  SlotOf slotOf;
  LinearRows rows;
  [[no_unique_address]] Count numCovariates;
  std::size_t numPerSlot;
  double* slots;

  /// Reads the covariates where they are and has the leading 1 out of the
  /// loops: a row copied to be whole is stored by the value and read back by
  /// the vector, which waits for the stores.
  BARTCORE_ALWAYS_INLINE void operator()(std::size_t i, std::size_t,
                                         double z) const {
    const std::size_t q = numCovariates, p = q + 1;
    const double* const u = rows.covariates + i * q;
    double* const projection = slots + slotOf(i) * numPerSlot;
    double* const crossproduct = projection + p;
    const double w = rows.weight(i);
    projection[0] = addProduct(projection[0], w, z);
    if constexpr (withCrossproduct) {
      crossproduct[0] += w;
      for (std::size_t j = 0; j < q; ++j)
        crossproduct[j + 1] = addProduct(crossproduct[j + 1], w, u[j]);
    }
    for (std::size_t j = 0; j < q; ++j) {
      const double scaled = w * u[j];
      projection[j + 1] = addProduct(projection[j + 1], scaled, z);
      if constexpr (withCrossproduct) {
        double* const products = crossproduct + (j + 1) * p + 1;
        for (std::size_t l = j; l < q; ++l)
          products[l] = addProduct(products[l], scaled, u[l]);
      }
    }
  }
};

/// A row's fit in a tree of linear leaves, leafOf(i) being its node: the
/// intercept and then each slope's term added in order. Count is as AddToSlots
/// has it.
///
/// The covariates are read as elements of their vector and not through a
/// pointer. Where multiply-adds may be contracted within an expression, GCC
/// contracts the one below for a covariate read through a pointer and not for
/// one read from the vector, so a pointer would round the fits another way and
/// move the draws of the reference build.
template <typename Count, typename LeafOf>
struct LinearFit {
  const double* paramsByNode;  // an intercept and a slope a covariate, a node
  LeafOf leafOf;
  const std::vector<double>& covariates;
  [[no_unique_address]] Count numCovariates;

  BARTCORE_ALWAYS_INLINE double operator()(std::size_t i) const {
    const std::size_t q = numCovariates;
    const double* const params = paramsByNode + leafOf(i) * (q + 1);
    double result = params[0];
    for (std::size_t j = 0; j < q; ++j)
      result += params[j + 1] * covariates[i * q + j];
    return result;
  }
};

/// The fit of a row no draw reads, one of the test rows or of a prediction's,
/// from its leaf's \p intercept and \p slopes and its own \p covariates. Its
/// terms are added in order by addProduct(), so a row has one fit whichever
/// loop forms it. Count is as AddToSlots has it.
template <typename Count>
BARTCORE_ALWAYS_INLINE double newRowFit(double intercept, const double* slopes,
                                        const double* covariates,
                                        Count numCovariates) {
  const std::size_t q = numCovariates;
  double result = intercept;
  for (std::size_t j = 0; j < q; ++j)
    result = addProduct(result, slopes[j], covariates[j]);
  return result;
}

}  // namespace bartcore

#endif  // BARTCORE_LINEAR_SUMS_HPP
