#include "R_interface_linearModel.hpp"

#include <algorithm> // all_of, copy_n, fill, max, min
#include <cfloat>    // DBL_EPSILON
#include <cmath>     // isfinite, sqrt
#include <cstddef>
#include <numeric>   // iota
#include <stdexcept>
#include <string>
#include <vector>

#include <R_ext/Applic.h> // dqrdc2, dqrls

namespace {

bool allFinite(const double* values, std::size_t length) {
  return std::all_of(values, values + length,
                     [](double value) { return std::isfinite(value); });
}

/// Raises lm.fit's own refusal of a value a decomposition cannot take.
[[noreturn]] void refuseNonFinite(const char* name) {
  throw std::invalid_argument(std::string("NA/NaN/Inf in '") + name + "'");
}

/// A regression's rank and the sum of its squared residuals.
struct LeastSquares {
  int rank = 0;
  double sumOfSquares = 0.0;
};

/// A matrix whose rows come a block at a time. As many are held as there is
/// room for; when it is full they are reduced to as many rows as there are
/// columns, with the same crossproduct. The columns then have the norms and
/// inner products they have in the matrix, and a regression of one on others
/// its rank and residual sum of squares.
///
/// The reduction is by Householder reflections, which lose no more to rounding
/// than one decomposition of every row, where forming the crossproduct would
/// square the condition number.
class ReducedRows {
public:
  explicit ReducedRows(std::size_t numColumns)
      : numColumns_(numColumns),
        capacity_(numColumns + std::max<std::size_t>(512, 4 * numColumns)),
        rows_(capacity_ * numColumns), factor_(numColumns * numColumns),
        auxiliary_(numColumns), work_(2 * numColumns), pivot_(numColumns) {}

  /// Reduces the rows held where there is room for no more. Returns how many
  /// may be written.
  std::size_t makeRoom() {
    if (numRows_ == capacity_) reduce();
    return capacity_ - numRows_;
  }

  /// Where the next rows' column \p j is to be written.
  double* nextRows(std::size_t j) { return column(j) + numRows_; }

  /// Takes the \p numNew rows that were written to nextRows().
  void addRows(std::size_t numNew) { numRows_ += numNew; }

  /// Regresses the last column on the others, by the routine lm calls and at
  /// its tolerance: as lm does, to the bit, where no rows were reduced.
  LeastSquares regressLastColumn() const {
    const std::size_t n = numRows_, p = numColumns_ - 1;
    // the routine writes over the design, the response and the effects
    const double* const last = column(p);
    std::vector<double> design(n * p), response(last, last + n),
      residuals(response), effects(response), coefficients(p, 0.0),
      auxiliary(p), work(2 * p);
    for (std::size_t j = 0; j < p; ++j)
      std::copy_n(column(j), n, design.data() + j * n);
    std::vector<int> pivot(p);
    std::iota(pivot.begin(), pivot.end(), 1);
    int numRows = static_cast<int>(n), numPredictors = static_cast<int>(p);
    int numResponses = 1;
    double tolerance = 1.0e-7;
    LeastSquares result;
    F77_CALL(dqrls)(design.data(), &numRows, &numPredictors, response.data(),
                    &numResponses, &tolerance, coefficients.data(),
                    residuals.data(), effects.data(), &result.rank,
                    pivot.data(), auxiliary.data(), work.data());
    // summed as R's sum() sums the squares: each is rounded before it is added,
    // so it has a statement of its own, which contraction within one expression
    // does not fuse with the sum
    long double sum = 0.0L;
    for (double residual : residuals) {
      const double square = residual * residual;
      sum += square;
    }
    result.sumOfSquares = static_cast<double>(sum);
    return result;
  }

private:
  /// Puts as many rows as there are columns in place of those held.
  void reduce() {
    int leadingDimension = static_cast<int>(capacity_);
    int numRows = static_cast<int>(numRows_);
    int numColumns = static_cast<int>(numColumns_), rank = 0;
    // A column that depends on those before it but for rounding is set aside,
    // and the rounding dropped: a reflection made of it would leave a smaller
    // one of the next such column, down to numbers with no inverse.
    double tolerance = DBL_EPSILON;
    std::iota(pivot_.begin(), pivot_.end(), 1);
    F77_CALL(dqrdc2)(rows_.data(), &leadingDimension, &numRows, &numColumns,
                     &tolerance, &rank, auxiliary_.data(), pivot_.data(),
                     work_.data());

    // the factor, whose other rows are zero, with its columns back in place
    std::fill(factor_.begin(), factor_.end(), 0.0);
    for (std::size_t at = 0; at < numColumns_; ++at)
      std::copy_n(column(at), std::min(at + 1, static_cast<std::size_t>(rank)),
                  factorColumn(static_cast<std::size_t>(pivot_[at]) - 1));
    for (std::size_t j = 0; j < numColumns_; ++j)
      std::copy_n(factorColumn(j), numColumns_, column(j));
    numRows_ = numColumns_;
  }

  double* column(std::size_t j) { return rows_.data() + j * capacity_; }
  const double* column(std::size_t j) const {
    return rows_.data() + j * capacity_;
  }
  double* factorColumn(std::size_t j) {
    return factor_.data() + j * numColumns_;
  }

  std::size_t numColumns_, capacity_, numRows_ = 0;
  std::vector<double> rows_;  // by column, capacity_ apart
  std::vector<double> factor_, auxiliary_, work_;
  std::vector<int> pivot_;
};

/// Regresses \p y on the intercept and the \p numPredictors columns of \p x,
/// each of \p numRows values, over the rows \p isIn marks TRUE, a row's square
/// counted as many times as its weight where \p weights is not null.
LeastSquares regress(const double* y, const double* x, const double* weights,
                     const int* isIn, std::size_t numRows,
                     std::size_t numPredictors) {
  // the intercept comes first, as in a model matrix, which decides what a
  // design of less than full rank drops
  const std::size_t numColumns = numPredictors + 2;
  ReducedRows reduced(numColumns);
  std::size_t room = reduced.makeRoom();
  std::vector<std::size_t> rows;
  std::vector<double> rootWeights;
  rows.reserve(room);
  if (weights != nullptr) rootWeights.reserve(room);

  bool responseIsFinite = true;
  const auto addRows = [&]() {
    for (std::size_t j = 0; j < numColumns; ++j) {
      double* const column = reduced.nextRows(j);
      if (j == 0) {
        std::fill(column, column + rows.size(), 1.0);
      } else {
        const double* const source =
          j <= numPredictors ? x + (j - 1) * numRows : y;
        for (std::size_t k = 0; k < rows.size(); ++k)
          column[k] = source[rows[k]];
      }
      for (std::size_t k = 0; k < rootWeights.size(); ++k)
        column[k] *= rootWeights[k];
      if (allFinite(column, rows.size())) continue;
      // a predictor's is the one named where the response has one too, so the
      // predictors of the rows left are still read
      if (j <= numPredictors) refuseNonFinite("x");
      responseIsFinite = false;
    }
    if (responseIsFinite) reduced.addRows(rows.size());
    rows.clear();
    rootWeights.clear();
  };

  for (std::size_t i = 0; i < numRows; ++i) {
    if (isIn[i] != TRUE) continue;
    if (rows.size() == room) {
      addRows();
      room = reduced.makeRoom();
    }
    rows.push_back(i);
    if (weights != nullptr) rootWeights.push_back(std::sqrt(weights[i]));
  }
  addRows();
  if (!responseIsFinite) refuseNonFinite("y");
  return reduced.regressLastColumn();
}

} // namespace

extern "C" {

SEXP dbarts_linearModelSumOfSquares(SEXP yExpr, SEXP xExpr, SEXP weightsExpr,
                                    SEXP rowsExpr) {
  const std::size_t numRows = static_cast<std::size_t>(Rf_nrows(xExpr));
  if (!Rf_isReal(yExpr) || !Rf_isReal(xExpr) || !Rf_isLogical(rowsExpr) ||
      !(Rf_isNull(weightsExpr) || Rf_isReal(weightsExpr)))
    throw std::invalid_argument(
      "the response, predictors and weights must be numeric");
  const auto coversRows = [numRows](SEXP values) {
    return static_cast<std::size_t>(XLENGTH(values)) == numRows;
  };
  if (!coversRows(yExpr) || !coversRows(rowsExpr) ||
      !(Rf_isNull(weightsExpr) || coversRows(weightsExpr)))
    throw std::invalid_argument("incompatible dimensions");

  const LeastSquares fit =
    regress(REAL(yExpr), REAL(xExpr),
            Rf_isNull(weightsExpr) ? nullptr : REAL(weightsExpr),
            LOGICAL(rowsExpr), numRows,
            static_cast<std::size_t>(Rf_ncols(xExpr)));

  const char* names[] = {"sumOfSquares", "rank", ""};
  SEXP result = PROTECT(Rf_mkNamed(VECSXP, names));
  SET_VECTOR_ELT(result, 0, Rf_ScalarReal(fit.sumOfSquares));
  SET_VECTOR_ELT(result, 1, Rf_ScalarInteger(fit.rank));
  UNPROTECT(1);
  return result;
}

} // extern "C"
