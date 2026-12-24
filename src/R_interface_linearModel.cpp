#include "R_interface_linearModel.hpp"

#include <algorithm> // all_of, copy, count, fill
#include <cmath>     // isfinite, sqrt
#include <cstddef>
#include <memory>
#include <numeric>   // iota
#include <stdexcept>
#include <string>
#include <vector>

#include <R_ext/Applic.h> // dqrls

namespace {

/// Raises lm.fit's own refusal of a value a decomposition cannot take.
void requireFinite(const double* values, std::size_t length,
                   const char* name) {
  if (!std::all_of(values, values + length,
                   [](double value) { return std::isfinite(value); }))
    throw std::invalid_argument(std::string("NA/NaN/Inf in '") + name + "'");
}

/// Regresses \p response, one value per entry of \p rows, on the intercept and
/// \p x and writes the residuals, on the weighted scale where \p rootWeights is
/// not empty. Returns the design's rank.
int regress(const double* x, std::size_t numRowsOfX, int numPredictors,
            const std::vector<std::size_t>& rows,
            const std::vector<double>& rootWeights,
            std::vector<double>& response, double* residuals) {
  const std::size_t n = rows.size();
  const std::size_t p = static_cast<std::size_t>(numPredictors) + 1;
  // not a vector, whose zeros would be written over the whole design first
  std::unique_ptr<double[]> design(new double[n * p]);
  for (std::size_t j = 0; j < p; ++j) {
    double* const column = design.get() + j * n;
    if (j == 0) {
      std::fill(column, column + n, 1.0);
    } else {
      const double* const source = x + (j - 1) * numRowsOfX;
      for (std::size_t i = 0; i < n; ++i) column[i] = source[rows[i]];
    }
    if (!rootWeights.empty())
      for (std::size_t i = 0; i < n; ++i) column[i] *= rootWeights[i];
  }
  requireFinite(design.get(), n * p, "x");
  requireFinite(response.data(), n, "y");

  std::copy(response.begin(), response.end(), residuals);
  std::vector<double> effects(response), coefficients(p, 0.0), auxiliary(p),
    work(2 * p);
  std::vector<int> pivot(p);
  std::iota(pivot.begin(), pivot.end(), 1);
  int numRows = static_cast<int>(n), numColumns = static_cast<int>(p);
  int numResponses = 1, rank = 0;
  double tolerance = 1.0e-7;
  F77_CALL(dqrls)(design.get(), &numRows, &numColumns, response.data(),
                  &numResponses, &tolerance, coefficients.data(), residuals,
                  effects.data(), &rank, pivot.data(), auxiliary.data(),
                  work.data());
  return rank;
}

} // namespace

extern "C" {

SEXP dbarts_linearModelResiduals(SEXP yExpr, SEXP xExpr, SEXP weightsExpr,
                                 SEXP rowsExpr) {
  const std::size_t numRowsOfX = static_cast<std::size_t>(Rf_nrows(xExpr));
  if (!Rf_isReal(yExpr) || !Rf_isReal(xExpr) || !Rf_isLogical(rowsExpr) ||
      !(Rf_isNull(weightsExpr) || Rf_isReal(weightsExpr)))
    throw std::invalid_argument(
      "the response, predictors and weights must be numeric");
  const auto coversRows = [numRowsOfX](SEXP values) {
    return static_cast<std::size_t>(XLENGTH(values)) == numRowsOfX;
  };
  if (!coversRows(yExpr) || !coversRows(rowsExpr) ||
      !(Rf_isNull(weightsExpr) || coversRows(weightsExpr)))
    throw std::invalid_argument("incompatible dimensions");

  const int* const isIn = LOGICAL(rowsExpr);
  const R_xlen_t numRows = std::count(isIn, isIn + numRowsOfX, TRUE);
  const char* names[] = {"residuals", "rank", ""};
  SEXP result = PROTECT(Rf_mkNamed(VECSXP, names));
  SEXP residualsExpr = Rf_allocVector(REALSXP, numRows);
  SET_VECTOR_ELT(result, 0, residualsExpr);

  int rank = 0;
  if (numRows > 0) {
    const double* const y = REAL(yExpr);
    std::vector<std::size_t> rows;
    rows.reserve(static_cast<std::size_t>(numRows));
    for (std::size_t i = 0; i < numRowsOfX; ++i)
      if (isIn[i] == TRUE) rows.push_back(i);
    std::vector<double> response(rows.size());
    for (std::size_t i = 0; i < rows.size(); ++i) response[i] = y[rows[i]];
    std::vector<double> rootWeights;
    if (!Rf_isNull(weightsExpr)) {
      const double* const weights = REAL(weightsExpr);
      rootWeights.reserve(rows.size());
      for (std::size_t row : rows)
        rootWeights.push_back(std::sqrt(weights[row]));
      for (std::size_t i = 0; i < rows.size(); ++i)
        response[i] *= rootWeights[i];
    }

    double* const residuals = REAL(residualsExpr);
    rank = regress(REAL(xExpr), numRowsOfX, Rf_ncols(xExpr), rows, rootWeights,
                   response, residuals);
    for (std::size_t i = 0; i < rootWeights.size(); ++i)
      residuals[i] /= rootWeights[i];
  }
  SET_VECTOR_ELT(result, 1, Rf_ScalarInteger(rank));
  UNPROTECT(1);
  return result;
}

} // extern "C"
