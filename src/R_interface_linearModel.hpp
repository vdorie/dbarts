#ifndef R_INTERFACE_LINEAR_MODEL_HPP
#define R_INTERFACE_LINEAR_MODEL_HPP

#include <external/Rinternals.h>

extern "C" {

/// The least squares fit of \p y on an intercept and the columns of \p x, both
/// doubles, over the rows \p rows, a logical vector, marks TRUE. \p weights is
/// NULL or a double per row, positive where \p rows is TRUE. Returns a list of
/// the sum of the squared residuals, each times its row's weight, and the
/// design's rank, which are lm.fit's and lm.wfit's to rounding, and to the bit
/// where \p weights is NULL and the rows are few enough to be taken at once, as
/// 512 always are. More are taken a block at a time, so no copy is made of a
/// large design.
SEXP dbarts_linearModelSumOfSquares(SEXP y, SEXP x, SEXP weights, SEXP rows);

}

#endif // R_INTERFACE_LINEAR_MODEL_HPP
