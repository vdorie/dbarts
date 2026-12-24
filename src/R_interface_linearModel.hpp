#ifndef R_INTERFACE_LINEAR_MODEL_HPP
#define R_INTERFACE_LINEAR_MODEL_HPP

#include <external/Rinternals.h>

extern "C" {

/// The least squares fit of \p y on an intercept and the columns of \p x, both
/// doubles, over the rows \p rows, a logical vector, marks TRUE. \p weights is
/// NULL or a double per row, positive where \p rows is TRUE. Returns a list of
/// the residuals of the rows marked, on y's own scale, and the design's rank.
/// The arithmetic is lm.fit's and lm.wfit's own, at their tolerance, so the
/// values are theirs to the bit. The one copy of the design is freed before
/// this returns, where lm.fit leaves two for R's collector.
SEXP dbarts_linearModelResiduals(SEXP y, SEXP x, SEXP weights, SEXP rows);

}

#endif // R_INTERFACE_LINEAR_MODEL_HPP
