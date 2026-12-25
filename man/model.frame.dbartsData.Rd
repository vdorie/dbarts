\name{model.frame.dbartsData}
\alias{model.frame.dbartsData}
\alias{nobs.dbartsData}
\title{The Data of a dbartsData Object}
\description{
  Read the model's variables and the number of rows of a \code{\link{dbartsData}} object.
}
\usage{
\method{model.frame}{dbartsData}(formula, ...)
\method{nobs}{dbartsData}(object, ...)
}
\arguments{
  \item{formula, object}{A \code{\link{dbartsData}} object.}
  \item{\dots}{Not used.}
}
\details{
  \code{model.frame} returns the model's variables over the rows in, after \code{subset} and the \code{na.action}, as \code{model.frame} of an \code{lm} fit does: the response first, factors as factors, the weights in a \code{(weights)} column and the offsets in the \code{offset()} and \code{(offset)} columns, with a terms record, so that \code{\link{model.response}}, \code{\link{model.weights}} and \code{\link{model.offset}} read them. Its \code{"na.action"} attribute is the object's. On an object that keeps its frame it is made from the frame, a \code{poly()} term with its coefficients; a sparse column (a \code{sparseVector}, \code{\link{sparseFactor}} or \code{dgCMatrix}) comes back as stored, at the rows in, and is never made dense, so the frame holds classes a frame for \code{lm} could not.

  A sampler's data hold the frame its \code{set*} methods write, one column to each of the response as the sampler runs on it, each predictor, the weights, the offset and, for a count or survival response, the counts or the status; \code{model.frame(sampler$data)} returns it as \code{lm} would, a matrix term such as \code{poly(x, 2)} whole, an unnamed matrix unnamed, the matrix interface's matrix as a column \code{x} beside \code{y}, an aft fit's response a \code{Surv}, and a hazard fit's the person-period rows, its events in the column the \code{Surv()} call names as its status and \code{period} last. The offset is the sum of the formula's \code{offset()} terms and the \code{offset} argument, in \code{(offset)}.

  On an object with no frame (\code{keep.data = FALSE}, or the matrix interface) it is decoded from the block where that is exact: the response is returned in its recorded type and levels (a factor, a logical, a character vector, a \code{Surv} response where the object holds its time and status, the count matrix for a multinomial one) and named as the formula wrote it (\code{log(price)}, and \code{y} where no formula did), a factor predictor as a factor over its declared levels, a matrix term such as \code{poly(x, 2)} or \code{scale(x)} as one matrix column again, named as the formula wrote it, with the column names the term gave (an unnamed matrix stays unnamed, as in the frame \code{lm} gives), and a column the block holds sparse as a sparse vector, sparse factor or sparse matrix. The columns come in the formula's order, those the block holds sparse after the others, and a column no term of the formula names (a hazard sampler's \code{period}) after them. The block holds no more than the values, so a rejoined matrix has none of the attributes \code{poly()} or \code{scale()} give it (their class, coefficients and centers); the terms record carries them in its \code{predvars}, as \code{lm}'s does. That record is the formula's, each sparse column listed as a term after the others, so that \code{lm} on the frame stops at it as it does on the frame a formula and data give, without the variables that have no column in the frame: an \code{offset()} term, whose values are in \code{(offset)}, and a constant that \code{factors = "indicators"} drops. Where no formula made the frame its terms are those of the response on the predictors (\code{y ~ x} for a matrix, and for a data frame given to the matrix interface \code{y} on that frame's own columns), so that \code{model.response} reads it. A name the user gave a column is kept: beside a predictor \code{y} the response of the matrix interface is \code{y.1}, and beside a column \code{(offset)} the offset is \code{(offset).1}.

  \code{nobs} counts the rows in with a positive weight, as the build counted them, evaluating nothing again, as \code{nobs} of a fit and of an \code{lm} fit do; rows of weight 0 stay in the object, and a BART fit holds them in its trees.
}
\value{
  A data frame, and a number.
}
\seealso{
  \code{\link{dbartsData}}; \code{\link{model.frame.bart}} for a fit
}
