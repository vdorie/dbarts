\name{na.keepPredictors}
\alias{na.keepPredictors}
\title{Drop Rows With A Missing Response, Keep Missing Predictors}
\description{
  The \code{na.action} that \code{\link{bart}}, \code{\link{dbarts}} and
  \code{\link{dbartsData}} default to. It drops the rows whose
  \emph{response} is missing and keeps the rows whose predictors are.
}
\usage{
na.keepPredictors(object, \dots)
}
\arguments{
  \item{object}{
    A model frame, as \code{\link{model.frame}} hands its \code{na.action};
    the response is the column the frame's \code{terms} attribute names,
    and a frame with no response loses no rows.
  }
  \item{\dots}{
    Ignored, for compatibility with the other \code{na.action} functions.
  }
}
\details{
  BART routes a missing predictor value down a learned side of each split
  rule (\dQuote{Missingness Incorporated in Attributes}), so an incomplete
  row is data rather than a hole and dropping it discards information the
  model can use. A missing response, on the other hand, is nothing to fit.
  This function is that distinction: \code{\link{na.omit}} would drop both.
  \pkg{rpart}'s \code{na.rpart} is the behavioral precedent.

  The dropped rows are recorded exactly as \code{\link{na.exclude}} records
  them - a named integer vector of class \code{"exclude"} - so the training
  fits pad back to the caller's own row count through
  \code{\link{naresid}}: \code{fitted}, \code{residuals} and
  \code{yhat.train.mean} on the fit are as long as the data, \code{NA} where
  a row was dropped, while \code{yhat.train} and \code{extract} hold the kept
  rows only.

  The base functions keep their usual meaning on these entry points:
  \code{\link{na.omit}} drops any row with a missing value anywhere and
  pads nothing, \code{\link{na.exclude}} drops the same rows and pads,
  \code{\link{na.fail}} refuses any missing value, and
  \code{\link{na.pass}} keeps every row - after which a missing response is
  an error, since there is nothing to fit it against.

  On the matrix (\code{x.train}, \code{y.train}) interface these functions
  mean what they mean with a formula.

  A function of your own is called once, and what it returns is fitted, as in
  \code{\link{lm}}: it may fill in or change values, and drop, sort or repeat
  rows. With a formula it is given the model frame. On the matrix interface it
  is given a data frame of the response, \code{y}, each predictor in a column
  under its own name, and \code{(weights)} and \code{(offset)} where there are
  any. It must return those columns. The results are in the order of the rows
  returned. \code{na.action(fit)} is a record of the rows it left out, made from
  the row names or, where those were lost, from the function's own record, as
  \code{na.omit} leaves one; with neither it is \code{NULL}.

  Something the function is not given, such as a forest's \code{basis}
  given as a vector or an \code{offset} given as a list, is matched to the rows
  returned by their row names. So the function should keep the row names, not
  put them back on rows it has sorted or left out, leave rows out with
  \code{na.omit}, and not repeat rows. Row names set anew as text, as
  \code{rownames(d) <- seq(1, nrow(d), 1)} sets them, are read as the names of
  the data's rows. If the rows were numbered again with whole numbers, as
  \code{rownames(d) <- NULL} does, they are taken to be the ones that the
  function's record leaves, or all of them if none is gone, in the order of the
  data, if every value in them that was not missing is unchanged. Otherwise, or if a row is repeated, the call stops.

  A forest's \code{basis} that names a predictor the function changed uses the
  values it returned.

  A sparse predictor is given to a function of your own as an ordinary column, and
  a sparse matrix as an ordinary matrix, with every zero written out. What it
  returns is fitted, and is stored sparse again unless it now has few zeros. The
  copy is 8 MB a column at 1,000,000 rows, so 400 MB for 500 columns at 100,000
  rows, and 80 GB for 10,000 columns at 1,000,000 rows. While it runs, the call
  needs two to four times the memory of the copy. The default and the functions of \R named above never make it.
}
\section{At Prediction}{
  Every \code{predict} method on a fit (\code{\link{predict.bart}},
  \code{\link{bart}}'s four own classes and \code{\link{rbart_vi}}'s) takes an \code{na.action} for
  \code{newdata}, defaulting to this function; \code{NULL} applies no
  action, which on new data gives the default's result, and \code{getOption("na.action")} is never consulted.

  A missing value in \code{newdata} is \emph{routable} when its column can
  hold missing values: it had them in training or, on a sampler, has been
  given them since (see \code{\link{dbartsSampler}}). Every split rule on
  that column then holds a side for them, and the row predicts like any
  other. On a column that has never held one no rule holds a side, so the
  value is \emph{unroutable}. Only the default and \code{\link{na.pass}} look at
  this:
  \itemize{
    \item \code{na.keepPredictors} predicts every routable row and refuses
    an unroutable one, naming its columns;
    \item \code{na.pass} predicts every routable row and returns \code{NA}
    for an unroutable one;
    \item \code{\link{na.omit}} drops every row with a missing value;
    \item \code{\link{na.exclude}} drops the same rows and pads them back
    as \code{NA}, so the result stays aligned with \code{newdata}, as the
    fit-time record does (\code{\link{predict.lm}} instead treats it as
    \code{na.omit} on new data);
    \item \code{\link{na.fail}} refuses any missing value, naming its
    columns.
  }
  A function of your own is called once, and what it returns is predicted, as in
  \code{\link{predict.lm}}: it may fill in or change values, and leave out or
  sort rows. It is given a data frame of the variables of the model, as the model
  has them: under \code{y ~ log(x)} a column \code{log(x)}, and no \code{x}. For
  a fit from a matrix these are the columns of \code{newdata}. Beside them are
  those that have a value for each row of the formula's \code{offset()} terms, by
  name; \code{(offset)}, the rest of the offset, or \code{(offset.zero)} and
  \code{(offset.positive)} for the two parts of a hurdle fit; \code{(weights)};
  \code{(trials)}, for the predictive draws of a binomial or multinomial fit; and
  \code{(group.by)} of an \code{rbart_vi} fit. It must return those columns. The
  results are in the order of the rows returned, and rows it leaves out with
  \code{na.exclude} are \code{NA}. What it leaves missing then meets the default's
  refusal. With no \code{newdata} it is given the \code{offset} and
  \code{weights} alone, and is called only where one has a missing value.

  The result carries \code{newdata}'s row
  names and no \code{"na.action"} attribute. When no row survives, or
  \code{newdata} has none, the result has the usual draw dimensions and
  zero rows (\code{NA} rows under \code{na.exclude} and \code{na.pass}),
  and R's random number stream is left as it was.

  A per-row \code{offset}, \code{weights} or \code{bases} must match
  \code{newdata}'s rows and loses the rows \code{na.action} drops; a single
  value passes through unaffected. A missing value in a per-row
  \code{offset} or \code{weights} (an \code{n x K} category shift counts as
  one, on a multinomial fit) marks its row incomplete exactly as an
  unroutable predictor does, and every \code{na.action} above governs it the
  same way: the default and \code{na.fail} refuse it by name, \code{na.pass}
  returns \code{NA} for it, and \code{na.omit}/\code{na.exclude} drop it
  (\code{na.exclude} padding it back). On a binomial fit given no
  \code{weights}, a predictive draw's missing success or failure count in
  \code{newdata}'s response columns marks its row the same way, unless the
  columns miss a count in every row and so are read as absent (see the
  \code{family} item of \code{\link{bart}}). A missing value in a single
  (length-one) \code{offset} or \code{weights} is always an error, whatever
  \code{na.action} is, since there is then no row for it to mark. A missing
  value in \code{bases} never marks its row: on a row that is incomplete
  for its predictors, its \code{offset} or its \code{weights}, which the
  \code{na.action} drops or returns \code{NA} for, it is passed by, and on
  any other row it is an error, whatever \code{na.action} is.

  With no \code{newdata}, \code{predict} answers the training rows, which
  have no predictor to route, and a missing value in a per-row \code{offset}
  or \code{weights} marks its row incomplete in the same way: every
  \code{na.action} above governs it as it does at \code{newdata}, the
  default and \code{na.fail} refusing it, \code{na.pass} returning the row
  with \code{NA} draws, and \code{na.omit} and \code{na.exclude} dropping
  it, \code{na.exclude} padding it back. Only the rows \code{na.action} keeps
  are read and drawn, as at \code{newdata}, so under one seed a posterior
  predictive draw is that of the call at \code{newdata} with the same action,
  and with the rows dropped it is that of the call on the rows kept (except
  for a multinomial fit on a matrix of counts, whose own rows draw a count
  vector each where \code{newdata} draws one category), and a
  single missing value is always an error. \code{extract(type = "survival")}
  takes an \code{offset} and an \code{na.action} too, for the fit's own
  subjects, and works in the same way. The sampler's own
  \code{predict}, \code{predictForests} and \code{getTrees} methods take no
  \code{na.action}, keep the default, and check no per-row
  \code{offset.test} for a missing value at all: an \code{NA} there reaches
  the engine unrouted.
}
\value{
  \code{object} with the missing-response rows removed, carrying an
  \code{"na.action"} attribute of class \code{"exclude"} naming them; or
  \code{object} unchanged when no response value is missing.
}
\seealso{
  \code{\link{na.omit}}, \code{\link{na.exclude}}, \code{\link{naresid}},
  \code{\link{bart}}, \code{\link{dbartsData}}
}
\examples{
df <- data.frame(y = c(1, NA, 3, 4), x = c(1, 2, NA, 4))

# the response row goes, the predictor row stays
model.frame(y ~ x, df, na.action = na.keepPredictors)

# and the fit's training values pad back to the data's own length
fit <- bart(
  y ~ x, df,
  n.samples = 20L, n.burn = 20L, n.chains = 1L, verbose = FALSE
)
length(fitted(fit)) == nrow(df)
}
\keyword{NA}
