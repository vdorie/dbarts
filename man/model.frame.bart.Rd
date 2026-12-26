\name{model.frame.bart}
\alias{model.frame.bart}
\alias{model.frame.bartMultinomial}
\alias{model.frame.bartOrdinal}
\alias{model.frame.bartNegbin}
\alias{model.frame.bartHurdle}
\alias{model.frame.rbart}
\alias{terms.bart}
\alias{terms.bartMultinomial}
\alias{terms.bartOrdinal}
\alias{terms.bartNegbin}
\alias{terms.bartHurdle}
\alias{terms.rbart}
\alias{formula.bart}
\alias{formula.bartMultinomial}
\alias{formula.bartOrdinal}
\alias{formula.bartNegbin}
\alias{formula.bartHurdle}
\alias{formula.rbart}
\alias{model.matrix.bart}
\alias{model.matrix.bartMultinomial}
\alias{model.matrix.bartOrdinal}
\alias{model.matrix.bartNegbin}
\alias{model.matrix.bartHurdle}
\alias{model.matrix.rbart}
\title{The Data and Formula of a Fit}
\description{
  Get the data, the terms and the formula of a fit made by \code{\link{bart}}, \code{\link{bartBT}} or \code{\link{rbart_vi}}, as from an \code{\link{lm}} fit.
}
\usage{
\method{model.frame}{bart}(formula, \dots)
\method{terms}{bart}(x, \dots)
\method{formula}{bart}(x, \dots)
\method{model.matrix}{bart}(object, \dots)
}
\arguments{
  \item{formula, x, object}{A fit, of any family. The methods are the same for every class of fit: \code{"bart"}, \code{"bartMultinomial"}, \code{"bartOrdinal"}, \code{"bartNegbin"}, \code{"bartHurdle"} and \code{"rbart"}.}
  \item{\dots}{For \code{model.frame} and \code{model.matrix}, other \code{data}, a \code{subset} of the rows as a vector, or an \code{na.action} (see Details); \code{weights} and \code{offset} are refused. For \code{model.matrix}, also \code{contrasts.arg}. Otherwise not used.}
}
\details{
  A fit does not keep a copy of its data. If it kept its sampler (\code{keepSampler}, or \code{keepTrees}), the data are the sampler's. Otherwise they are read again from the fit's call, as \code{update} reads it: in the place the function is called from. So
  \itemize{
    \item if the data have changed since the fit, the changed data are shown;
    \item if they are gone, or the fit was made with \code{keepCall = FALSE}, the functions stop and say so;
    \item if the call draws random numbers for its data, such as \code{subset = runif(n) > 0.5}, they stop, since the rows of the fit cannot be drawn again.
  }
  Reading the call again makes a small sampler and runs nothing. It leaves the random number stream as it was.

  \code{model.frame} has the rows the fit used, after \code{subset} and \code{na.action}, with the names the data give them. The response is first, then the predictors as the data have them, then \code{(weights)} and \code{(offset)}. It differs from the frame of an \code{lm} fit in these ways:
  \itemize{
    \item \code{(offset)} is the sum of the \code{offset} argument and any \code{offset()} terms, which have no columns of their own.
    \item Integers are given as numbers.
    \item A factor keeps every level it was declared with, where \code{lm} drops one that no row has. \code{model.matrix} then has a column of zeros for that level.
    \item With \code{factors = "indicators"}, which \code{bartBT} and \code{rbart_vi} always use, a predictor with one value is left out.
    \item A fit made from a matrix has it as one column \code{x}, beside a response \code{y}. One made from a data frame has that data frame's columns, and the response is \code{y.1} if one of them is named \code{y}. Columns that share a name are told apart, as \code{a} and \code{a.1}, and one with no name is \code{V} and a number. If one of them is named \code{(weights)} or \code{(offset)}, the fit's own is \code{(weights).1} or \code{(offset).1}, and \code{\link{model.weights}} or \code{\link{model.offset}} returns the predictor.
    \item A discrete-time hazard fit has one row for each subject and period, the rows \code{\link{nobs}} counts, with the event as the response and a column \code{period}.
    \item A fit of several forests also has a column for each forest with a \code{basis}, named after it, as \code{(basis.z)} for \code{basis = z}.
    \item The \code{(offset)} of a \code{"hurdle.lognormal"} fit is that of the positive part.
    \item The groups of an \code{rbart_vi} fit are not in the frame. They are \code{fit$group.by}.
  }

  Given \code{data}, \code{subset} or \code{na.action}, \code{model.frame} and \code{model.matrix} make a new frame from the fit's terms, as they do for an \code{lm} fit, and so \code{lm(fit, newdata)} works unless there is a sparse column, which \code{lm} cannot read. The rest is read from the fit's call: its \code{weights}, \code{offset} and \code{subset}, and its data if no \code{data} are given. With \code{data}, a variable of the formula, its response among them, of the \code{weights} or of the \code{offset} that is not a column of the fit's data and has a value for each of its rows must be a column of \code{data}, or the call stops, as \code{\link[=predict.bart]{predict}} does. Missing values are treated as they were at the fit: \code{bart} keeps a row with a missing predictor and drops one with a missing response, \code{bartBT} and \code{rbart_vi} drop both, and an \code{na.action} in the fit's call is used again; \code{predict} does not use it, so a function of your own that fills in values or drops rows can make the two differ, and one given to \code{\link{dbartsData}} is not kept, so \code{bart}'s rule is used in its place. An \code{na.action} given here is used instead: with \code{na.pass} every row stays, as \code{predict} gives a value for each, whether or not it has a response. \code{lm(fit, newdata)} stops at a missing predictor that the fit would keep; add \code{na.action = na.omit}. A predictor that was sparse in the fit's data is sparse in the new frame, however \code{data} has it, and any other is an ordinary column. This needs a fit made from a formula that kept its call, with no \code{forest()} that has a \code{basis}. A \code{subset} or \code{na.action} without \code{data} stops for a fit made from a data object. For a discrete-time hazard fit the new frame has one row for each subject, as the data do, and no column \code{period}.

  \code{terms} are those of the model frame, and \code{model.matrix} is made from the two, with \code{\link{contrasts}} as \code{lm} has them. It is not the matrix the trees split on, which keeps a factor whole or has a column for each level. It writes a sparse column out in full.

  \code{formula} is the formula the fit was called with, \code{forest()} terms included, and with \code{.} replaced by the variables it stood for unless there is a \code{forest()} term. Without a sampler it needs the data only to replace a \code{.}. If the call names a formula, as \code{bart(f, d)} does, and \code{f} has changed since, a fit that kept its sampler still gives its own formula. A fit with several forests, or with settings inside \code{forest()}, stops instead where the call cannot give that formula again: \code{f} has changed or is gone, the data are gone, the call draws random numbers for them, or the fit was made with \code{keepCall = FALSE}. \code{update} changes the same formula, so it needs a fit made from a formula. For a fit made from a matrix or a data object, \code{formula} is that of the model frame, \code{y ~ x} for a matrix.
}
\value{
  \code{model.frame} gives a data frame, \code{terms} its \code{\link{terms.object}}, \code{formula} a formula and \code{model.matrix} a matrix.
}
\seealso{
  \code{\link{model.frame.dbartsData}} for the data of a sampler or a data object.
}
\examples{
d <- data.frame(x1 = runif(50), x2 = runif(50), g = gl(2, 25))
d$y <- d$x1 + rnorm(50)

fit <- bart(y ~ . - x2, d, n.trees = 5, n.samples = 10, n.burn = 10,
            n.chains = 1, n.threads = 1, verbose = FALSE)
formula(fit)
head(model.frame(fit))
head(model.matrix(fit))
}
