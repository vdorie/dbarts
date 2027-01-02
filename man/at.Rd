\name{at}
\alias{at}
\alias{print.dbartsAt}
\title{Test Rows That Are Other Rows with Some Variables Changed}
\description{
  Asks for results at the rows of a fit with one or more variables changed, without building those rows. Give it to \code{predict} as \code{newdata}, to \code{\link{bart}}, \code{\link{dbarts}} or \code{\link{dbartsData}} as \code{test}, or to a \code{\link{dbartsSampler}}'s \code{setTestPredictor}, \code{setTestPredictorAndOffset}, \code{predict} or \code{samplePriorPredictive}.
}
\usage{
at(..., data = NULL)

\method{print}{dbartsAt}(x, ...)
}
\arguments{
  \item{\dots}{
    For \code{at}, the changes, each written as \code{variable = value}, where \code{value} is an expression in the variables of the rows, as in \code{z = 1 - z}. A list gives several settings, as in \code{z = list(0, 1)}. Not used by \code{print}.
  }
  \item{data}{
    The rows to change, in any form that the function given the result takes rows in. \code{NULL}, the default, means the rows of the fit or the sampler itself: those it was made from, after \code{subset} and \code{na.action}. Write the name in full; a shorter one is taken as a variable to change.
  }
  \item{x}{
    The result of \code{at}.
  }
}
\details{
  A result for \code{at(...)} has the values that the same call gives for the rows built by hand. For a fit to a data frame \code{d}, \code{predict(fit, at(z = list(0, 1)))} has the values of
  \preformatted{predict(fit, rbind(transform(d, z = 0), transform(d, z = 1)))}
  with one more dimension, the last, for the settings. A setting is one way to change every row. Values that a fit computed from a column, such as \code{log(x)}, and that a setting leaves alone are the fit's own, so the two can differ in the last digits.

  \subsection{Values}{
    A value is worked out in the rows, and gives one number or label for all rows or one for each row. A factor is set by a label, as in \code{g = "b"}. The changes are made in the order written, and each sees those before it, so \code{at(z = 0, x = x * z)} sets \code{x} to 0. A computed column of the data follows only if it is changed too: where the data have a column \code{zx} that holds \code{z * x}, write \code{at(z = list(0, 1), zx = z * x)}. A term of the formula, such as \code{log(x)} or an \code{offset()}, follows by itself.

    A list gives one setting for each element: \code{z = list(0, 1)}, \code{x = as.list(quantile(x, 1:19 / 20))} or \code{dose = list(observed = dose, more = 1.1 * dose)}. Several lists are crossed, and the first varies fastest. A vector such as \code{z = c(0, 1)} is one value for each row, so it is an error unless there are as many rows.
  }
  \subsection{Labels}{
    The settings are labeled by the names of the list, so the quantiles above are \code{"5\%"} to \code{"95\%"}, and otherwise by their values, \code{"0"} and \code{"1"}. Crossed lists give labels such as \code{"x1 = 0.2, x2 = 3"}. With no list there is one setting, labeled by what was written, such as \code{"z = 1 - z"}. Two settings of a variable may not have one label; name the elements of the list to tell them apart.
  }
  \subsection{Names in a value}{
    A name in a value is a column of the rows if there is one. Any other name keeps the value it had when \code{at} was called, so changing that variable later changes nothing, and a variable that did not exist then is an error when the rows are used.

    A column comes before a variable of yours with its name, even a column that the fit does not use. If the data have a column \code{shift}, \code{at(x = x + shift)} means that column, whatever your own \code{shift} is. If the fit did not use that column, it is an error. Give your variable a name that is not in the data:
    \preformatted{by <- 0.5
at(x = x + by)}

    A value may call a function of your own. A fit or a sampler whose test rows the \code{at} gives keeps the function with them.
  }
  \subsection{What cannot be changed}{
    It is an error to set a variable that the fit does not use in its predictors, offset or weights, the response, or the \code{period} of a discrete-time hazard fit. A fit to a matrix whose columns have no names has no variable to set. A hazard model's rows under \code{at} are each subject's at every period, with the values of the subject's first row: a predictor that changes from period to period, as rows given to \code{setData} may hold, is read from the first alone.

    These take rows but not \code{at}: \code{bartBT}, the \code{newdata} of \code{\link{pdbart}} and \code{pd2bart}, and a sampler's \code{predictForests} and \code{getTrees}. Nor do \code{\link{xbart}}, the arguments that hold the data to fit, or a sampler's \code{setPredictor} and \code{setData}.
  }
  \subsection{Variables that a value may use}{
    The rows are the fit's own, as they were when it was fit, whatever has become of the data since: a value may use any variable that the fit's formula, offset or weights read, \code{x} in \code{log(x)} too. It is an error to use a column that the fit did not read, as in \code{at(x = other)}; give the rows as \code{data}.
  }
  \subsection{Missing values}{
    A row with a missing value in a setting is treated as \code{predict} treats such a new row, by its \code{na.action}, and in that setting alone. With \code{na.action = na.pass}, \code{at(x = list(1, NA))} gives numbers in the first setting and, if \code{x} had no missing values in training, \code{NA} in the second. It is an error if the \code{na.action} would leave rows out, as \code{na.omit} does, since every setting has the same rows.
  }
  \subsection{Offsets and weights}{
    An offset written in terms of columns, and weights so written, are worked out again on the changed rows, as \code{predict} does for new rows. Other values, one for each training row, stay with their rows. An expression that depends on the other rows, such as \code{log(e) - mean(log(e))}, has such values too: when \code{at} sets a variable in it, it is an error unless you give an \code{offset}, and for weights the draws of \code{type = "ppd"} are at weight 1, with a warning. The offset of a fit to a matrix or a data frame of predictors has such values however it was written, unless it is one number. With \code{data} they belong to other rows, and an offset has to be given. The groups of an \code{\link{rbart_vi}} fit are then read from \code{data} too, or given as \code{group.by}.

    An \code{offset}, \code{offset.test} or \code{weights} given along with \code{at} is one number, one for each row that is changed, the same in every setting, or one for each row and setting, as a matrix or with the rows of the first setting first. The offset of a multinomial fit has a column for each category, and one row for each row that is changed.
  }
  \subsection{Shape of the result}{
    The settings are always the last dimension of a fit's result, and are kept when there is one setting:
    \tabular{ll}{
      \code{predict}, \code{extract} \tab draws x rows x settings \cr
      with \code{combineChains = FALSE} \tab chains x draws x rows x settings \cr
      with \code{ci.level} \tab rows x 3 x settings \cr
      \code{fitted} \tab rows x settings \cr
      probabilities of categories \tab draws x rows x categories x settings \cr
      \code{type = "survival"} \tab draws x times x rows x settings
    }
    The elements of a fit that hold test results, \code{yhat.test} and the others, have it too, as do \code{offset.test} and \code{weights.test}. Element \code{at.test} of a fit says how they are laid out.

    A sampler's \code{run()$test} and \code{predict} give rows x settings x samples, and a last dimension for the chains if there are several. Its \code{samplePriorPredictive} gives draws x rows x settings.
  }
  \subsection{In a sampler}{
    Without \code{data}, the test rows of a \code{\link{dbartsSampler}} follow its training rows. After \code{setPredictor} or \code{updatePredictorPerObservationJointly} they are the new training rows with the changes made. A value is worked out again only when a column it uses has changed. With \code{data} they stay as they are. \code{setData} replaces the test rows with those of the new data object, or with none if it has none.

    If a value cannot be worked out from new predictors, \code{setPredictor} stops and changes nothing. In a sampler of \code{y ~ log(x) + z}, new values of \code{log(x)} do not say what \code{x} is, so with \code{at(x = 2 * x)} as its test rows a change of \code{log(x)} stops, and a change of \code{z} does not; give such rows with \code{data} to change both. A data frame with new values of \code{x} has the same effect, even if a term such as \code{x > 2} stays the same. With \code{forceUpdate = "partial"}, and in \code{updatePredictorPerObservationJointly}, only some rows may take their new values, and an expression that gives an error at those that did so leaves the predictors changed and the sampler with no test rows. The error says so.

    Unless an \code{offset.test} is given, each test row has the offset of its training row, and follows it when \code{setOffset}, or compiled code, gives the training rows another. If the offset uses a variable that is changed, as in \code{y ~ x + offset(5 * z)} with \code{at(z = 1)}, the difference that the change makes is added, so the offset given to \code{setOffset} is that of the training rows as they are. After \code{setPredictor} the difference is worked out from the new predictors, while the offset of the training rows stays as it is until \code{setOffset} changes it. The offset for each category of a multinomial model, which \code{setCategoryOffset} changes, is followed too. \code{setTestOffset} gives the test rows an offset of their own, which then stays. So does the offset of rows given with \code{data}, and that of a hazard model, whose test rows are not its training rows. New predictors can change the number of settings, as with \code{at(z = as.list(unique(z)))}. An offset that stays is then used for the new settings if it is the same in every setting, and otherwise \code{setPredictor} stops.

    Their weights are the training rows' own when they are made, and stay as they are when the predictors change, unless the number of settings does: they are then the training rows' own again, but for a hazard model, whose test rows are not its training rows. \code{setTestPredictor} with a \code{column} is an error; give a new \code{at}.
  }
  \subsection{Cost}{
    The result has a number for each draw, row and setting: 1,000 draws at 1,000 rows and 20 settings take 160 MB. The changed rows are built, one copy of the rows for each setting, before the results are computed. A fit or a sampler that has \code{at} as its test rows computes results for all of them at every draw that it keeps. For averages over many settings, use fewer rows or settings at a time, or \code{\link{pdbart}}, which averages as it goes.
  }
}
\value{
  An object of class \code{"dbartsAt"}, which holds what was written and the values of the names in it that may not be columns. Nothing is worked out until it is used, so one object can be used with several fits, and can be saved.

  \code{print} shows the call, and returns its argument invisibly.
}
\seealso{
  \code{\link{bart}} and \code{\link{dbarts}}, whose \code{test} takes one; \code{\link{pdbart}} for partial dependence plots
}
\examples{
## the effect of a treatment z on every row
set.seed(0)
n <- 80
d <- data.frame(x = runif(n), z = rbinom(n, 1, 0.5))
d$y <- d$x + d$z * (d$x > 0.5) + rnorm(n, 0, 0.2)

fit <- bart(y ~ x + z, d, keepTrees = TRUE, n.trees = 25L, n.samples = 50L,
            n.burn = 50L, n.chains = 2L, n.threads = 1L, verbose = FALSE)

p <- predict(fit, at(z = list(control = 0, treated = 1)))
dim(p)
effect <- p[, , "treated"] - p[, , "control"]

## its average over the rows, for each draw, and an interval
quantile(rowMeans(effect), c(0.05, 0.5, 0.95))

## a dose curve: the average prediction at each value of x, with an interval.
## Average over the rows within each draw first, then summarize the draws.
dose <- seq(0.1, 0.9, by = 0.2)
grid <- predict(fit, at(x = as.list(dose)))
curve <- apply(grid, c(1, 3), mean)
bands <- apply(curve, 2, quantile, c(0.05, 0.5, 0.95))
matplot(dose, t(bands), type = "l", lty = c(2, 1, 2), col = 1,
        xlab = "x", ylab = "average prediction")

## the other value of z for each row, worked out as the model is fit
flipped <- bart(y ~ x + z, d, test = at(z = 1 - z), n.trees = 25L,
                n.samples = 50L, n.burn = 50L, n.chains = 2L,
                n.threads = 1L, verbose = FALSE)
str(flipped$yhat.test)
}
\keyword{models}
\keyword{nonparametric}
