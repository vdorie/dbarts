\name{dbartsPriors}
\alias{dbartsPriors}
\docType{data}
\title{Prior Specification Constructors}
\description{
  A list of constructor functions building the prior specifications that the
  \code{split.probs} (\code{dart()}) and \code{leaf.prior} arguments of
  \code{\link{dbarts}} and the fitting functions accept. Bundling them keeps generic names like
  \code{normal} out of the search path, where another package could mask them
  or be masked depending on attach order.

  The residual priors \code{chisq} and \code{fixed} are what a family
  object's \code{sigma} setting takes - \code{family = gaussian(sigma =
  chisq(3, 0.9))} - which is the one place every entry point reaches the
  residual prior; this vocabulary resolves by bare name inside that argument
  too.
}
\format{
  A list of functions:
  \describe{
    \item{\code{cgm(power = 2, base = 0.95, split.probs = NULL)}}{
      The value of the retired \code{tree.prior} argument of \code{\link{dbarts}}
      and \code{\link{dbartsSpec}}, which is accepted with a warning until
      dbarts 1.1-0, when \code{cgm} is removed. Write the tree prior as
      \code{power}, \code{base} and \code{split.probs} instead. A
      \code{NULL} \code{power} or \code{base} is the default. \code{split.probs}
      weights the choice of split variable: \code{NULL} is uniform, a named
      vector assigns by column or term name (with an optional
      \code{".default"} element), an unnamed vector assigns by position.
      Entries must be non-negative and finite, with at least one positive.
      Named or positional probabilities are matched to the data when a
      sampler is built. A column of probability zero is never split on, just
      as one a forest's \code{vars} leaves out is never split on, on every
      path: where the columns of positive probability are used up along a path, the node
      cannot split. A sampler's \code{$setModel} refuses a zero on a column
      its trees split on.
    }
    \item{\code{dart(a = 0.5, b = 1, rho = NULL,
                     alpha = 1, update.alpha = TRUE, update.delay = NULL)}}{
      Given as \code{split.probs = dart()}. In BART's prior a split takes its
      column from those that can still split at that point, each equally
      likely (Chipman, George and McCulloch 1998). \code{dart()} changes one
      thing: the columns have weights, which are learned, so that columns that
      do not help are seldom used (DART, Linero 2018). A column with no cut
      left, such as a yes/no column already used higher up, takes no part in
      the choice, and the weights allow for that. Nor does a column with one
      value in all rows. The weights sum to 1 and have a Dirichlet prior whose
      \eqn{p} parameters, one for each predictor, are each \code{alpha / p}; a
      small \code{alpha} puts most of the weight on few columns. The tree's
      depth is the fitting function's \code{power} and \code{base}, as without
      DART.
      \code{alpha} is the concentration, optionally sampled
      (\code{update.alpha}) on a grid with a Beta(\code{a}, \code{b}) prior
      on \code{alpha / (alpha + rho)}; \code{rho} defaults to the number of
      predictors. A small \code{rho} can keep a chain on one set of columns for
      a long time. The grid holds no \code{alpha} below 1e-300 times the number
      of predictors or above 1e24 times it. That matters only for an \code{a}
      below about 0.01 or a \code{b} below about 0.1, where the prior puts
      weight on such values. \code{NA} is a missing value, not a spelling of the default,
      and is refused for \code{rho} and \code{update.delay} alike. Updates hold
      until \code{update.delay} iterations have
      passed (default: half the control's burn-in), so the forest is
      likelihood-informed when counts first enter the Dirichlet.
    }
    \item{\code{normal(k = NULL, sd = NULL)}}{
      Normal prior on the leaf values, named one of two ways, never both.
      Either names the spread of the whole forest - the sum of trees - not
      of one tree.

      \code{k} is relative to the scale the data fixes: a positive scalar,
      a hyperprior on \code{k} built with \code{chi} or \code{halfcauchy},
      or \code{NULL} for the default, 2 for continuous responses and \code{chi(1.5, 2)} for
      binary ones and counts (\code{nbinom}). The continuous default follows Chipman, George, and
      McCulloch's argument that with leaf standard deviation
      \code{sigma_mu = 0.5 / (k * sqrt(m))} for \code{m} trees, \code{k}
      prior standard deviations of \eqn{f(x)} span the whole response
      range regardless of \code{m}; see \code{\link{dbarts}}'s Details for
      the response-scaling caveat this relies on. A string such as
      \code{"chi(1.5)"} is kept for 0.9-x. \code{k = Inf} is accepted and
      holds every tree at zero, so the fit is the offset, plus on a
      continuous response the center of the range \code{y - offset} spans.

      \code{sd} is the standard deviation of the normal prior on the leaf
      model's own parameter, for the forest total, on the scale the
      family's forest fits: a positive number, or a hyperprior on the sd
      itself built with \code{invchi}, \code{halfcauchy} or \code{halft}.
      It takes no string form. The scale and the \code{k.scale} \code{k} is relative to, per family:
      \tabular{lll}{
        family \tab \code{sd} is stated in \tab \code{k.scale} at \code{k = 1} \cr
        gaussian, student \tab response units \tab half the training response range \cr
        aft \tab log survival time \tab half the observed log-time range \cr
        probit, ordinal \tab probit latent \tab 3 \cr
        logistic \tab log-odds latent \tab \eqn{\pi\sqrt{3}}{pi * sqrt(3)} \cr
        nbinom \tab log mean \tab 3 \cr
        hazard \tab its link's latent \tab 3 or \eqn{\pi\sqrt{3}}{pi * sqrt(3)}
      }
      so a fixed \code{k} is the \code{sd} \code{k.scale} / \code{k}. For the
      constant leaf \code{sd} is exactly the prior standard deviation of
      \eqn{f(x)} at every \eqn{x}; for the other leaf models it is the sd of
      their parameter, and the prior spread of \eqn{f(x)} it implies is a
      consequence stated under each. Under a \code{monotone} constraint
      (see \code{\link{dbarts}}) \code{sd} is the prior sd of a leaf value
      that no ordered neighbor bounds; a leaf a neighbor bounds is drawn
      from a normal \eqn{\sqrt{\pi / (\pi - 1)}}{sqrt(pi / (pi - 1))} times
      as wide, truncated to the ordering, which matches its marginal prior
      variance to \code{sd^2}, and \code{sd} is a lower bound on the prior
      sd of \eqn{f(x)} in the interior. A named \code{sd} is absolute, and
      is another way of writing \code{k}: the sampler runs \code{sd = s} as
      \code{k = k.scale / s} against the table's \code{k.scale}, and
      a hyperprior of scale \code{s} on the sd as the same prior on \code{k},
      of scale \code{k.scale / s} (\code{sd = invchi(df, s)} as
      \code{k = chi(df, k.scale / s)}), started
      at \code{k.scale / s}, and restates either whenever the response
      transform is re-anchored (see \code{\link{dbartsSampler-class}}), so
      the sd, or the prior on it, keeps its meaning where a \code{k} moves
      with the data. A drawn sd's current value lags at a re-anchor until
      its next draw, as a drawn \code{k} does. The \code{k.scale} a sampler
      or a fit reports is the table's, however the prior was written. It is
      refused on multinomial and multi-forest
      models (whose spreads come from their calibration maps, the latter
      stated through \code{\link{forest}(sd = )}, a different quantity),
      and on a hurdle fit, whose two parts are on different scales.
      \code{NULL} leaves either unnamed; \code{NA} is a missing value and is
      refused, here and in \code{linear}. A bare \code{normal()}
      given as a forest's \code{amplitude} is something else, a normal prior on
      that forest's drawn coefficient whose median size is 1 (on a factor, the
      difference between two levels' coefficients); see \code{\link{forest}}.
    }
    \item{\code{linear(columns, k = NULL, sd = NULL)}}{
      Each leaf fits an intercept plus a linear term in the designated
      continuous predictor columns instead of a constant, so the forest
      models smoothly-varying coefficients. \code{columns} names model
      matrix columns (character) or indexes them (numeric) and is matched
      to the data when a sampler is built; unordered factor columns cannot
      be designated. A column of a sparse matrix can be, and gives the fit
      of the same column in a plain matrix; each chain keeps the values of a
      covariate for every row, 8 bytes each, however it was stored. The
      covariates are standardized internally and every coefficient shares the \code{normal(k)} prior. Reported leaf values
      keep the intercept; \code{getTrees} adds one \code{beta.<column>}
      column per covariate. \code{\link{xbart}} accepts the same
      specification through its own \code{leaf.prior} argument.
      \code{k} and \code{sd} name the spread as they do for
      \code{normal}, \code{sd} per standardized covariate: every
      coefficient, the intercept included, has prior sd \code{sd} for the
      forest total, so the prior sd of \eqn{f(x)} is
      \code{sd * sqrt(1 + ||z||^2)} at standardized covariates \eqn{z}, and
      \code{sd} is its lower bound, attained at the covariate means.
      A very small \code{k}, about \code{1e-14} or below (or a very large
      \code{sd}), stops the fit with an error when a leaf holds one row,
      fewer rows than coefficients, a covariate that takes one value on all
      its rows, or collinear covariates: the leaf's coefficients cannot then
      be computed accurately. \code{\link{bart}} starts from trees drawn
      from the prior, which hold such leaves, so its fits at such a \code{k}
      stop at the first sweep; a \code{\link{dbarts}} sampler starts from
      single-leaf trees and runs as long as its leaves can be computed
      accurately.
    }
    \item{\code{chi(df = 1.5, scale = 2)}}{
      Chi hyperprior over \code{k}, sampled along with the rest of the
      model: \code{k} is given a chi distribution with \code{df} degrees
      of freedom and scale \code{scale}. The default, \code{chi(1.5, 2)},
      centers the sampled \code{k} near the field-standard fixed value of
      2 (prior median 1.9) while letting it adapt to the data. It is the
      same prior as \code{sd = invchi(df, k.scale / scale)}. \code{df} is a
      single positive finite number: an infinite \code{df} puts all of the
      prior's mass at an infinite \code{k}, which \code{k = Inf} states, and
      is refused. \code{scale =
      Inf} remains accepted, but the posterior it gives \code{k} is
      improper: with little signal, few trees or many degrees of freedom,
      \code{k} can drift to infinity, where every leaf is zero and the
      trees add nothing to the fit. dbarts warns once when it does. The
      first argument was
      \code{degreesOfFreedom} in 0.9-x; that name is accepted, with a
      warning, until dbarts 1.1-0.
    }
    \item{\code{invchi(df = 1.5, scale)}}{
      Scaled inverse chi hyperprior over a leaf prior's \code{sd}, on the
      sd's own scale: \eqn{sd = scale / \chi_{df}}{sd = scale / chi_df},
      equivalently \eqn{sd^2}{sd^2} is scaled inverse chi-square with
      \code{df} degrees of freedom. \code{scale} has no default, since a
      spread on the family's scale has no data-free one; \code{scale = 0}
      is the improper \eqn{sd^{-(df + 1)}}{sd^-(df + 1)} limit. It is the
      same prior as \code{k = chi(df, k.scale / scale)}, and
      \code{chi(df, Inf)} is \code{invchi(df, 0)}; the binary defaults are
      \code{invchi(1.5, 1.5)} on probit and
      \code{invchi(1.5, pi * sqrt(3) / 2)} on logistic. In Stan's terms it
      is \code{scaled_inv_chi_square(df, scale / sqrt(df))} on the
      variance, and an inverse gamma with shape \code{df / 2} and scale
      \code{scale^2 / 2}. Refused under a monotone constraint, as every
      hyperprior on \code{k} or \code{sd} is.
    }
    \item{\code{halfcauchy(scale)}}{
      Half-Cauchy hyperprior over a leaf prior's \code{k} or \code{sd}. Half
      of its weight is below \code{scale}, a single positive finite number.
      On \code{sd} \code{scale} must be given, in the units of \code{sd}. On
      \code{k} it is 2 if left out, and a larger one means trees that vary
      less. \code{k} is \code{normal}'s first argument, so
      \code{normal(halfcauchy(1.5))} is a prior on \code{k}, not on the sd.
      \code{sd = halfcauchy(s)} is the same prior as
      \code{k = halfcauchy(k.scale / s)}.

      Use it when the predictors may explain nothing: more than \code{chi},
      it leaves room for trees that hardly vary. Where the predictors
      explain a little and the rows are few, its intervals can be too narrow.
      \code{k} also settles more slowly under it, so run longer chains.
    }
    \item{\code{halft(df, scale)}}{
      Half-t hyperprior over a leaf prior's \code{sd}, with \code{df} degrees
      of freedom and scale \code{scale}, in the units of \code{sd}. Both must
      be given, each a single positive finite number. \code{halft(1, s)} is
      \code{halfcauchy(s)}. A larger \code{df} makes a very large \code{sd}
      less likely; choose one when you know roughly how large \code{sd} can
      be. More than half of the weight is then below \code{scale}: for
      \code{df = 3}, half is below 0.76 times it. With \code{df} in the
      hundreds \code{k} moves slowly. \code{k} does not take it.
    }
    \item{\code{chisq(df = 3, quant = 0.9)}}{
      Chi-squared prior on the residual variance. Its scale is set from
      \code{sigest}, the residual-scale estimate supplied (or derived) at
      creation: \code{quant} is the prior probability that the residual
      standard deviation is below that estimate, so \code{sigest = 1} gives
      the prior under which \eqn{\sigma}{sigma} is below 1 with probability
      \code{quant}. \code{df} is a single positive finite number and
      \code{quant} a single number between 0 and 1: an infinite \code{df},
      the limit that holds \eqn{\sigma}{sigma} at a point, is refused, and
      \code{fixed()} states a held value.
    }
    \item{\code{fixed(value = 1)}}{
      Fixed residual variance, in squared response units. It is the residual
      scale rather than a distribution over one, so it ignores \code{sigest} - which
      is refused beside it unless it equals the square root of \code{value},
      when it is accepted with a message and is an error from dbarts 1.1-0 - and
      suppresses the sampler's own \eqn{\sigma}{sigma} draw. \code{value}
      is a single positive finite number.
    }
    \item{\code{student(df = 1)}}{
      A Student-t prior with \code{df} degrees of freedom, finite and at least
      1, on a forest's drawn coefficient, given as a forest's
      \code{amplitude}; see \code{\link{forest}}. A bare \code{student()} means
      \code{df = 1} here, the half-Cauchy, while the response family of the
      same name, \code{\link{dbartsFamilies}$student}, estimates its df when
      none is given; each is read by where it is written.
    }
  }
}
\details{
  Inside the prior arguments of the fitting functions - and inside a family's
  \code{sigma} - the same constructors are available by bare name, so \code{dbarts(..., leaf.prior =
  normal(chi(1.5)))} works regardless of what packages are attached: those
  arguments are evaluated with this vocabulary layered over the calling
  environment (for an argument a wrapper forwards through its \code{\dots},
  the one it was written in), along with \code{num.vars}, the number of predictor columns.
  A prior object built ahead of time with \code{dbartsPriors$...} can be
  passed to the same arguments. A wrapper's named formal that forces a bare
  constructor call before passing it on reaches R's own could-not-find-function
  error instead, extended with a hint naming \code{dbartsPriors$normal(...)} and
  its siblings.
}
\examples{
prior <- dbartsPriors$normal(dbartsPriors$chi(1.5))

x <- matrix(runif(200), ncol = 2)
y <- x[, 1] + rnorm(100, 0, 0.5)
sampler <- dbarts(y ~ x, leaf.prior = prior, power = 1.5)

## DART: a Dirichlet prior over split-variable probabilities, useful
## when only a handful of predictors out of many are relevant
set.seed(0)
n <- 60L
x.dart <- matrix(runif(n * 8), n)
y.dart <- 4 * x.dart[, 1] + rnorm(n, 0, 0.2)
fit.dart <- dbarts(y.dart ~ x.dart, split.probs = dart(),
                   control = dbartsControl(n.chains = 1L,
                                            n.threads = 1L), n.trees = 10L)
samples.dart <- fit.dart$run(20L, 20L)

## linear leaves: each leaf fits an intercept plus a slope in x1,
## useful for a function that is smooth and roughly linear in a subset
## of the predictors
set.seed(1)
x1 <- runif(n)
x2 <- runif(n)
y.lin <- 3 * x1 + rnorm(n, 0, 0.2)
df.lin <- data.frame(x1, x2, y.lin)
fit.lin <- dbarts(y.lin ~ x1 + x2, df.lin, leaf.prior = linear("x1"),
                  control = dbartsControl(n.chains = 1L,
                                           n.threads = 1L), n.trees = 10L)
samples.lin <- fit.lin$run(20L, 20L)
}
\references{
Chipman, H., George, E., and McCulloch, R. (1998)
   Bayesian CART model search.
        \emph{Journal of the American Statistical Association}, \bold{93}(443), 935--948.
        \doi{10.1080/01621459.1998.10473750}.

Chipman, H., George, E., and McCulloch, R. (2010)
   BART: Bayesian additive regression trees.
        \emph{The Annals of Applied Statistics}, \bold{4}(1), 266--298.
        \doi{10.1214/09-AOAS285}.

Linero, A.R. (2018)
   Bayesian regression trees for high-dimensional prediction and variable selection.
        \emph{Journal of the American Statistical Association}, \bold{113}(522), 626--636.
}
\seealso{
  \code{\link{dbarts}}, \code{\link{bart}}
}
\keyword{datasets}
