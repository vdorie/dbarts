\name{dbartsFamilies}
\alias{dbartsFamilies}
\alias{show,dbartsFamily-method}
\docType{data}
\title{Response Family Constructors}
\description{
  A list of constructor functions building the response families that the
  \code{family} argument of \code{\link{bart}}, \code{\link{dbarts}},
  \code{\link{dbartsSpec}} and \code{\link{xbart}} accepts. Bundling them
  keeps generic names like \code{gaussian} and \code{probit} out of the
  search path, where another package - \code{stats::gaussian} first among
  them - could mask them or be masked depending on attach order.

  \code{family} takes either a token string (\code{family = "gaussian"}),
  meaning that family at its defaults, or one of these calls
  (\code{family = student(df = 4)}), meaning that family with settings.
  Inside the \code{family} argument the constructors resolve by bare name
  whatever the caller has attached, exactly as the prior vocabulary does
  inside \code{split.probs}, including when a wrapper forwards the argument
  through its own \code{\dots}; elsewhere reach them through this list. That
  vocabulary shadows the caller's own frame for these ten names only, so a
  variable named \code{gaussian} holding \code{student(3)} resolves there
  to the gaussian family, not to its own value; name such a variable
  something else, or write \code{dbartsFamilies$student(3)}. A wrapper's
  named formal that instead forces a bare constructor call before passing it
  on reaches R's own could-not-find-function error, extended with the same
  hint naming \code{dbartsFamilies$student(...)} and its siblings.

  Base R's family objects are accepted as \code{\link{glm}} takes them.
  \code{stats::gaussian()}, or \code{stats::gaussian(link = "identity")}, is
  the gaussian family (dbarts's own \code{gaussian()} below takes no
  \code{link}, since the identity link is the only one it fits, and refuses
  one by name),
  \code{binomial(link = "probit")} is \code{probit}, and
  \code{binomial(link = "logit")} is \code{logistic}; the word
  \code{"binomial"} and the bare function \code{binomial} mean
  \code{binomial()}, the logit link, so a 0/1 response fit with
  \code{family = binomial} is logistic where \code{"auto"} is probit. Any
  other link of those two, and every other \pkg{stats}, quasi or foreign
  family (\code{poisson}, \code{Gamma}, \code{quasibinomial},
  \code{MASS::negative.binomial}, ...), is refused by name.

  Every setting that only one family reads rides its family object rather
  than a formal of the fitting function. That includes the residual
  scale's own prior, \code{sigma}, on the four families that draw a
  residual scale: it takes a \code{\link{dbartsPriors}} residual prior,
  \code{chisq(df, quant)} or \code{fixed(value)}, resolved in the prior
  vocabulary inside the family call. The retired spellings
  \code{resid.prior}, \code{sigdf} and \code{sigquant} are accepted for
  one release with a once-per-session warning and are removed in dbarts
  1.1-0; \code{resid.prior} is retired that way on \code{\link{dbarts}}
  and \code{\link{xbart}} as well (\code{\link{dbartsSpec}} refuses it), so the family
  object is the one home of the residual prior. A call that writes the prior
  both ways is refused where the two disagree, naming both spellings, and
  accepted in silence where they say the same thing.
}
\usage{
\S4method{show}{dbartsFamily}(object)
}
\arguments{
  \item{object}{
    A family object, as one of the constructors below returns. Printing one
    names the call that would build it. A family object carrying a setting
    its constructor does not take is refused by name.
  }
}
\format{
  A list of functions:
  \describe{
    \item{\code{gaussian(sigma = NULL)}}{
      A continuous response with normal errors; the default for a numeric
      response under \code{family = "auto"}. \code{sigma} is the prior on
      the residual scale: \code{NULL} is the shipped
      \code{chisq(3, 0.9)}, \code{chisq(df, quant)} names another
      scaled-inverse-chi-squared, and \code{fixed(value)} pins the
      residual variance and suppresses the sampler's own draw, which is
      what an outer sampler owning \eqn{\sigma}{sigma} wants. The former
      \code{resid.prior}, \code{sigdf} and \code{sigquant} arguments.
      \code{sigest}, the estimate the \code{chisq} quantile is calibrated
      against, is not a family setting and stays a fitting-function
      argument; it stands beside \code{chisq}, and is refused beside
      \code{fixed}, which has no scale to calibrate.
    }
    \item{\code{student(df = NULL, sigma = NULL)}}{
      A continuous response with outlier-robust Student-t errors, drawn by
      the Gaussian scale-mixture augmentation. \code{df = NULL} estimates
      the degrees of freedom on a capped grid; a positive number fixes
      them. \code{sigma} is the scale-mixture's own residual prior, as for
      \code{gaussian}.
    }
    \item{\code{probit()}, \code{logistic()}}{
      Binary latent-variable models for a 0/1 response.
    }
    \item{\code{multinomial()}, \code{ordinal()}}{
      Unordered K-category softmax and ordered cumulative-probit models.
    }
    \item{\code{nbinom(shape = NULL)}}{
      Negative-binomial counts on a log link: the forest models the log of
      the mean count, and the variance is \eqn{\mu + \mu^2 / r}{mu + mu^2 / r}
      for shape \eqn{r}. A larger shape is closer to Poisson; \eqn{r} is
      \code{size} in \code{rnbinom} and \code{theta} in MASS and mgcv.
      \code{NULL} estimates it, under the default prior of brms, an inverse
      gamma with shape 0.4 and scale 0.3, cut at \eqn{10^{15}}{1e15}: half of it
      lies below 2.1, and 90 percent between 0.18 and 720. A positive number
      holds it there; from about \eqn{10^6}{1e6} on the fit is the Poisson one
      for all but the largest counts. The trees can take up some
      of the extra spread in the counts, so an estimated shape tends to be
      somewhat too large; predictions of new counts are not affected.
      Counts that are close to Poisson say only that the shape is large: its
      draws are then spread over several powers of ten, and predictions of new
      counts hardly change with them. By \eqn{r}{r} in the hundreds the model
      is already close to a Poisson one.
      A thousand sweeps over a thousand observations take about half a
      second at counts of any size, with \eqn{r} fixed or estimated; see
      \sQuote{Large counts}.
    }
    \item{\code{aft(sigma = NULL)}}{
      Accelerated failure time (log-normal) survival. The log-time
      residual scale is drawn as a gaussian one is, so \code{sigma} is its
      prior, as for \code{gaussian}.
    }
    \item{\code{hazard(breaks = NULL, link = c("probit", "logistic"))}}{
      Discrete-time survival hazard by person-period expansion.
      \code{breaks} sets the period grid: \code{NULL} uses the sorted
      distinct observed times of the subjects in the likelihood (those of
      positive weight), a single positive integer bins at that many
      quantiles of those times, and a numeric boundary vector gives explicit right-closed
      intervals. \code{link} selects the binary link the
      expanded rows are fit under, and is what the tokens
      \code{"hazard.probit"} and \code{"hazard.logistic"} name.

      A hazard fit keeps its trees by default (\code{keepTrees = NULL} in
      \code{\link{bart}}), because its survival curves replay them. Keeping
      them takes about 50 MB of memory at the defaults, whatever the row
      count, plus a copy of the training data, and adds about 4 MB to a
      saved file.
      \code{keepTrees = FALSE} drops them, and then
      the survival curves of the training subjects and of new ones are
      refused.

      A subject is at risk for one row a period, so on the default grid with
      distinct times the rows grow as the square of the subjects (1,000
      subjects give about 500,000 rows) and on a grid of \eqn{K} periods as
      \eqn{K} times the subjects. Memory, not time, is what a row costs: at
      \code{\link{bart}}'s defaults (four chains of 500 kept draws, 75
      trees) about 33 KB a row at its peak, about 32 KB of which are the kept
      draws of the training fits (8 bytes a draw a chain in the fit returned,
      and about 16 while they are copied out), so a million rows take about
      33 GB. \code{keepTrainingFits = FALSE} leaves about 700 bytes a row: about
      300 the chains share and about 100 a chain, 1 byte a tree. A
      predictor column beyond three adds about 34 bytes a row, and a held-out
      subject passed as \code{test} is expanded to every period. No row count is refused: when the peak
      projected from these figures exceeds the machine's physical memory, the
      fit warns once per session, before any row is built, with a warning of
      class \code{dbartsMemoryWarning} that names the rows, the two figures
      and the ways out (a coarser \code{hazard(breaks = )},
      \code{keepTrainingFits = FALSE} or fewer chains), and then runs; a
      sampler's \code{$setData} warns the same way. The memory read is the
      smaller of the machine's installed memory and, on Linux, the limit a
      container or a job scheduler sets on the process (its cgroup's
      \code{memory.max}, or \code{memory.limit_in_bytes} in version 1), and
      the warning says \dQuote{this process may use} that limit where it is
      the smaller. Where neither can be read there is no warning.
    }
    \item{\code{hurdle.lognormal(sigma = NULL)}}{
      A semicontinuous two-part response: a zero-part probit glued to a
      lognormal positive part. Composed from two samplers, so only
      \code{\link{bart}} fits it. \code{sigma} is the positive part's
      residual prior; the zero-part probit has a fixed unit latent scale
      and takes none.
    }
  }
}
\details{
  Which entry points accept which family:

  \tabular{lllll}{
    \strong{family} \tab \strong{bart} \tab \strong{dbarts} \tab
      \strong{dbartsSpec} \tab \strong{xbart} \cr
    \code{gaussian} \tab yes \tab yes \tab yes \tab yes \cr
    \code{student} \tab yes \tab yes \tab yes \tab no \cr
    \code{probit} \tab yes \tab yes \tab yes \tab yes \cr
    \code{logistic} \tab yes \tab yes \tab yes \tab yes \cr
    \code{aft} \tab yes \tab yes \tab yes \tab no \cr
    \code{multinomial} \tab yes \tab yes \tab yes \tab no \cr
    \code{ordinal} \tab yes \tab yes \tab yes \tab no \cr
    \code{nbinom} \tab yes \tab yes \tab yes \tab no \cr
    \code{hazard} \tab yes \tab yes \tab no \tab no \cr
    \code{hurdle.lognormal} \tab yes \tab no \tab no \tab no
  }

  A family the entry point does not fit is refused by name. See
  \code{\link{dbarts}}'s \code{family} argument for what each family
  models and what it supports.

  \subsection{Large counts}{
    Counts, numbers of trials and weights may be of any size, and a fit takes
    no longer for large ones. A \code{"logistic"}, \code{"binomial"},
    \code{"nbinom"} or \code{"multinomial"} fit draws a latent variable for
    each row. Where a row's trials, or its count plus \eqn{r}, times its
    weight, come to 100 or more, the draw is one whose time does not depend on
    their number, and a test after each sweep over the trees keeps the fit
    exact. Two things still take a time that grows with the number, up to
    about 50 nanoseconds for each trial of a row:
    \itemize{
      \item a fit whose forests have weights of their own other than 1
        (\code{$setForestWeights}), at every sweep;
      \item \code{$getLatents()}, at each read after a sweep.
    }
    Both use the draw that rows of small counts have, which is exact too.
  }

  \subsection{Very rare events}{
    The prior of a \code{"logistic"} or \code{"binomial"} fit is centered at
    a probability of one half. Where events are very rare, say one in a
    million trials, and rows are few, the trees may not come that far in the
    usual number of sweeps. Give the overall log-odds as the offset, for
    instance \code{offset = qlogis(sum(events) / sum(trials))}, and the trees
    fit only what differs from it.
  }
}
\seealso{
  \code{\link{bart}}, \code{\link{dbarts}}, \code{\link{dbartsPriors}}
}
\examples{
f <- dbartsFamilies$student(df = 4)
f

## the residual prior rides the family too
dbartsFamilies$gaussian(sigma = dbartsPriors$chisq(df = 5, quant = 0.75))

set.seed(99)
n <- 100L
x <- matrix(rnorm(n * 2L), n, 2L)
y <- x[, 1L] + rt(n, 4)

fit <- bart(
  x, y,
  family = student(df = 4),
  n.samples = 50L, n.burn = 50L, n.chains = 1L, verbose = FALSE
)
}
\keyword{datasets}
