\name{dbarts-embedding}
\alias{dbarts-embedding}
\title{Embedding dbarts In A Larger Sampler}
\description{
  Reference for using BART as a conditional model inside a Gibbs or Metropolis-Hastings scheme the
  caller writes: which channel an outer block writes, which fit it reads back, whose prior is in
  force after a swap, and how a composition is checked. The runnable set is
  \code{vignette("dbarts-as-a-component", package = "dbarts")}, six named recipes with their
  output; this page is the rule each of them applies.
}
\details{
  A \code{\linkS4class{dbartsSampler}} is created once by \code{\link{dbarts}} and then run one
  sweep at a time with \code{run(0L, 1L)}, its inputs replaced between sweeps. The fitting
  functions \code{\link{bartBT}} and \code{\link{bart}} own their own loop
  and are not the surface for this; they return fit objects, and the R modeling accessors
  (\code{\link{fitted}}, \code{\link{predict}}, \code{\link{extract}}) apply to those.

  \subsection{The channels an outer block writes}{
    Each method replaces one input in place, on every chain, taking effect at the next sweep. All
    of them are documented in \code{\link[=dbartsSampler-class]{dbartsSampler}}.

    \tabular{lll}{
      \strong{method} \tab \strong{what the outer block owns} \tab \strong{typical use} \cr
      \code{$setResponse(y)} \tab the regression target \tab a partial residual, a working response, an imputed outcome \cr
      \code{$setOffset(o)} \tab an additive term BART does not fit \tab another block's linear predictor, a fixed exposure \cr
      \code{$setWeights(w)} \tab per-observation precision, or under \code{weights.type = "frequency"} a count of identical observations \tab a Polya-Gamma precision, a variance mixture; under frequency, fractional counts such as expected memberships \cr
      \code{$setSigma(s)} \tab the residual standard deviation \tab a scale drawn elsewhere; use with \code{family = gaussian(sigma = fixed())} so the next \code{run()} does not redraw it \cr
      \code{$setPredictor(x, column)} \tab one predictor column \tab a latent covariate, an imputed predictor \cr
      \code{$setActiveRows(a)} \tab which rows enter the likelihood \tab a subset indicator drawn by another block \cr
      \code{$setLeafPrior(normal(sd = ))} \tab the leaf prior's spread \tab stating the prior a cold-start vector did not
    }

    A predictor moved per observation rather than wholesale takes
    \code{$setPredictor(x, column, forceUpdate = "partial")}, or
    \code{\link{updatePredictorPerObservationJointly}} when several samplers share the column.
    Both return a per-observation install mask, \code{FALSE} where the new value would empty a leaf
    and was rolled back; under a \code{\link{monotone}} constraint the joint form also declines a
    value that would leave a tree's leaf values out of order. \strong{That mask is part of a Metropolis accept decision, not a
    diagnostic}: a declined observation holds its old value, so the likelihood read after the call
    is its old likelihood, and treating the resulting ratio as an acceptance leaves the outer sampler's copy
    of the latent disagreeing with what the samplers hold.

    Not every channel is open on every model. A refusal is part of the model rather than a
    limitation - \code{setSigma} on a family that fixes the residual scale by definition, a
    response swap that would re-anchor a calibration stated at creation - and each names its
    reason.
  }

  \subsection{When the augmentation variables are drawn}{
    A sampler whose family augments its likelihood (the \code{probit} and \code{ordinal}
    latents, the Polya-Gamma precisions of \code{logistic}, \code{binomial} and \code{nbinom},
    the Student-t scales, an \code{aft} sampler's imputed times) draws those values at the start of
    each sweep, against the fit the previous sweep left and the inputs in force, and then draws
    its trees against them. A sweep therefore runs in this order: the augmentation variables, then
    the trees, then sigma and the other parameters. No setter draws them: \code{$setResponse},
    \code{$setOffset}, \code{$setPredictor}, \code{$setSigma}, \code{$setWeights},
    \code{$setActiveRows}, \code{$setForestBasis}, \code{$setData}, \code{$setModel} and
    \code{$setState} store what they are given, and the next sweep draws the latents against the
    change.

    Your code can update its own unknowns in two ways that are exact with this sweep:
    \itemize{
      \item Condition on the latents. Run the sampler, read \code{$getLatents()}, and draw your
      own quantity given those values.
      \item Integrate the latents out. Score a proposal with the likelihood of the response,
      \code{pnorm(f)} for \code{probit}, say, and then install what you accepted.
    }
    You may use both, but their order matters. If your code makes both kinds of update between two
    runs, the updates that read the latents come first. After an update of the other kind,
    \code{$getLatents()} returns old values until the next run. This holds for every family that
    draws latents, \code{probit} included. An update that reads the latents while targeting the
    conditional without them is not exact in any order.

    A \code{logistic}, \code{binomial} or \code{nbinom} sampler draws its latents at large shapes
    by a faster step from their last values. Once it has been changed between sweeps, every sweep
    from then on draws the latent of every row afresh, at any weight, whole or fractional. So the
    trees never fit a latent drawn before a change. The fresh draws take longer, and
    \code{\link{dbartsControl}(freshLatentsAfterChange = FALSE)} turns them off. For their cost,
    when it is safe to turn them off, and what happens to a row that leaves the likelihood and
    comes back, see \sQuote{Changing data between sweeps} in
    \code{\link[=dbartsSampler-class]{dbartsSampler}}.

    That a sweep draws its latents first is also what makes a setter call and a restore undo each other exactly:
    \code{$setWeights} with the old weights and \code{$setState} with the stored state, in either
    order, leave the sampler continuing bit for bit as one that installed the stored state under the old weights would.
  }

  \subsection{Which fit to read back}{
    Six methods report a fitted quantity and no two report the same one; the table in
    \sQuote{Reading the fit}, \code{\link[=dbartsSampler-class]{dbartsSampler}}, is authoritative.
    The rule an outer block needs: it conditions on \eqn{f(x_i)}{f(x_i)}, so it reads
    \code{$getFitsWithoutOffset()} and adds back whatever offset it installed.
    \code{run()$train} reports the same location with the offset folded in. The location latent
    of \code{"probit"}, \code{"ordinal"} and \code{"aft"} that \code{$getLatents()} reports is on
    that same offset-inclusive scale, \eqn{z = f(x) + o + e}{z = f(x) + o + e}, so
    the difference \code{z - train} is the residual \eqn{e}{e}, which carries none of the offset's
    signal. A block that owns the offset regresses \code{z - $getFitsWithoutOffset()}; used the
    other way, the offset reaches it as a coefficient shrunk toward zero rather than as an error.
    The latent of \code{"logistic"}, \code{"nbinom"} and a Student-t residual distribution is a
    precision, a location at no scale, with no offset in it; \code{\link{dbartsWorkingResponse}}
    gives the offset-free working response for any of them.

    \code{$getLatents()} returns the values the last sweep's trees were drawn from, so after a run
    it and \code{$getFitsWithoutOffset()} are a joint draw, the latent being the value the fit was
    drawn from. Between a setter and the next run it returns the values from before the setter
    (\code{$setData} keeps a \code{logistic} or \code{nbinom} row's where the number of rows is
    unchanged and otherwise starts them as creation does, an ordinal or negative-binomial sampler
    from the kept cutpoints or shape, and an \code{aft} \code{$setResponse}
    leaves a censored row at its new bound), not values drawn against the change; the next sweep
    draws them afresh. A \code{logistic}, \code{binomial} or \code{nbinom} row of shape 100 or more
    is fitted without a latent, and the first \code{$getLatents()} after the run draws its value
    given the fit, so the two are a joint draw all the same; at a shape of a million that takes up
    to about 50 milliseconds a row, and the time grows with the shape.
  }

  \subsection{Whose prior is in force}{
    The leaf prior is calibrated once, at creation, from the response the sampler was built on. A
    per-sweep \code{setResponse} deliberately does \emph{not} re-anchor it (\code{updateScale =
    FALSE}, the default), so that the sweeps are comparable - which also means a sampler built on a
    cold-start vector keeps that vector's range as its prior scale for the whole run, and its midrange
    as the prior's center (read back as \code{$getLeafPrior()$prior.mean}). State the
    prior instead of inheriting it: \code{leaf.prior = normal(sd = )} at creation (see
    \code{\link{dbartsPriors}}), or \code{$setLeafPrior(normal(sd = ))} afterward, with
    \code{$getLeafPrior()} reporting what is actually in force. Or state the range itself:
    \code{$setResponseRange(c(lower, upper))} sets the prior's center and scale by it, whatever the
    response is then, and the sampler keeps it. A caller whose rows enter and leave the
    likelihood asks for the scale to be taken again from the rows then in with \code{updateScale = TRUE}
    on \code{$setWeights} or \code{$setActiveRows}, in burn-in only, and a \code{linear}
    leaf's covariate center and scale with \code{updateStandardization = TRUE} on the same
    call; \code{FALSE} after burn-in holds both, so every kept draw comes from one prior (see
    \code{\link[=dbartsSampler-class]{updateStandardization}}). A named sd is absolute: a
    channel that does re-anchor the transform leaves it where it was.

    A decomposition across \eqn{K}{K} samplers needs the same care in the other direction. Each
    carries a prior sized for the whole of \eqn{f}{f}, so their sum has \eqn{\sqrt{K}}{sqrt(K)}
    times the prior standard deviation one sampler would have; dividing each
    \code{prior.sd} by \eqn{\sqrt{K}}{sqrt(K)} restates them as shares of one budget.
  }

  \subsection{The seeding contract}{
    The value in force during a sweep is the one installed before it. Create the sampler with the
    outer block's initial value already in place, and write the channel before \code{run}, never
    after: a sweep run against a stale offset, weight or response has drawn from the wrong
    conditional and nothing later reports it. The mutators store the state after
    each write when \code{control@updateState} is \code{TRUE}, the default, so a sampler driven a
    sweep at a time is built with \code{dbartsControl(updateState = FALSE)}, as the vignette's
    recipes are; a per-sweep write then costs nothing beyond the write itself.
  }

  \subsection{Augmentation written in R}{
    The per-observation augmentation a non-gaussian sampler runs internally is callable directly:
    \code{\link{dbartsDrawLatents}} draws the latent at a supplied fit and
    \code{\link[=dbartsDrawLatents]{dbartsWorkingResponse}} turns it into the quantity the outer sampler
    regresses on. An outer sampler that needs the latent for its own blocks runs the step itself over a
    gaussian sampler with \code{family = gaussian(sigma = fixed(1))}, rather than reimplementing the family.
    Their \code{fit} argument is offset-free, as \code{$getFitsWithoutOffset()} reports it.
  }

  \subsection{Driving it from compiled code}{
    A package that runs its outer block in C or C++ declares \code{LinkingTo: dbarts} and
    includes \file{dbarts/dbarts.h}, the flat C API. Its handle comes from either of two places.
    \code{dbarts_sampler_create} makes a sampler from a C struct that states the data, the family, the
    priors and the seed, for a model of one forest with constant leaves; the caller ends it with
    \code{dbarts_sampler_destroy}. Or the package builds the sampler in R, which takes every model,
    and reads the handle out of that object's external pointer with
    \code{R_ExternalPtrAddr} (\code{$getPointer()} is what hands the pointer down). \code{\link{dbarts}}
    takes a formula or a matrix, not a model object, so a consumer starting from its own
    already-built \code{(control, model, data)} triple (\code{\link{dbartsSpec}} resolves one
    without constructing a sampler) builds the sampler instead with
    \code{methods::new("dbartsSampler", control, model, data)}, then calls \code{$getPointer()}
    on the result. Rows to switch off from the start go to \code{dbartsSpec(active = )}. The header names
    no R type; the handle is the whole boundary.

    The handle of an R object is valid until the R object is garbage collected or replaces its pointer, which it
    does whenever it re-creates its engine from a stored state - after a \code{\link{load}}, or
    after \code{$setState}. Re-read the handle after any such restore, and keep the R object
    reachable for as long as the C side holds one.

    What the header reaches is the per-sweep loop: \code{dbarts_sampler_run} into caller-owned
    buffers, the conditioning channels \code{setResponse}, \code{setOffset} and
    \code{setSigma}, the test rows' offset (\code{setTestOffset}), \code{getLatents}, \code{predict},
    tree storage and printing, and the residual standard deviations (\code{getSigmas}).
    One call, \code{dbarts_sampler_getInfo}, fills a
    struct with what the outer sampler sizes its buffers from: the numbers of observations, chains,
    forests and stored draws, the widths of a multinomial or multi-forest sampler's fits and split
    counts, the family, and whether \code{k} is drawn.

    Every function that takes a sampler returns a status, 0 when all went well, positive when it did
    with a note, and negative when it failed; \code{dbarts_lastErrorMessage()} then says why. None of
    them raises an R error of its own: a package called from R hands the status to
    \code{DBARTS_R_CHECK}, which raises the message as one. Two errors can still come out of
    \code{dbarts_sampler_run}: one that a draw callback raises itself, and a warning after the run
    that the session turns into an error, as \code{options(warn = 2)} does. A package that calls
    through the header's stubs is warned, when it is compiled, of a status it does not look at; only
    \code{dbarts_sampler_destroy}'s may be ignored.
    An interrupt ends a run, a prediction or a draw of the trees from their prior with
    \code{DBARTS_INTERRUPTED}, which \code{DBARTS_R_CHECK} raises as R's interrupt condition (not an
    error: \code{try()} lets it through). The sampler stays usable, the results of that call are to
    be discarded, and a pass over the trees is possibly partly applied. A run also warns of a slow monotone leaf-order count once
    per sampler. Everything else in the table above - the
    predictor and weight channels, the active-row mask, the state round trip, tree extraction, the
    multi-forest surface - is an R method on the same object, and the two views drive one engine.
    The setters COPY what they are handed into buffers the sampler owns, so the
    caller's array is free the moment the call returns and conditioning on new values means
    calling the setter again rather than writing through the array.
  }

  \subsection{Checking a composition}{
    Recovering a known truth on one simulated data set is weak evidence.
    \code{\link{dbartsValidateComposition}} runs simulation-based calibration over the composed
    one-sweep step and reports, per scalar functional, whether the kernel targets the posterior the
    stated prior and likelihood imply. It catches the defect class in which a posterior mean is
    reported where a draw belongs.
  }
}
\seealso{
  \code{\link[=dbartsSampler-class]{dbartsSampler}} for every method named here,
  \code{\link{dbarts}} for creating one, \code{\link{dbartsAugmentation}} for the augmentation
  helpers, \code{\link{dbartsValidateComposition}} for the calibration check,
  \code{\link{updatePredictorPerObservationJointly}} for the shared-predictor sweep, and
  \code{\link{samplePriorPredictive}} for inspecting a prior before fitting.
}
\examples{
## a logistic model with a random intercept per group, at fractional
## weights: each iteration runs one sweep, then draws every group's
## intercept u from its normal conditional given the Polya-Gamma latents
## and the trees' fit, and installs it as the offset
set.seed(0)
n <- 120L
groups <- 6L
tau <- 1
g <- rep(seq_len(groups), length.out = n)
x <- matrix(runif(n * 2L), n)
y <- rbinom(n, 1L, plogis(2 * x[, 1L] - 1 + rnorm(groups, 0, tau)[g]))
w <- runif(n, 0.2, 0.8)
kappa <- w * (y - 0.5)
u <- rep(0, groups)
sampler <- dbarts(
  x, y, weights = w, offset = u[g], family = "logistic", n.trees = 25L,
  control = dbartsControl(n.chains = 1L, n.threads = 1L, updateState = FALSE)
)
uDraws <- matrix(NA_real_, 200L, groups)
for (i in seq_len(nrow(uDraws))) {
  sampler$run(0L, 1L)
  omega <- sampler$getLatents()
  f <- sampler$getFitsWithoutOffset()[, 1L]
  v <- 1 / (1 / tau^2 + tapply(omega, g, sum))
  u <- rnorm(groups, v * tapply(kappa - omega * f, g, sum), sqrt(v))
  sampler$setOffset(u[g])
  uDraws[i, ] <- u
}
## posterior means of the intercepts, after 100 iterations of burn-in
colMeans(uDraws[-(1:100), ])
}
\keyword{documentation}
