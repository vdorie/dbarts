# predict, extract, fitted, and residuals methods for bart and the
# multinomial, ordinal, nbinom, and hurdle fit objects

extract <- function(object, ...) UseMethod("extract")

# What a fit is, read off its descriptors rather than off which draw
# channels a run happened to keep. $family is the family as specified; the
# engine family its link and likelihood follow is looked up from it below, so
# a family this table does not name stops rather than taking some default
# link. A fit saved by dbarts 0.9-x carries no family element, and in that
# release only a gaussian fit drew sigma, so the fallback in fitFamily is the
# one place a channel's presence still decides anything.
familyEngineTokens <- c(
  gaussian = "gaussian",
  student = "gaussian",
  probit = "probit",
  logistic = "logistic",
  aft = "aft",
  hazard.probit = "probit",
  hazard.logistic = "logistic",
  multinomial = "multinomial",
  ordinal = "ordinal",
  nbinom = "nbinom",
  hurdle.lognormal = "hurdle.lognormal"
)

fitFamily <- function(object) {
  family <- object[["family"]]
  if (!is.null(family)) {
    return(family)
  }
  if (is.null(object[["sigma"]])) "probit" else "gaussian"
}

fitEngineFamily <- function(object) {
  family <- fitFamily(object)
  engine <- familyEngineTokens[family]
  if (is.na(engine)) {
    stop("fit has an unknown family '", family, "'")
  }
  unname(engine)
}

fitIsBinary <- function(object) {
  fitEngineFamily(object) %in% c("probit", "logistic")
}

# a logistic fit to successes and failures, its response an n x 2 matrix
fitIsBinomial <- function(object) {
  identical(fitEngineFamily(object), "logistic") &&
    length(dim(object[["y"]])) == 2L
}

# a binomial fit's response as each type reads it: the successes for the
# draws, which are counts, and otherwise the observed proportion, 0 at a row
# of no trials, as glm reads a row of weight 0
binomialObserved <- function(y, type) {
  if (identical(type, "ppd")) {
    return(as.double(y[, 1L]))
  }
  trials <- rowSums(y)
  ifelse(trials > 0, y[, 1L] / pmax(trials, 1), 0)
}

# The trials new rows of a count fit carry (dec-B638, dec-B741): the fit's
# response expression, as its formula wrote it, evaluated on the columns of
# 'newdata' to a matrix of 'width' columns of non-negative whole numbers,
# whose row totals are the trials. Where a variable the expression reads is
# absent from newdata, or missing at a row, the expression is evaluated with
# it at each of four probe values, and a row whose total is the same at every
# one takes that total (dec-B734): cbind(k, n - k) reads n without k, while
# cbind(k, f) without k does not. A row whose total moves is NA, its
# na.action's to answer as a missing weight's is (dec-B641); NULL where every
# row is, the rows then drawing one trial. The columns of newdata the
# expression reads ride along as the attribute "columns", for a refusal, which
# names no column newdata lacks. 'response' is the
# one-sided formula a fit records, 'what' names its counts in a refusal and
# 'argument' the new data.
countNewDataTrials <- function(
  response,
  newdata,
  width,
  what,
  argument = "newdata"
) {
  numRows <- if (is.null(response)) 0L else numNewRows(newdata)
  if (numRows == 0L) {
    return(NULL)
  }
  own <- atOwn(newdata, "trials")
  if (!is.null(own)) {
    return(own[[1L]])
  }
  expression <- response[[2L]]
  columns <- all.vars(expression)
  newdata <- readColumns(newdata, columns)
  present <- intersect(columns, names(newdata))
  prefix <- paste0("'", argument, "': ")
  # a character or factor column is not a count, as at fit time, and is
  # refused before arithmetic on it can warn
  unknown <- rep_len(length(present) < length(columns), numRows)
  for (name in present) {
    column <- newdata[[name]]
    if (is.factor(column) || is.character(column)) {
      stop(prefix, what, " must be numeric", call. = FALSE)
    }
    unknown <- unknown |
      if (is.matrix(column)) rowSums(is.na(column)) > 0L else is.na(column)
  }
  probes <- countProbeValues(length(columns))
  rounds <- lapply(seq_len(nrow(probes)), function(round) {
    probed <- newdata
    for (index in seq_along(columns)) {
      name <- columns[[index]]
      value <- probes[round, index]
      if (name %in% present) {
        probed[[name]][is.na(probed[[name]])] <- value
      } else {
        probed[[name]] <- rep_len(value, numRows)
      }
    }
    value <- tryCatch(
      eval(expression, probed, environment(response)),
      error = function(e) NULL
    )
    if (!is.matrix(value) || ncol(value) != width || nrow(value) != numRows) {
      return(NULL)
    }
    value
  })
  if (any(vapply(rounds, is.null, NA))) {
    if (length(present) == length(columns) && length(columns) > 0L) {
      stop(
        prefix,
        "the response '",
        deparse1(expression),
        "' does not give ",
        width,
        " columns of counts",
        call. = FALSE
      )
    }
    return(NULL)
  }
  # a row no probe reached reads the same in every round; its counts are the
  # data's and are held to what a fit's are
  counts <- rounds[[1L]]
  counts[unknown, ] <- NA
  trials <- as.double(rowSums(validateCounts(counts, what, prefix)))
  totals <- matrix(vapply(rounds, rowSums, numeric(numRows)), numRows)
  recovered <- unknown &
    apply(totals, 1L, function(total) !anyNA(total) && all(total == total[1L]))
  if (any(recovered)) {
    implied <- matrix(NA_real_, numRows, 1L)
    implied[recovered, 1L] <- totals[recovered, 1L]
    trials[recovered] <- validateCounts(implied, what, prefix)[recovered, 1L]
  }
  if (all(is.na(trials))) {
    return(NULL)
  }
  structure(trials, columns = present)
}

# The values countNewDataTrials probes a count expression's unknown variables
# at, a round per row and a variable per column: distinct primes, so a total
# that moves with an unknown variable is not read as constant by the
# coincidence two values could give.
countProbeValues <- function(numVariables, numRounds = 4L) {
  primes <- integer(0L)
  candidate <- 101L
  while (length(primes) < numVariables * numRounds) {
    if (all(candidate %% seq.int(2L, floor(sqrt(candidate))) != 0L)) {
      primes <- c(primes, candidate)
    }
    candidate <- candidate + 1L
  }
  matrix(as.double(primes), numRounds, numVariables)
}

# The subject and verb a refusal of a count fit's new rows missing a count
# opens with (dec-B641): the columns of the new data its response expression
# reads.
countTrialsMissingSubject <- function(trials) {
  columns <- attr(trials, "columns")
  paste0(
    if (length(columns) > 1L) {
      "the response columns "
    } else {
      "the response column "
    },
    quotedNameList(columns),
    if (length(columns) > 1L) " have" else " has"
  )
}

# a family with a residual distribution, and so the resid.scale descriptor
fitHasResidual <- function(object) {
  fitEngineFamily(object) %in% c("gaussian", "aft")
}

# the residual distribution's shape, which the family fixes
fitIsStudent <- function(object) {
  identical(fitFamily(object), "student")
}

fitIsHazard <- function(object) {
  fitFamily(object) %in% c("hazard.probit", "hazard.logistic")
}

fitIsHeteroscedastic <- function(object) {
  identical(object[["resid.scale"]], "forest")
}

# whether type = "survival" has curves to give: the fits to survival times
fitHasSurvivalCurves <- function(object) {
  fitIsHazard(object) || identical(fitFamily(object), "aft")
}

# the 'type's of a method that this fit answers, "survival" being one only on
# a fit with curves: elsewhere it is refused as any other wrong type is
typesOfFit <- function(object, types) {
  if (fitHasSurvivalCurves(object)) types else setdiff(types, "survival")
}

# 'times' given with a type that has no use for them
refuseTimesOutsideSurvival <- function(type, times) {
  if (type != "survival" && !is.null(times)) {
    stop(
      "type = \"",
      type,
      "\" does not support 'times': only type = \"survival\" is evaluated ",
      "at times"
    )
  }
  invisible(NULL)
}

fitNumForests <- function(object) {
  if (is.null(object[["n.forests"]])) 1L else object[["n.forests"]]
}

# extract's model- and predictor-level types (sigma, k, shape,
# thresholds, varcount) refuse a caller-supplied 'sample' by name
refuseSampleOnModelType <- function(type, sampleSupplied) {
  if (sampleSupplied) {
    stop(
      "'sample' is not used when type = \"",
      type,
      "\": it is not per-observation"
    )
  }
}

# the family as specified: the resolved family object, with its settings
family.bart <- function(object, ...) {
  familySpec <- object[["family.spec"]]
  if (is.null(familySpec)) {
    familySpec <- newValidated("dbartsFamily", token = fitFamily(object))
  }
  familySpec
}
family.bartMultinomial <- family.bart
family.bartOrdinal <- family.bart
family.bartNegbin <- family.bart
family.bartHurdle <- family.bart

# stats' accessors, as an lm or glm fit answers them. sigma is the posterior
# mean of the residual sd, 1 on a family with none (extract(type = "sigma")'s
# reading), a student fit's t scale; a variance forest's scale is per row, so
# no one number stands for it. nobs counts the rows in the likelihood: those kept, less any a 0
# weight or a 0/1 weight's mask takes out.
sigma.bart <- function(object, ...) {
  warnUnusedDots(list(...), "sigma", class(object)[1L])
  if (fitIsHeteroscedastic(object) || !is.null(object[["s.train"]])) {
    stop(
      "a fit with a variance forest has no single residual sd; see ",
      "extract(fit, type = \"sigma\")",
      call. = FALSE
    )
  }
  mean(extract(object, type = "sigma"))
}
sigma.bartMultinomial <- sigma.bart
sigma.bartOrdinal <- sigma.bart
sigma.bartNegbin <- sigma.bart
sigma.bartHurdle <- sigma.bart

# a fit's rows in the likelihood, read from the weights and the active-row
# mask it stores, each where it has one value per response row
fitRowsInLikelihood <- function(object) {
  n <- NROW(object[["y"]])
  perRow <- function(value) if (length(value) == n) value
  rowsInLikelihood(perRow(object[["weights"]]), perRow(object[["active"]]), n)
}

nobs.bart <- function(object, ...) {
  warnUnusedDots(list(...), "nobs", class(object)[1L])
  sum(fitRowsInLikelihood(object))
}
nobs.bartMultinomial <- nobs.bart
nobs.bartOrdinal <- nobs.bart
nobs.bartNegbin <- nobs.bart
nobs.bartHurdle <- nobs.bart

# latent-scale draws to probabilities for a binary fit, by its link
probabilityFromLatents <- function(latents, object) {
  switch(
    fitEngineFamily(object),
    probit = pnorm(latents),
    logistic = plogis(latents),
    stop("fit's family '", fitFamily(object), "' has no binary link")
  )
}

# A heteroscedastic fit's residual scale is the per-observation surface s(x),
# stored - like the draw channels it is laid
# out as - either combined or split. This normalizes whichever storage the fit
# used to the split, chain-fastest layout, so as.vector() on it enumerates
# draws in the order as.vector() on the split fits does and the two pair
# element for element. s(x) is already on the response scale (the working
# surface times the response range), so it is the fit's whole residual scale:
# a heteroscedastic fit carries no scalar sigma to scale. NULL passes through,
# marking a homoscedastic fit, whose scale is its scalar sigma.
heteroscedasticScale <- function(s, n.chains) {
  if (is.null(s)) NULL else combineOrUncombineChains(s, n.chains, FALSE)
}

# per-draw, per-observation log-likelihood of the stored training response.
# ev enters with chains split ((n.chains x) n.samples x n.obs), so that
# as.vector(ev) enumerates draws chain-fastest. A scalar-per-draw field
# (sigma, resid.df) may be STORED combined (a flat, chain-major vector -
# chain 1's whole run, then chain 2's, ...) or split ((n.chains x)
# n.samples matrix, chain-fastest); chainFastest below normalizes either
# storage to the split matrix, so as.vector() on it always yields the
# chain-fastest order ev's own as.vector() does, and the two pair by plain
# recycling regardless of how the fit itself was combined. Dispatch is on
# object$family, not on the presence of sigma, so a new family cannot
# silently reuse a formula that does not fit it (an aft fit has non-null
# sigma but is not gaussian): gaussian evaluates the normal density with
# weights as precision (y | x ~ N(f(x), sigma^2 / w)), or under
# weights.type = "frequency" as counts, w times the log density of one
# observation, and a student() residual distribution the t marginal at the
# same location and scale; probit and logistic the bernoulli mass on the y scale, weights being
# trial counts for logistic and 0/1 membership for probit; aft the log density
# for events and the log survival tail for right-censored rows, mirroring the
# engine's AFTResponse::computeLogLikelihood. Any other family errors rather
# than reporting a wrong number. A row out of the likelihood, of weight 0 or
# taken out of the data set by an installed active-row mask, reports NaN
# whatever the family, as the engine's own channel does. A heteroscedastic gaussian or aft fit scores at its
# own per-observation s(x) instead of the scalar (heteroscedasticScale below).
pointwiseLogLikelihood <- function(object, ev) {
  y <- object[["y"]]
  if (is.null(y)) {
    stop(
      "cannot compute the log-likelihood; fit does not store the training response"
    )
  }
  family <- fitEngineFamily(object)
  weights <- object[["weights"]]
  n.draws <- length(ev) %/% NROW(y)
  # a binomial row's successes in its trials
  trials <- NULL
  if (fitIsBinomial(object)) {
    trials <- rep(as.double(rowSums(y)), each = n.draws)
    y <- y[, 1L]
  }
  y <- rep(y, each = n.draws)
  n.chains <- fitNChains(object)
  chainFastest <- function(x) {
    if (is.null(dim(x))) uncombineChains(as.vector(x), n.chains) else x
  }

  if (identical(family, "gaussian")) {
    # the family fixes the residual distribution. A student() fit scores the
    # MARGINAL t density - the observation-level likelihood loo/waic are
    # defined on, and the density the engine itself reports - rather than the
    # gaussian working likelihood conditional on the latent precisions, which
    # is a different quantity.
    isStudent <- fitIsStudent(object)
    # s(x) is one value per draw AND observation, so it pairs with ev directly
    # rather than recycling across the observation margin as sigma does; a
    # length mismatch means the two channels were not written by the same run
    s <- heteroscedasticScale(object[["s.train"]], n.chains)
    sd <- if (is.null(s)) {
      heldOrDrawnVec(object, "sigma", n.chains, length(ev))
    } else if (length(s) != length(ev)) {
      stop("the fit's 's.train' draws do not match its fitted draws")
    } else {
      as.vector(s)
    }
    # under frequency a row of weight w is w observations of one density,
    # whose log is taken w times, below
    counted <- identical(object[["weights.type"]], "frequency")
    if (!is.null(weights) && !counted) {
      sd <- sd / rep(sqrt(weights), each = n.draws)
    }
    if (isStudent) {
      # sigma is the CONDITIONAL scale under the scale mixture, so the marginal
      # is a location-scale t_nu with that scale: sqrt(w) (y - f(x)) / sigma ~
      # t_nu. The df is one scalar per draw, as sigma is, so it pairs by the
      # same recycling.
      df <- object[["resid.df"]]
      if (is.null(df)) {
        stop(
          "cannot compute the log-likelihood; fit does not store the per-draw residual degrees of freedom"
        )
      }
      df <- rep_len(as.vector(chainFastest(df)), length(ev))
      result <- dt((y - as.vector(ev)) / sd, df, log = TRUE) - log(sd)
    } else {
      result <- dnorm(y, as.vector(ev), sd, log = TRUE)
    }
    if (!is.null(weights) && counted) {
      result <- rep(weights, each = n.draws) * result
    }
    # a zero-weight row is not in the model, so the channel flags it as
    # unavailable rather than reporting the -Inf an infinite sd would give
    if (!is.null(weights)) {
      result[rep(weights, each = n.draws) == 0] <- NaN
    }
  } else if (identical(family, "probit") || identical(family, "logistic")) {
    # a binomial row's density includes its binomial coefficient, as glm's
    # logLik does, and a row of no trials is certain, 0
    result <- dbinom(
      y,
      if (is.null(trials)) 1L else trials,
      as.vector(ev),
      log = TRUE
    )
    # a logistic weight counts copies of its row; a probit one is membership,
    # whose rows out are set below
    if (!is.null(weights) && identical(family, "logistic")) {
      result <- rep(weights, each = n.draws) * result
    }
  } else if (identical(family, "aft")) {
    status <- object[["status"]]
    if (is.null(status)) {
      stop(
        "cannot compute the aft log-likelihood; fit does not store the censoring status"
      )
    }
    # the residual scale and y are on the log-time scale (y is log event time
    # for an event, log censoring time for a censored row); events keep the
    # normal density, censored rows take the log upper survival tail
    # log P(log T > log C). A heteroscedastic aft fit's scale is per draw AND
    # per observation, so it pairs with ev directly where the scalar sigma
    # recycles - the gaussian branch's split, under the same length check
    s <- heteroscedasticScale(object[["s.train"]], n.chains)
    sd <- if (is.null(s)) {
      heldOrDrawnVec(object, "sigma", n.chains, length(ev))
    } else if (length(s) != length(ev)) {
      stop("the fit's 's.train' draws do not match its fitted draws")
    } else {
      as.vector(s)
    }
    location <- as.vector(ev)
    result <- dnorm(y, location, sd, log = TRUE)
    censored <- rep(status, each = n.draws) == 0
    result[censored] <- pnorm(
      y[censored],
      location[censored],
      sd[censored],
      lower.tail = FALSE,
      log.p = TRUE
    )
  } else {
    stop(
      "family '",
      if (is.null(family)) "NULL" else family,
      "' does not support the log-likelihood"
    )
  }
  # a row out of the likelihood - of weight 0, or one the active-row mask
  # takes out of the data set - is not in the model and has no likelihood to
  # report, so the channel gives NaN there rather than the finite value the
  # row's fit would still yield. That is the engine's own convention on this
  # channel, and the gaussian branch's zero-weight rule above is the same
  # statement through the other channel.
  out <- !fitRowsInLikelihood(object)
  if (any(out)) {
    result[rep(out, each = n.draws)] <- NaN
  }
  array(result, dim(ev), dimnames(ev))
}

# per-observation posterior summary for the interval-returning generics: est
# (the posterior mean) plus a symmetric ci.level credible band from the draw
# quantiles, pooled over every margin except the trailing 'trailing' ones
# (observations are the sole trailing margin for the bart-family generics, as
# in the mean path). The interval KIND follows the caller's type: "ev" gives a
# credible interval for E[Y|x] (a probability for binary), "ppd" a prediction
# interval that also carries the residual noise, and "bart" a credible
# interval on the latent scale. A K-widened channel (a category-probability
# draw) keeps K as a second trailing margin (trailing = 2) instead of pooling
# across categories, which would average incomparable probabilities; the
# result is then an array with est/ci.lower/ci.upper on a new trailing margin
# rather than a 3-column matrix, since a plain matrix cannot carry both an
# observation and a category index.
posteriorInterval <- function(draws, ci.level, trailing = 1L) {
  if (
    !is.numeric(ci.level) ||
      length(ci.level) != 1L ||
      is.na(ci.level) ||
      ci.level <= 0 ||
      ci.level >= 1
  ) {
    stop("'ci.level' must be a single number in (0, 1)")
  }
  probs <- c((1 - ci.level) / 2, 1 - (1 - ci.level) / 2)
  if (is.null(dim(draws))) {
    result <- matrix(
      c(mean(draws), quantile(draws, probs, names = FALSE)),
      nrow = 1L
    )
    colnames(result) <- c("est", "ci.lower", "ci.upper")
    return(result)
  }
  d <- dim(draws)
  keepAxes <- seq.int(length(d) - trailing + 1L, length(d))
  est <- channelMeans(draws, trailing)
  # an observation with no draws to speak of, a posterior predictive row held
  # out at weight 0, has NA for its band as for its mean
  bounds <- apply(
    draws,
    keepAxes,
    function(v) {
      if (all(is.na(v))) {
        rep(NA_real_, length(probs))
      } else {
        quantile(v, probs = probs, names = FALSE)
      }
    }
  )
  if (trailing == 1L) {
    result <- cbind(est, bounds[1L, ], bounds[2L, ])
    colnames(result) <- c("est", "ci.lower", "ci.upper")
    return(result)
  }
  result <- array(
    c(as.vector(est), as.vector(bounds[1L, , ]), as.vector(bounds[2L, , ])),
    dim = c(dim(est), 3L)
  )
  dn <- dimnames(est)
  dimnames(result) <- c(
    if (is.null(dn)) rep(list(NULL), length(dim(est))) else dn,
    list(c("est", "ci.lower", "ci.upper"))
  )
  result
}

## Adds a length-1 leading margin to 'x' (dec-A79: extract and predict keep a
## chain dimension of length 1 on a one-chain fit under combineChains =
## FALSE, where a one-chain fit's own storage carries none to begin with).
## A vector becomes a 1 x length matrix; an array of any other rank gains a
## leading dimension. Either way 'x's own dimnames ride the old margins, a
## vector's own names among them, since assigning 'dim' would otherwise drop
## them.
addChainDimension <- function(x) {
  d <- dim(x)
  if (is.null(d)) {
    nms <- names(x)
    x <- array(x, c(1L, length(x)))
    if (!is.null(nms)) {
      dimnames(x) <- list(NULL, nms)
    }
    return(x)
  }
  dn <- dimnames(x)
  x <- array(x, c(1L, d))
  if (!is.null(dn)) {
    dimnames(x) <- c(list(NULL), dn)
  }
  x
}

## The inverse of addChainDimension: drops the leading length-1 margin 'x' is
## known to carry.
dropChainDimension <- function(x) {
  d <- dim(x)[-1L]
  dn <- dimnames(x)
  if (length(d) <= 1L) {
    nms <- if (!is.null(dn)) dn[[2L]] else NULL
    x <- as.vector(x)
    if (!is.null(nms)) {
      names(x) <- nms
    }
    return(x)
  }
  dim(x) <- d
  if (!is.null(dn)) {
    dimnames(x) <- dn[-1L]
  }
  x
}

# A method's combineChains, checked as bart() checks its own.
checkCombineChains <- function(combineChains) {
  checkFlag(combineChains, "combineChains")
}

combineOrUncombineChains <- function(x, n.chains, combine) {
  if (length(dim(x)) > 2L && combine) {
    x <- combineChains(x)
  } else if (length(dim(x)) == 2L && !combine) {
    x <- if (n.chains > 1L) {
      uncombineChains(x, n.chains)
    } else {
      addChainDimension(x)
    }
  }
  x
}

# combineOrUncombineChains for a scalar-per-draw field (sigma, k, shape):
# combined is a chain-major vector, uncombined a chains x samples matrix (a
# 1 x samples one at one chain, dec-A79)
reshapeScalarChannel <- function(x, n.chains, combine) {
  if (is.null(dim(x))) {
    if (combine) {
      x
    } else if (n.chains > 1L) {
      uncombineChains(x, n.chains)
    } else {
      addChainDimension(x)
    }
  } else {
    if (combine) as.vector(t(x)) else x
  }
}

## convertSamplesFromDbartsToBart, keeping a one-chain fit's chain margin
## under combineChains = FALSE (dec-A79), for predict's own per-call reshape
## of fresh engine output. convertSamplesFromDbartsToBart itself is
## untouched: R/bart.R's packaging calls pass the fit's own combineChains,
## and a fit's stored fields never gain this margin on their own.
convertSamplesForCaller <- function(samples, n.chains, combineChains) {
  x <- convertSamplesFromDbartsToBart(samples, n.chains, combineChains)
  if (combineChains || n.chains > 1L) x else addChainDimension(x)
}

# The per-call worker count for a saved-tree replay. The engine partitions by
# (chain, draw) and reduces nothing across workers, so this moves no value; it
# is refused rather than floored because a zero, a negative, an NA or a
# non-numeric is a caller mistake, and the offending value is echoed so which
# call carried it is visible. Every predict method takes it as its LAST
# positional formal, so the argument a caller is most likely to supply by
# position - 'type' - stays third on every one of them.
validatePredictThreads <- function(n.threads) {
  if (
    !is.numeric(n.threads) ||
      length(n.threads) != 1L ||
      is.na(n.threads) ||
      n.threads < 1L ||
      n.threads != round(n.threads)
  ) {
    stop(
      "'n.threads' must be a single positive integer, not ",
      deparse(n.threads)[1L]
    )
  }
  as.integer(n.threads)
}

# One offset spelling is live across every predict method - 'offset'. The
# fit-time channels keep 'offset.test' (dbartsData, bart2, and the
# sampler's own $predict), so a caller carrying that name here would otherwise
# vanish into '...' with the offset silently dropped instead of applied.
predictOffsetUnusedArgs <- list(
  offset.test = "this fit's out-of-sample offset argument is named 'offset'"
)

# predict and extract(type = "trees") read the fit's SAVED trees, so a fit
# kept without them has nothing to read. The message names the one argument
# that keeps them rather than restating the condition.
refuseWithoutTrees <- function(what, keepTrees = "keepTrees") {
  stop(
    what,
    " requires the fit's saved trees; refit with ",
    keepTrees,
    " = TRUE",
    testRowsInstead(keepTrees)
  )
}

# The other way to predictions at rows known when fitting; bartBT's 'x.test'
# takes no at().
testRowsInstead <- function(keepTrees = "keepTrees") {
  if (keepTrees == "keepTrees") {
    paste0(
      ", or ask for the rows when fitting with 'test', as in ",
      "test = at(z = 1 - z)"
    )
  }
}

# bartBT spells it 'keeptrees', bart 'keepTrees'. A fit kept with
# keepCall = FALSE stores no call and names neither, so it takes bart's
# spelling, which is the surface such a fit most likely came from.
bartKeepTreesArgument <- function(object) {
  if (callName(object[["call"]]) == "bartBT") "keeptrees" else "keepTrees"
}

# An offset shifts the latent at rows the sampler never saw, and a hurdle fit
# replays its trees with no offset channel at all, so either spelling would be
# dropped rather than applied.
noPredictOffsetReason <- paste0(
  "this fit has no out-of-sample offset channel; predict replays the ",
  "offset-free surface"
)
predictNoOffsetUnusedArgs <- list(
  offset = noPredictOffsetReason,
  offset.test = noPredictOffsetReason
)

# 'offset' occupies the same slot on all six predict methods so the argument
# order is uniform in position and not merely in relative order; the family
# with no offset channel takes it as a formal and refuses a non-NULL value with
# the same wording it would carry out of '...'.
refusePredictOffsetChannel <- function(offset, class) {
  if (!is.null(offset)) {
    refuseUnusedGenericArgs(
      list(offset = offset),
      "predict",
      class,
      predictNoOffsetUnusedArgs
    )
  }
  invisible(NULL)
}

# An offset is a number per row, or a matrix of them; a logical or character
# value would be coerced silently into one (TRUE an offset of 1), so it is
# refused by name. A missing scalar stays for the refusals that name it.
refuseNonNumericOffset <- function(offset) {
  offset <- ordinaryValues(offset)
  if (
    is.null(offset) ||
      is.numeric(offset) ||
      (is.logical(offset) && all(is.na(offset))) ||
      (is.data.frame(offset) && all(vapply(offset, is.numeric, logical(1L))))
  ) {
    return(invisible(NULL))
  }
  stop("'offset' must be numeric", call. = FALSE)
}

# The offset predict applies at newdata, as predict.lm forms it: the fit's
# 'offset' argument and offset() terms evaluated there, plus the caller's
# 'offset'. An argument with no value there (evaluateOffsetArgument), as a
# plain vector, which is the training rows' own, is refused unless the caller
# gives 'offset' for these rows, which then stands in for it.
predictTermOffset <- function(data, newdata, offset, caller = "predict") {
  if (missing(newdata) || is.null(newdata)) {
    return(offset)
  }
  own <- atOwn(newdata, "offset")
  if (!is.null(own)) {
    return(own[[1L]])
  }
  offset <- valuePerRow(offset, "offset", numNewRows(newdata))
  argument <- evaluateOffsetArgument(dataWritten(data, "offset"), newdata)
  if (isFALSE(argument)) {
    if (is.null(offset)) {
      refuseOffsetElsewhere(
        dataWritten(data, "offset"),
        "newdata",
        "give ",
        caller,
        " an 'offset' for them",
        sameRows = ", or leave 'newdata' out if they are the training rows",
        subject = "the fit's 'offset'",
        value = argument
      )
    }
    argument <- NULL
  }
  offset <- addOffsetShares(argument, offset, "offset", "newdata")
  addFormulaTermOffset(
    dataPredictors(data),
    newdata,
    offset,
    "offset",
    "newdata"
  )
}

## predict with no newdata (dec-B341): every type at the training rows, read off
## the draws the fit stored, so it needs no saved trees. An 'offset' given
## there replaces the fit's own offset at those rows, one value or one per
## training row; the stored draws are shifted by the difference, on the scale
## the offset acts on, and the family's ordinary readers run on the shifted
## copy. A fit with no offset stores none, so it is replaced from zero.
predictsTrainingRows <- function(newdata) {
  missing(newdata) || is.null(newdata)
}

## the number of training rows the fit's stored draws hold
numTrainingRows <- function(object) {
  draws <- object[["yhat.train"]]
  if (!is.null(draws)) {
    return(dim(draws)[length(dim(draws))])
  }
  fits <- object[["forestFits"]]
  if (!is.null(fits)) {
    return(dim(fits)[length(dim(fits)) - 1L])
  }
  NROW(object[["y"]])
}

## a weight per row comes as a vector or a one-column matrix; a second column
## would be read as more rows, or ignored
weightsNotOneColumn <- function(weights) {
  length(dim(weights)) > 2L || NCOL(weights) != 1L
}

## predict's weights are numbers (a value that is no vector has its own
## refusal, the form check's): a factor's labels and a character vector's
## strings would be matched or compared as other values than the ones meant.
refusePredictWeightsClass <- function(weights) {
  if (
    !is.null(weights) &&
      is.atomic(weights) &&
      !is.numeric(weights) &&
      !is.logical(weights)
  ) {
    stop(
      "'weights' must be numeric or logical, not ",
      if (is.factor(weights)) "a factor" else paste0("a ", class(weights)[1L]),
      call. = FALSE
    )
  }
  invisible(NULL)
}

## the form of the weights given for the training rows, as the weights of
## newdata are held to one: one value or one per row, a vector or a matrix that
## rowValues reads as one. Asked before a missing value is answered, so that a malformed value
## is refused as malformed whatever na.action says.
readTrainingRowWeights <- function(nObs, weights) {
  weights <- rowValues(weights, nObs)
  refusePredictWeightsClass(weights)
  if (
    !is.atomic(weights) ||
      weightsNotOneColumn(weights) ||
      !(NROW(weights) %in% c(1L, nObs))
  ) {
    stop(
      "'weights' must be one number or one per training row (",
      nObs,
      ")",
      call. = FALSE
    )
  }
  weights
}

## the replacement weights for the training rows, checked as the weights of
## newdata are: the form, and then only a posterior predictive draw looks at
## the values, by the family's check. A missing one is its row's na.action to
## answer (trainingRowsAnswered), which has filled it by here. A type that
## reads no weight takes whatever else the shape allows and gets NULL back, the
## fit's own weights standing.
trainingRowWeights <- function(object, weights, type) {
  nObs <- trainingRowCount(object)
  weights <- readTrainingRowWeights(nObs, weights)
  if (type != "ppd") {
    return(NULL)
  }
  refuseUnfitPredictiveWeights(object, weights)
  rep_len(as.double(weights), nObs)
}

## The weights of newdata by the fit's own 'weights' argument (readRowWeights).
newdataWeightsColumn <- function(object, newdata) {
  own <- atOwn(newdata, "weights")
  if (!is.null(own)) {
    return(own[[1L]])
  }
  readRowWeights(
    fitWeightsArgument(object),
    newdata,
    "newdata",
    fitEngineFamily(object)
  )
}

## The weights of new rows (newRows), `newdata` or a test sample as 'where' says,
## by the 'weights' argument a fit recorded (weightsArgumentRecord). NULL, for
## rows without weights, where there is none or it has no value for them
## (evaluateArgument). What the fit would not take as weights is refused.
readRowWeights <- function(argument, rows, where, family = "gaussian") {
  if (is.null(argument)) {
    return(NULL)
  }
  n <- numNewRows(rows)
  isTest <- where == "test"
  what <- if (isTest) "the test weights" else "the weights read from 'newdata'"
  what <- paste0(what, " (", argument$text, ")")
  if (is.symbol(argument$formula[[2L]])) {
    what <- paste0("the fit's weights column in '", where, "'")
  }
  instead <- if (isTest) {
    "leave 'test' out and give predict() 'weights' for those rows"
  } else {
    "state the weights in 'weights'"
  }
  value <- tryCatch(
    evaluateArgument(argument, rows),
    error = function(e) {
      why <- paste(" could not be evaluated:", conditionMessage(e))
      # the message on a variable has a remedy of its own
      also <- if (inherits(e, "dbartsNoValueError")) ", or " else "; "
      stop(what, why, also, instead, call. = FALSE)
    }
  )
  if (is.null(value)) {
    return(NULL)
  }
  value <- rowValues(value, n)
  if (NROW(value) != n) {
    stop(what, " must have one value for each row; ", instead, call. = FALSE)
  }
  columnWeights(value, n, family, what)
}

## The weights 'value', read from columns of the 'n' new rows, as numbers. What
## the fit refuses as weights is refused here in its words, after 'what'; a
## missing one is its row's to answer.
columnWeights <- function(value, n, family, what) {
  tryCatch(
    {
      value <- valuePerRow(value, "weights", n, single = FALSE)
      if (!is.numeric(value)) {
        stop(what, " must be numeric")
      }
      value <- as.double(value)
      refuseFamilyWeightValues(value[!is.na(value)], family, what)
    },
    error = function(e) {
      message <- conditionMessage(e)
      stop(
        if (!grepl(what, message, fixed = TRUE)) paste0(what, ": "),
        message,
        call. = FALSE
      )
    }
  )
  value
}

## How a refusal names a missing value in the weights column found in newdata.
weightsColumnLabels <- function(column) {
  if (!is.null(column)) {
    list(
      column = list(
        subject = "the fit's weights column in 'newdata' has",
        remedy = ", or state the weights in 'weights'"
      )
    )
  }
}

## A category fit's posterior predictive draws with the rows 'held' set to NA:
## a count fit keeps a category margin after the rows', a fit to categories not.
holdOutCategoryRows <- function(object, draws, held) {
  if (is.null(held)) {
    return(draws)
  }
  if (inherits(object, "bartMultinomial") && !is.factor(object[["y"]])) {
    setCategoryRowsNA(draws, which(held))
  } else {
    setObservationsNA(draws, which(held))
  }
}

## The rows of a weights column a predictive draw holds out, as a logical
## vector: weight 0, or missing under na.pass, NA draws with no warning
## (dec-B648). NULL with no column or no such row.
newdataWeightsHeldOut <- function(column) {
  held <- is.na(column) | column == 0
  if (any(held)) held
}

## The weights a fit's posterior predictive draws read at its rows, with the
## fit's own meaning (dec-B596): a precision on a gaussian or Student-t fit,
## where a stated weight means the same, and otherwise one observation, the
## column holding rows out alone.
newdataPrecisionWeights <- function(object, column) {
  if (
    !is.null(column) &&
      fitHasResidual(object) &&
      !identical(object[["weights.type"]], "frequency")
  ) {
    column
  }
}

## the replacement offset, one number or one per row (valuePerRow) with the rows
## na.action sets aside filled, less the fit's own there ('old')
trainingOffsetShift <- function(
  object,
  offset,
  nObs,
  old = object[["offset"]]
) {
  if (!all(is.finite(offset))) {
    stop("'offset' must be finite", call. = FALSE)
  }
  rep_len(as.double(offset), nObs) - if (is.null(old)) 0 else old
}

## x holds the observations on its last margin; adds one number per observation
shiftObservations <- function(x, shift) {
  x + rep(shift, each = length(x) %/% length(shift))
}

## the fit with its training draws moved onto the replacement offset
withTrainingOffset <- function(object, offset) {
  shifted <- object
  if (inherits(object, "bartNegbin")) {
    latent <- object$latent.train
    nObs <- dim(latent)[length(dim(latent))]
    shifted$latent.train <- shiftObservations(
      latent,
      trainingOffsetShift(object, offset, nObs)
    )
    shifted$yhat.train <- negbinMeanCounts(shifted$latent.train)
  } else if (inherits(object, "bartOrdinal")) {
    n.chains <- fitNChains(object)
    latent <- combineOrUncombineChains(object$latent.train, n.chains, TRUE)
    nObs <- ncol(latent)
    latent <- shiftObservations(
      latent,
      trainingOffsetShift(object, offset, nObs)
    )
    thresholds <- object$thresholds
    if (length(dim(thresholds)) > 2L) {
      thresholds <- combineChains(thresholds)
    }
    probs <- reshapeChainedChannel(object$yhat.train, n.chains, TRUE, 2L)
    probs[] <- ordinalCategoryProbabilities(latent, thresholds)
    shifted$latent.train <- latent
    shifted$yhat.train <- probs
  } else if (inherits(object, "bartMultinomial")) {
    probs <- object$yhat.train
    d <- dim(probs)
    K <- d[length(d)]
    nObs <- d[length(d) - 1L]
    delta <- validateCategoryOffset(offset, nObs, K, "'offset'")
    old <- object[["offset"]]
    if (!is.null(old)) {
      delta <- delta - old
    }
    flat <- log(probs) +
      rep(as.vector(delta), each = length(probs) %/% (nObs * K))
    dim(flat) <- c(length(probs) %/% K, K)
    flat <- exp(flat - apply(flat, 1L, max))
    flat <- flat / rowSums(flat)
    shifted$yhat.train <- array(flat, d, dimnames(probs))
  } else {
    yhat <- object$yhat.train
    nObs <- dim(yhat)[length(dim(yhat))]
    shifted$yhat.train <- shiftObservations(
      yhat,
      trainingOffsetShift(object, offset, nObs)
    )
  }
  shifted
}

## the fit with its training draws rebuilt on the bases handed over, which
## replace the fit's own at the training rows. A multi-forest fit's draws are
## the response shift plus, forest by forest, (basis %*% glue) * forestFits,
## plus the offset; the draws are moved by the change in each forest's term,
## so a basis equal to the fit's own moves nothing, and neither the trees nor
## the response shift is read.
withTrainingBases <- function(object, bases) {
  yhat <- object$yhat.train
  nObs <- numTrainingRows(object)
  n.chains <- fitNChains(object)
  given <- resolveForestBases(
    object,
    bases,
    NULL,
    nObs,
    rows = "the training rows",
    where = "the training rows",
    training = TRUE
  )
  fits <- reshapeChainedChannel(object$forestFits, n.chains, TRUE, 2L)
  glue <- reshapeChainedChannel(object$glue, n.chains, TRUE, 1L)
  glueForest <- attr(object$glue, "forest")
  forestNames <- dimnames(fits)[[3L]]
  ones <- matrix(1, nObs, 1L)
  change <- matrix(0, nrow(glue), nObs)
  for (k in seq_along(forestNames)) {
    own <- storedBasisBlock(object$bases[[k]])
    new <- given[[k]]
    if (is.null(own)) {
      own <- ones
    }
    if (is.null(new)) {
      new <- ones
    }
    g <- glue[, glueForest == forestNames[k], drop = FALSE]
    change <- change + (g %*% t(new - own)) * fits[,, k]
  }
  combined <- reshapeChainedChannel(yhat, n.chains, TRUE, 1L) + change
  shifted <- object
  shifted$yhat.train <- if (length(dim(yhat)) > 2L) {
    uncombineChains(combined, n.chains)
  } else {
    combined
  }
  shifted
}

## the fit with its test draws moved onto the replacement offset of the test
## rows, which a fit stores as offset.test
withTestOffset <- function(object, offset) {
  shifted <- object
  yhat <- object$yhat.test
  nObs <- dim(yhat)[length(dim(yhat))]
  shifted$yhat.test <- shiftObservations(
    yhat,
    trainingOffsetShift(
      object,
      offset,
      nObs,
      old = object[["offset.test"]]
    )
  )
  shifted
}

## the rows of the training set an offset or weights given to predict leaves
## incomplete, as predictChannelIncomplete finds them at newdata's rows. A
## channel of another shape has none to find, and the check that knows its type
## refuses it
trainingChannelIncomplete <- function(value, nObs, argument) {
  if (is.null(value) || !(length(value) == 1L || NROW(value) == nObs)) {
    return(NULL)
  }
  predictChannelIncomplete(
    if (is.data.frame(value)) as.matrix(value) else value,
    nObs,
    argument
  )
}

## The training rows a call with no newdata answers (dec-B482). A missing value
## in a per-row offset or weights marks its row incomplete, and na.action
## decides what becomes of the row exactly as it does at newdata, by the one
## resolver newdata runs (resolvePredictRows): the default refuses with the
## same hint, na.pass returns the row with NA draws, na.omit drops it,
## na.exclude pads it and na.fail refuses. The rows have no predictors to
## route, so the resolver is given none. NULL where no row is incomplete and
## every row stands; otherwise the record padPredictedRows reads.
trainingRowsAnswered <- function(nObs, na.action, offset, weights) {
  extra <- list()
  for (name in c("offset", "weights")) {
    incomplete <- trainingChannelIncomplete(
      list(offset = offset, weights = weights)[[name]],
      nObs,
      name
    )
    if (!is.null(incomplete)) {
      extra[[name]] <- incomplete
    }
  }
  if (length(extra) == 0L) {
    return(NULL)
  }
  noPredictors <- matrix(0, nObs, 0L)
  resolved <- resolvePredictRows(
    resolvePredictNaAction(na.action),
    noPredictors,
    noPredictors,
    extra
  )
  if (is.null(resolved)) {
    return(NULL)
  }
  keptRowsRecord(resolved, NULL)
}

## a channel with its missing values set to 'fill', the stand-in a row na.action
## sets aside is carried at until it is cut from what is drawn
fillMissingChannel <- function(value, fill) {
  if (is.null(value)) {
    return(NULL)
  }
  value[is.na(value)] <- fill
  value
}

## the fit with the per-row channels a draw reads cut to the training rows
## 'index', so that what is drawn from it is drawn for those rows alone, as at
## newdata, where only the rows na.action keeps are predicted and drawn. The
## observation margin is the last of a channel, the one before the last for the
## category probabilities of an ordinal or multinomial fit and for forestFits.
withTrainingRowsKept <- function(object, index) {
  nObs <- trainingRowCount(object)
  cutRows <- function(x, trailing) {
    d <- dim(x)
    indices <- rep(list(quote(expr = )), length(d))
    indices[[length(d) - trailing]] <- index
    do.call(`[`, c(list(x), indices, list(drop = FALSE)))
  }
  trailing <- c(
    yhat.train = trainingRowMargin(object),
    latent.train = 0L,
    s.train = 0L,
    forestFits = 1L
  )
  for (name in names(trailing)) {
    if (!is.null(object[[name]])) {
      object[[name]] <- cutRows(object[[name]], trailing[[name]])
    }
  }
  for (name in c("weights", "ppd.weights", "active")) {
    if (length(object[[name]]) == nObs) {
      object[[name]] <- object[[name]][index]
    }
  }
  # a count-matrix response, whose trials a multinomial draw reads
  y <- object[["y"]]
  if (!is.null(y) && NROW(y) == nObs) {
    object[["y"]] <- if (is.null(dim(y))) y[index] else y[index, , drop = FALSE]
  }
  object
}

## the margins after the observation margin of a fit's category probabilities:
## one for an ordinal or multinomial fit, whose last margin is its categories
trainingRowMargin <- function(object) {
  if (inherits(object, c("bartOrdinal", "bartMultinomial"))) 1L else 0L
}

## whether the draws a call at the training rows returns keep the category
## margin after the observation margin: the probabilities of an ordinal or
## multinomial fit, and the counts a multinomial fit on a count matrix draws, or
## any of them under predict's weights, one vector of counts per row. The
## posterior predictive category of a fit on a factor is one number per draw
## and row.
trainingResultHasCategories <- function(object, type) {
  trainingRowMargin(object) == 1L &&
    (type == "ev" ||
      (type == "ppd" &&
        (!is.null(object[["ppd.weights"]]) ||
          (inherits(object, "bartMultinomial") && !is.factor(object[["y"]])))))
}

## the names of the training rows on the observation margin of a channel
trainingRowNames <- function(x, trailing) {
  if (is.null(x)) {
    return(NULL)
  }
  dimnames(x)[[length(dim(x)) - trailing]]
}

## the number of training rows, whatever margin a family puts its categories on
trainingRowCount <- function(object) {
  if (inherits(object, c("bartOrdinal", "bartMultinomial"))) {
    d <- dim(object$yhat.train)
    return(d[length(d) - 1L])
  }
  numTrainingRows(object)
}

## the training-row draws of a family: the extract method's own reading of the
## (shifted) stored draws, then ci.level's band. An offset, weights or bases
## replace the fit's own on the stored draws, so a fit kept without them is
## refused here, once, for all three. A missing value in the offset or the
## weights is answered by na.action (trainingRowsAnswered): the row is computed
## at a stand-in value, which leaves the random stream and every other row's
## draw as they are, and then set aside in the result.
trainingRowDraws <- function(
  object,
  extractMethod,
  type,
  offset,
  combineChains,
  ci.level,
  trailing = 1L,
  weights = NULL,
  bases = NULL,
  na.action = NULL
) {
  if (!is.null(offset) || !is.null(weights) || !is.null(bases)) {
    refuseWithoutTrainingDraws(object)
  }
  nObs <- trainingRowCount(object)
  if (!inherits(object, "bartMultinomial")) {
    offset <- valuePerRow(offset, "offset", nObs, rows = "training row")
  }
  if (!is.null(weights)) {
    weights <- readTrainingRowWeights(nObs, weights)
  }
  rows <- trainingRowsAnswered(nObs, na.action, offset, weights)
  if (!is.null(rows)) {
    offset <- fillMissingChannel(offset, 0)
    weights <- fillMissingChannel(weights, 1)
  }
  if (!is.null(weights)) {
    weights <- trainingRowWeights(object, weights, type)
  }
  source <- if (is.null(bases)) object else withTrainingBases(object, bases)
  if (!is.null(offset)) {
    source <- withTrainingOffset(source, offset)
  }
  if (!is.null(weights)) {
    source[["ppd.weights"]] <- weights
  }
  # as at newdata, only the rows na.action keeps are read and drawn; the rest
  # are set to NA or left out after. With none kept one row stands in, as at
  # newdata, and what it draws is discarded with the random stream put back
  if (!is.null(rows)) {
    rows$names <- trainingRowNames(
      source$yhat.train,
      trainingRowMargin(source)
    )
    source <- withTrainingRowsKept(
      source,
      if (rows$placeholder) 1L else which(rows$keep)
    )
    if (rows$placeholder) {
      restoreSeed <- protectRandomSeed()
      on.exit(restoreSeed(), add = TRUE)
    }
  }
  result <- extractMethod(
    source,
    type = type,
    sample = "train",
    combineChains = combineChains
  )
  if (!is.null(ci.level)) {
    result <- posteriorInterval(result, ci.level, trailing = trailing)
  }
  if (is.null(rows)) {
    return(result)
  }
  padPredictedRows(
    result,
    rows,
    trailing = if (trainingResultHasCategories(source, type)) 1L else 0L,
    first = !is.null(ci.level)
  )
}

## a K-category fit's class at the training rows, from the mean probabilities
trainingRowClass <- function(
  object,
  extractMethod,
  offset,
  ordered = FALSE,
  na.action = NULL
) {
  probs <- trainingRowDraws(
    object,
    extractMethod,
    "ev",
    offset,
    TRUE,
    NULL,
    trailing = 2L,
    na.action = na.action
  )
  categoryFromMeanProbabilities(
    meanCategoryProbabilities(probs, object$levels),
    object$levels,
    ordered = ordered
  )
}

## predict's weights at the 'n' rows of newdata: one number or one per row.
readPredictWeights <- function(weights, n) {
  weights <- rowValues(weights, n)
  refusePredictWeightsClass(weights)
  if (
    !is.null(weights) && (!is.atomic(weights) || weightsNotOneColumn(weights))
  ) {
    stop(
      "'weights' must be one number or one per row of 'newdata'",
      call. = FALSE
    )
  }
  weights
}

## The weights of a posterior predictive draw at rows the fit never saw (newdata,
## or the training rows under new weights). On a count family they are new
## trials, whole and non-negative, a 0 drawing no trials: a binary draw's
## Binomial(w, p) under either link, an nbinom draw's sum of w new counts, an
## ordinal or multinomial draw's counts per category over w trials. On every
## family with a residual distribution, aft's log-time one included, they are
## precision multipliers, sd_i = scale_i / sqrt(w_i): an infinite one silently
## draws the expected value and a negative one draws NaN; a weight of 0 gives
## the row NA draws. Under weights.type = "frequency" a row's draw is one of
## the observations its weight counts, so 1 and 0 are the weights it takes. A
## missing one is the row's na.action's to answer.
refuseUnfitPredictiveWeights <- function(object, weights) {
  if (inherits(object, "bartNegbin")) {
    refuseNonCountWeights(
      weights,
      what = paste0(
        "the posterior predictive 'weights' of a nbinom fit count new ",
        "observations, whose draws are summed,"
      )
    )
    return(invisible(NULL))
  }
  if (inherits(object, c("bartOrdinal", "bartMultinomial"))) {
    if (
      anyNA(weights) ||
        any(weights < 0) ||
        !all(is.finite(weights)) ||
        any(weights != round(weights))
    ) {
      family <- fitFamily(object)
      stop(
        "the posterior predictive 'weights' of ",
        if (family == "ordinal") "an " else "a ",
        family,
        " fit are trial counts, each draw the count per category over that ",
        "many new trials, and must be non-negative whole numbers",
        call. = FALSE
      )
    }
    return(invisible(NULL))
  }
  if (inherits(object, "bartHurdle")) {
    if (!all(weights[!is.na(weights)] %in% c(0, 1))) {
      stop(
        "the posterior predictive 'weights' of a hurdle.lognormal fit are 0 ",
        "and 1: a 1 draws a row as a new observation and a 0 holds it out",
        call. = FALSE
      )
    }
    return(invisible(NULL))
  }
  if (fitIsBinary(object)) {
    refuseNonCountWeights(
      weights,
      what = paste0(
        "the posterior predictive 'weights' of a ",
        fitEngineFamily(object),
        " fit are trial counts"
      )
    )
  } else if (identical(object[["weights.type"]], "frequency")) {
    observed <- weights[!is.na(weights)]
    if (!all(observed == 0 | observed == 1)) {
      stop(
        "on a fit with weights.type = \"frequency\" predict takes weights ",
        "of 1, a new observation, and 0, a row held out: a row of weight w ",
        "stands for w observations, and its draw is one of them",
        call. = FALSE
      )
    }
  } else if (fitHasResidual(object)) {
    observed <- weights[!is.na(weights)]
    if (any(observed < 0) || !all(is.finite(observed))) {
      stop(
        "the posterior predictive 'weights' of a ",
        fitFamily(object),
        " fit are precision multipliers and must be finite and non-negative",
        call. = FALSE
      )
    }
  }
  invisible(NULL)
}

predict.bart <- function(
  object,
  newdata,
  type = c("ev", "ppd", "bart", "forest", "sigma", "survival"),
  offset = NULL,
  weights = NULL,
  combineChains = TRUE,
  ci.level = NULL,
  forest = NULL,
  bases = NULL,
  na.action = dbarts::na.keepPredictors,
  times = NULL,
  n.threads = object$fit$control@n.threads,
  ...
) {
  combineChains <- checkCombineChains(combineChains)
  type <- validateType(
    type,
    typesOfFit(object, eval(formals(predict.bart)$type))
  )
  refuseTimesOutsideSurvival(type, times)
  # before anything that asks for a refit, which this request would not survive
  if (type == "forest" && !is.null(ci.level)) {
    stop(
      "type = \"forest\" does not support 'ci.level': that arm reports ",
      "each forest's own total before any basis"
    )
  }
  if (type == "survival" && !is.null(ci.level)) {
    stop(
      "type = \"survival\" does not support 'ci.level': it returns the ",
      "draws, whose quantiles at each time and row are the interval"
    )
  }
  if (type == "survival" && !is.null(weights)) {
    stop(
      "type = \"survival\" does not support 'weights': a survival ",
      "probability does not depend on them"
    )
  }

  trainingRows <- predictsTrainingRows(newdata)
  if (!trainingRows && is.null(object[["fit"]])) {
    refuseWithoutTrees("predict", bartKeepTreesArgument(object))
  }
  if (!trainingRows) {
    refuseSavedBy09x(object[["fit"]])
  }

  refuseUnusedGenericArgs(
    list(...),
    "predict",
    "bart",
    c(
      predictOffsetUnusedArgs,
      foreignArgsFor(predictForeignReasons, names(formals(predict.bart)))
    )
  )
  warnUnusedDots(list(...), "predict", "bart")
  refuseNonNumericOffset(offset)
  if (!trainingRows && isAt(newdata)) {
    return(predictAt(
      predict.bart,
      object,
      newdata,
      list(offset = offset, weights = weights, bases = bases),
      type = type,
      combineChains = combineChains,
      ci.level = ci.level,
      forest = forest,
      na.action = na.action,
      times = times,
      n.threads = n.threads,
      trailing = if (type == "forest") 1L else 0L,
      env = parent.frame()
    ))
  }
  # above the type = "forest" and amplitude-blend returns below, so every arm's
  # value is checked rather than only the one that reaches the sampler here
  if (!trainingRows) {
    n.threads <- validatePredictThreads(n.threads)
  }
  refuseForestSelectionOutsideForestArm(
    type,
    forest,
    fitIsHeteroscedastic(object)
  )
  if (type == "survival") {
    return(survivalProbabilityDraws(
      object,
      times,
      if (!trainingRows) newdata,
      offset,
      combineChains,
      na.action,
      bases = bases,
      n.threads = n.threads
    ))
  }
  if (trainingRows) {
    refuseDroppedForestChannel(object)
  }
  if (type == "sigma") {
    if (!fitIsHeteroscedastic(object)) {
      stop(
        "type = \"sigma\" predicts a heteroscedastic fit's per-observation ",
        "scale; this fit's sigma is one scalar per draw, which ",
        "extract(type = \"sigma\") returns"
      )
    }
    if (!is.null(weights)) {
      stop(
        "type = \"sigma\" does not support 'weights': it reports the ",
        "variance forest's scale s(x), which a case weight does not change"
      )
    }
  }

  # an interval is taken over a row's draws, and without the tree store a row
  # has only the current trees' one evaluation
  if (!trainingRows && !is.null(ci.level) && !object$fit$control@keepTrees) {
    refuseWithoutTrees("'ci.level'", bartKeepTreesArgument(object))
  }

  # both amplitude arms read the SAVED trees draw by draw, pairing each draw's
  # forests with that draw's own amplitudes; without the tree store only the
  # current trees replay, one set standing for every draw, and the pairing the
  # arms are defined by does not exist. A plain single-forest predict keeps its
  # long-standing keepTrees-free reading of the current trees.
  if (
    !trainingRows &&
      (type == "forest" || fitIsCoupled(object)) &&
      !object$fit$control@keepTrees
  ) {
    stop(
      "predict requires the fit's saved trees; refit with ",
      bartKeepTreesArgument(object),
      " = TRUE: an amplitude-coupled fit pairs each saved draw's forests ",
      "with that draw's own amplitudes, and without the tree store only the ",
      "current trees replay, one set for every draw"
    )
  }

  # without the tree store only the current trees replay: one chain's are the
  # long-standing keepTrees-free reading, but several chains' current trees
  # are one evaluation each, not a sequence of draws to report
  if (
    !trainingRows &&
      !object$fit$control@keepTrees &&
      object$fit$control@n.chains > 1L
  ) {
    stop(
      "predict requires the fit's saved trees; refit with ",
      bartKeepTreesArgument(object),
      " = TRUE: without the tree store only each chain's current trees ",
      "replay, one evaluation per chain rather than a draw per sample",
      testRowsInstead(bartKeepTreesArgument(object))
    )
  }

  # the per-forest arm answers off the sampler's own replay and shares none of
  # the combined arms' machinery below: there is no ci.level band, no latent
  # transform and no s(x) attribute on a raw per-forest total
  if (type == "forest") {
    if (!is.null(bases)) {
      stop(
        "'bases' does not apply to type = \"forest\": that arm reports each ",
        "forest's own total BEFORE any basis, which is what leaves the ",
        "recombination to the caller"
      )
    }
  }
  if (type != "forest" && !is.null(bases)) {
    refuseBasesWithoutBlend(object)
  }

  # no newdata: the training rows, read off the stored draws (dec-B341). An
  # offset, weights and bases given there replace the fit's own at those rows
  if (trainingRows) {
    if (type == "forest") {
      if (!is.null(offset)) {
        stop(
          "'offset' does not apply to type = \"forest\": an offset shifts the ",
          "recombination of the forests, never any one forest's own total",
          call. = FALSE
        )
      }
      # the arm reads no weight, but a row whose weight is missing is
      # answered by na.action here as at newdata
      nObs <- numTrainingRows(object)
      if (!is.null(weights)) {
        weights <- readTrainingRowWeights(nObs, weights)
      }
      rows <- trainingRowsAnswered(nObs, na.action, NULL, weights)
      source <- object
      if (!is.null(rows)) {
        rows$names <- trainingRowNames(object$forestFits, 1L)
        source <- withTrainingRowsKept(
          object,
          if (rows$placeholder) 1L else which(rows$keep)
        )
      }
      result <- extract.bart(
        source,
        type = "forest",
        sample = "train",
        combineChains = combineChains,
        forest = forest
      )
      if (is.null(rows)) {
        return(result)
      }
      return(padPredictedRows(result, rows, trailing = 1L))
    }
    return(trainingRowDraws(
      object,
      extract.bart,
      type,
      offset,
      combineChains,
      ci.level,
      weights = weights,
      bases = bases,
      na.action = na.action
    ))
  }

  newdata <- newRows(newdata)
  weights <- readPredictWeights(weights, numNewRows(newdata))
  # a binomial's new rows giving its trials, and no weights stated, draw at
  # them (dec-B638, dec-B734); a row whose trials are unknown is answered by
  # na.action as a missing weight is (dec-B641)
  trials <- NULL
  if (type == "ppd" && is.null(weights) && fitIsBinomial(object)) {
    trials <- countNewDataTrials(
      object[["trials.response"]],
      newdata,
      2L,
      binomialCountsWhat
    )
  }

  # the fit's offset argument and offset() terms are evaluated on newdata, as
  # predict.lm does, and added to an 'offset' given here; the per-forest arm
  # reports each forest's own total, with no offset folded in
  if (type != "forest") {
    offset <- predictTermOffset(object$fit$data, newdata, offset)
  }
  # validated once, here; the rows na.action keeps are what every arm below
  # predicts, and padPredictedRows puts them back on newdata's rows. A
  # missing offset or weight marks its row incomplete the same way (dec-A89),
  # as does a binomial's missing count (dec-B641).
  # no weights stated, a fit whose weights were a column of its data finds
  # that column in newdata, and draws with the fit's meaning (dec-B648)
  column <- NULL
  if (type == "ppd" && is.null(weights)) {
    column <- newdataWeightsColumn(object, newdata)
    if (is.null(column) && is.null(trials)) {
      warnPredictiveNewdataWeightOne(object, newdata)
    }
  }
  rows <- preparePredictRows(
    newdata,
    dataPredictors(object$fit$data),
    na.action,
    list(
      offset = offset,
      weights = weights,
      trials = trials,
      column = column
    ),
    dataMissingSeen(object$fit$data),
    labels = c(
      if (!is.null(trials)) {
        list(
          trials = list(
            subject = countTrialsMissingSubject(trials),
            remedy = ", or state the trials in 'weights'"
          )
        )
      },
      weightsColumnLabels(column)
    )
  )
  if (isTRUE(rows$placeholder)) {
    restoreSeed <- protectRandomSeed()
    on.exit(restoreSeed(), add = TRUE)
  }
  offset <- subsetPredictInput(offset, rows, "offset")
  weights <- subsetPredictInput(
    if (is.null(trials)) weights else as.double(trials),
    rows,
    "weights"
  )
  if (type == "ppd" && !is.null(weights)) {
    refuseUnfitPredictiveWeights(object, weights)
  }
  column <- subsetPredictInput(column, rows, "weights")
  held <- newdataWeightsHeldOut(column)
  if (!is.null(newdataPrecisionWeights(object, column))) {
    weights <- column
    held <- NULL
    refuseUnfitPredictiveWeights(object, weights)
  }

  if (type == "forest") {
    return(padPredictedRows(
      predictForest(
        object,
        rows$x,
        offset,
        combineChains,
        forest,
        n.threads,
        rows$keptNames
      ),
      rows,
      trailing = 1L
    ))
  }

  # an amplitude-coupled fit has no combined test surface in the engine - the
  # sampler holds no basis at the caller's rows - so the combination is done
  # here, from the per-forest replay and the fit's own glue
  if (fitIsCoupled(object)) {
    bases <- subsetPredictBases(
      bases,
      rows,
      lapply(fitForestBases(object), cutBasisRows, rows = 1L)
    )
    return(padPredictedRows(
      predictBlend(
        object,
        rows$x,
        offset,
        weights,
        type,
        combineChains,
        ci.level,
        resolveForestBases(object, bases, rows$newdata, NROW(rows$x)),
        n.threads,
        rows$keptNames,
        held
      ),
      rows,
      first = !is.null(ci.level)
    ))
  }

  n.chains <- object$fit$control@n.chains
  rowNames <- rows$keptNames
  result <- predictCodedTest(object$fit, rows$x, offset, n.threads)
  # a heteroscedastic fit returns list(mean, variance); s(x) rides back as an
  # attribute on the returned yhat so plain predict callers are unaffected
  s <- NULL
  if (is.list(result)) {
    s <- sqrt(convertSamplesForCaller(
      result$variance,
      n.chains,
      combineChains
    ))
    s <- nameObservationMargin(s, rowNames)
    result <- result$mean
  }
  if (type == "sigma") {
    if (!is.null(ci.level)) {
      return(padPredictedRows(
        posteriorInterval(s, ci.level),
        rows,
        first = TRUE
      ))
    }
    return(padPredictedRows(s, rows))
  }
  # result is n.obs x n.samples x n.chains
  result <- convertSamplesForCaller(result, n.chains, combineChains)
  result <- nameObservationMargin(result, rowNames)

  if (type != "bart") {
    if (fitIsBinary(object)) {
      result <- probabilityFromLatents(result, object)
    }

    if (type == "ppd") {
      # ppd sampling pairs one draw of noise with one draw of ev, one per
      # posterior sample; without the tree store, object$fit$predict above
      # replayed only the current trees (one evaluation, not one per draw),
      # the same shape refuseWithoutTrees's callers see, so refuse the same
      # way rather than let the length mismatch reach rnorm/rep_len below.
      if (!object$fit$control@keepTrees) {
        stop(
          "predict requires the fit's saved trees; refit with ",
          bartKeepTreesArgument(object),
          " = TRUE: posterior predictive sampling draws one sample per ",
          "posterior draw, and without the tree store only the current ",
          "trees replay, one evaluation for every draw"
        )
      }
      result <- sampleFromPPD(
        result,
        withKeptDraws(object, c("sigma", "resid.df")),
        weights,
        n.chains,
        heteroscedasticScale(s, n.chains),
        trials = TRUE,
        out = held
      )
    }
  }

  # ci.level opts into a per-observation est + credible band (kind follows type)
  if (!is.null(ci.level)) {
    interval <- posteriorInterval(result, ci.level)
    # s(x) is summarized as the value is, so it rides the rows it describes
    if (!is.null(s)) {
      attr(interval, "s") <- posteriorInterval(s, ci.level)
    }
    return(padPredictedRows(interval, rows, first = TRUE))
  }

  if (!is.null(s)) {
    attr(result, "s") <- s
  }
  padPredictedRows(result, rows)
}

# extract(type = "trees") rewrites the matched call onto the sampler's
# getTrees(treeNums, chainNums, sampleNums, current, newdata, forest); none of
# the extract method's own vocabulary but 'forest' reaches getTrees (bart.Rd's
# 'Extracting Trees' section documents chainNums/sampleNums/treeNums/newdata/
# forest as accepted there), so a caller-supplied argument that collides by
# name - sample, combineChains, contribution - is refused by name instead of
# being left to partial-match one of getTrees's differently-named formals
# (sample -> sampleNums) or fall through to a raw 'unused argument'.
refuseTreesArguments <- function(treesCall, ownNames) {
  supplied <- intersect(ownNames, names(treesCall))
  if (length(supplied) > 0L) {
    stop(
      "'",
      supplied[1L],
      "' is not used when type = \"trees\"; the sampler's getTrees accepts ",
      "'chainNums', 'sampleNums', 'treeNums', 'current', 'newdata', and ",
      "'forest' instead (see 'Extracting Trees' in ?bart)"
    )
  }
  invisible(NULL)
}

# A name the tree arm would hand to getTrees that getTrees does not take, as
# a whole name or an unambiguous abbreviation of one, is warned of in the
# words the methods' other arms use and dropped from the call; getTrees's
# own arguments pass through.
dropUnusedTreesArguments <- function(treesCall, sampler, class) {
  supplied <- setdiff(names(treesCall)[-1L], c("", "object", "type"))
  unused <- supplied[is.na(charmatch(
    supplied,
    names(formals(sampler$getTrees))
  ))]
  if (length(unused) > 0L) {
    warnUnusedDots(as.list(treesCall)[unused], "extract", class)
    for (name in unused) {
      treesCall[[name]] <- NULL
    }
  }
  treesCall
}

# Tree draws cannot be combined across chains, so extract(type = "trees")
# always reads in the combineChains = FALSE regime and always carries the chain
# margin; the sampler's own getTrees leaves the column off at one chain.
# Placed after the forest column where there is one, else first.
addTreesChainColumn <- function(trees) {
  if (!is.null(trees[["chain"]])) {
    return(trees)
  }
  position <- if (identical(names(trees)[1L], "forest")) 1L else 0L
  chain <- data.frame(chain = rep(1L, nrow(trees)))
  cbind(
    trees[seq_len(position)],
    chain,
    trees[seq_len(ncol(trees) - position) + position]
  )
}

# The forest column of a fit's tree table is a factor whose levels are the
# forests' labels in forest order, forest<i> for a forest with none, as every
# other per-forest margin of a fit is named (dec-B484): trees$forest == "z"
# selects, and as.integer gives the position. The levels are all the sampler's
# forests, whichever of them the table holds. The sampler's own getTrees keeps
# the position number, like its other readers.
labelTreeForests <- function(trees, object) {
  if (is.null(trees[["forest"]])) {
    return(trees)
  }
  sampler <- object$fit
  labels <- forestMarginNames(
    sampler$model,
    bartcoreNumForests(sampler$getPointer())
  )
  trees$forest <- factor(labels[trees$forest], levels = labels)
  trees
}

# extract's four scalar-parameter types, served to every fit class that has
# them: a parameter the fit sampled comes back as its draws, in the layout the
# chain margin asks for, and one it held fixed as one number (fixed holds what
# the sampler held; the draw channel of a fixed sigma or shape repeats it).
# k is the sampler's own, and on a fit of one forest leaf.prior.sd is the
# k.scale over it - the forest total's prior sd in the units the forest fits -
# so it is a fixed number or draws exactly as k is. A held sd a single
# forest's recorded prior names is that sd itself: the held k is k.scale over
# it, and dividing back need not return its bits. A fit with several forests
# has one k per forest and its leaf.prior.sd is the reader's `sd` for each
# forest, the forest's sd in the response's units as recorded: a list, as k is
# a vector, named by the forests' labels, or the entry of the one 'forest'
# selects. A forest sharing a total under a drawn k has draws there, k.scale
# over the group's k, and k itself is then the same list, the group's draws on
# each such forest and 1, where its calibration map pins it, on any other. A fit saved before fits stored these descriptors answers from its
# channels where they suffice and refuses by name where they do not.
extractParameter <- function(
  object,
  type,
  combineChains,
  forest = NULL
) {
  if (type == "sigma" && !fitHasResidual(object)) {
    return(1)
  }
  n.chains <- fitNChains(object)
  fixed <- object[["fixed"]]
  if (type == "leaf.prior.sd") {
    prior <- object[["leaf.prior"]]
    if (is.null(prior)) {
      stop(
        "cannot extract 'leaf.prior.sd': this fit was saved before fits ",
        "recorded their leaf prior"
      )
    }
    labels <- attr(object, "forest.labels", exact = TRUE)
    if (is.null(prior[["leaf.prior"]])) {
      sds <- lapply(unname(prior), function(forestPrior) {
        # a part of a total under a drawn k is k.scale over each draw of it
        if (sharesDrawnK(forestPrior)) {
          forestPrior$k.scale /
            reshapeScalarChannel(object[["k"]], n.chains, combineChains)
        } else {
          forestPrior$sd
        }
      })
      if (length(labels) == length(sds)) {
        names(sds) <- labels
      }
      return(selectForests(sds, forest, labels))
    }
    anchor <- prior$k.scale
    named <- prior$leaf.prior@prior.sd
    if (!is.null(fixed[["k"]]) && is.numeric(named)) {
      return(selectForests(
        as.double(named),
        forest,
        attr(object, "forest.labels", exact = TRUE)
      ))
    }
    k <- if (!is.null(fixed[["k"]])) {
      fixed[["k"]]
    } else {
      reshapeScalarChannel(object[["k"]], n.chains, combineChains)
    }
    return(selectForests(
      anchor / k,
      forest,
      attr(object, "forest.labels", exact = TRUE)
    ))
  }
  prior <- object[["leaf.prior"]]
  if (
    type == "k" &&
      is.null(fixed[["k"]]) &&
      !is.null(prior) &&
      is.null(prior[["leaf.prior"]])
  ) {
    # several forests under a drawn k: a part of the share has the group's
    # draws, a forest outside it the 1 its calibration map pins k at
    labels <- attr(object, "forest.labels", exact = TRUE)
    draws <- reshapeScalarChannel(object[["k"]], n.chains, combineChains)
    ks <- lapply(unname(prior), function(forestPrior) {
      if (sharesDrawnK(forestPrior)) draws else 1
    })
    if (length(labels) == length(ks)) {
      names(ks) <- labels
    }
    return(selectForests(ks, forest, labels))
  }
  value <- fixed[[type]]
  if (!is.null(value)) {
    return(selectForests(
      value,
      forest,
      attr(object, "forest.labels", exact = TRUE)
    ))
  }
  channel <- object[[type]]
  if (is.null(channel)) {
    stop(
      "cannot extract '",
      type,
      "': this fit was saved before fits recorded a ",
      type,
      " they held fixed"
    )
  }
  reshapeScalarChannel(channel, n.chains, combineChains)
}

# whether a forest of several takes the fitting function's drawn k, whose draws
# are the group's wherever its parts stand
sharesDrawnK <- function(forestPrior) {
  !is.null(forestPrior[["multiplier"]]) && leafPriorIsDrawn(forestPrior)
}

# one entry per forest, named, or the forest selected by position or label:
# the entry itself where one forest is selected, of a list as of a vector
selectForests <- function(value, forest, labels = NULL) {
  if (is.null(forest)) {
    return(value)
  }
  perForest <- if (is.matrix(value)) rownames(value) else names(value)
  index <- resolveForestSelection(forest, perForest, labels)
  if (is.matrix(value)) {
    return(drop(value[index, , drop = FALSE]))
  }
  if (length(index) == 1L) {
    return(if (is.list(value)) value[[index]] else unname(value[index]))
  }
  value[index]
}

# a fit kept without its training draws has none to read, extract's or
# predict's at the training rows
refuseWithoutTrainingDraws <- function(object) {
  if (!is.null(object[["yhat.train"]])) {
    return(invisible(NULL))
  }
  if (callName(object$call) == "bartBT") {
    stop(
      "cannot extract train sample predictions; bartBT must be called with 'keeptrainfits' == TRUE"
    )
  }
  stop(
    "cannot extract train sample predictions; bart must be called with ",
    "'keepTrainingFits' == TRUE and 'keepFits' == TRUE (the latter set ",
    "FALSE automatically when 'callback' is supplied, unless overridden)"
  )
}

# a fit with no test channel has none to read, whether no test set rode the
# call or keepFits dropped it
refuseWithoutTestDraws <- function(object) {
  if (!is.null(object[["yhat.test"]])) {
    return(invisible(NULL))
  }
  stop(
    "cannot extract test sample predictions: either no test data exists ",
    "(use 'predict' instead), or the fit was run with 'keepFits' == ",
    "FALSE (set automatically when 'callback' is supplied, unless ",
    "overridden), which drops the channel even when test data exists"
  )
}

extract.bart <- function(
  object,
  type = c(
    "ev",
    "ppd",
    "bart",
    "loglik",
    "trees",
    "forest",
    "sigma",
    "k",
    "leaf.prior.sd",
    "varcount",
    "survival"
  ),
  sample = c("train", "test"),
  combineChains = TRUE,
  forest = NULL,
  contribution = FALSE,
  times = NULL,
  ...
) {
  combineChains <- checkCombineChains(combineChains)
  type <- validateType(
    type,
    typesOfFit(object, eval(formals(extract.bart)$type))
  )
  if (readsAtTest(object, sample)) {
    return(atTestRead(
      extract.bart,
      object,
      match.call(),
      parent.frame(),
      type
    ))
  }
  sampleSupplied <- !missing(sample)

  if (type == "trees") {
    if (is.null(object$fit)) {
      refuseWithoutTrees(
        "extract(type = \"trees\")",
        bartKeepTreesArgument(object)
      )
    }
    refuseSavedBy09x(object$fit)
    treesCall <- match.call()
    refuseTreesArguments(
      treesCall,
      c("sample", "combineChains", "contribution", "times")
    )
    treesCall <- dropUnusedTreesArguments(treesCall, object$fit, "bart")
    target <- quote(object$fit$getTrees)
    target[[2L]][[2L]] <- treesCall$object
    treesCall[[1L]] <- target
    treesCall$object <- NULL
    treesCall$type <- NULL
    return(labelTreeForests(
      addTreesChainColumn(eval(treesCall, parent.frame())),
      object
    ))
  }

  # below the type == "trees" branch and its own refuseTreesArguments, so
  # extract(type = "trees", newdata = ) keeps forwarding to getTrees instead
  # of being refused here for a name that arm alone accepts; extractSurvival
  # takes two names more and checks the rest itself
  if (type != "survival") {
    refuseUnusedGenericArgs(
      list(...),
      "extract",
      "bart",
      foreignArgsFor(extractForeignReasons, names(formals(extract.bart)))
    )
    warnUnusedDots(list(...), "extract", "bart")
  }
  refuseTimesOutsideSurvival(type, times)

  refuseForestSelectionOutsideForestArm(
    type,
    forest,
    fitIsHeteroscedastic(object),
    fitNumForests(object)
  )
  contribution <- checkFlag(contribution, "contribution")
  if (type != "forest" && contribution) {
    stop(
      "type = \"",
      type,
      "\" does not support 'contribution': the ",
      "per-observation decomposition applies to the per-forest channel alone"
    )
  }

  if (type == "survival") {
    sample <- validateSample(sample, eval(formals(extract.bart)$sample))
    return(extractSurvival(object, times, sample, combineChains, ...))
  }

  # a heteroscedastic fit's scale is per observation, so it reads like a
  # fitted channel: train or test, chains split or combined
  if (type == "sigma" && fitIsHeteroscedastic(object)) {
    sample <- validateSample(sample, eval(formals(extract.bart)$sample))
    s <- object[[if (sample == "train") "s.train" else "s.test"]]
    # only bart() fits a variance forest, and only its keepFits drops s(x):
    # keepTrainingFits leaves s.train in place
    if (is.null(s)) {
      stop(
        "cannot extract 'sigma' at the ",
        sample,
        " rows: this heteroscedastic fit stores no per-observation scale ",
        "draws there (",
        if (sample == "test") "no test rows, or ",
        "'keepFits = FALSE' dropped them, as a supplied 'callback' does ",
        "unless 'keepFits' is given)"
      )
    }
    return(combineOrUncombineChains(s, fitNChains(object), combineChains))
  }

  # served before any sample/test-channel check, so a fit kept with
  # keepTrainingFits = FALSE still serves sigma
  if (type %in% c("sigma", "k", "leaf.prior.sd", "varcount")) {
    refuseSampleOnModelType(type, sampleSupplied)
    if (type == "varcount") {
      trailing <- if (fitNumForests(object) > 1L) 2L else 1L
      return(reshapeChainedChannel(
        object$varcount,
        fitNChains(object),
        combineChains,
        trailing
      ))
    }
    return(extractParameter(object, type, combineChains, forest))
  }

  sample <- validateSample(sample, eval(formals(extract.bart)$sample))

  if (type == "forest") {
    return(extractForest(object, sample, combineChains, forest, contribution))
  }

  # the log-likelihood is against the stored training response; there is no
  # test response to evaluate
  if (type == "loglik" && sample == "test") {
    stop("cannot extract a test sample log-likelihood; no test response exists")
  }

  if (sample == "test") {
    refuseWithoutTestDraws(object)
  }
  if (sample == "train") {
    refuseWithoutTrainingDraws(object)
  }

  n.chains <- if (!is.null(object[["fit"]])) {
    object$fit$control@n.chains
  } else {
    object$n.chains
  }

  if (type == "loglik") {
    ev <- extract.bart(
      object,
      type = "ev",
      sample = "train",
      combineChains = FALSE
    )
    result <- pointwiseLogLikelihood(object, ev)
    return(combineOrUncombineChains(result, n.chains, combineChains))
  }

  result <- if (sample == "train") object$yhat.train else object$yhat.test
  ppd <- fitPpdWeights(object, sample)

  result <- combineOrUncombineChains(result, n.chains, combineChains)

  if (type == "bart") {
    return(result)
  }

  if (fitIsBinary(object)) {
    result <- probabilityFromLatents(result, object)
  }

  if (type == "ppd") {
    s <- if (sample == "train") object[["s.train"]] else object[["s.test"]]
    # resid.scale survives keepFits = FALSE where object$s.train would not,
    # so this catches a heteroscedastic fit whose s.train/s.test keepFits
    # dropped before the narrower "no s.test at all" check below
    if (
      is.null(s) &&
        is.null(object[["s.train"]]) &&
        fitIsHeteroscedastic(object)
    ) {
      stop(
        "posterior predictive sampling needs this heteroscedastic fit's ",
        "'s.train'/'s.test' draws, which 'keepFits = FALSE' dropped ",
        "(automatically, when a 'callback' was supplied, unless ",
        "overridden); refit with 'keepFits = TRUE'"
      )
    }
    if (is.null(s) && !is.null(object[["s.train"]])) {
      stop(
        "posterior predictive sampling is not available at the test rows of a ",
        "heteroscedastic fit that stores no 's.test' draws"
      )
    }
    if (sample == "test") {
      warnPredictiveTestRowsWeightOne(object)
    }
    result <- sampleFromPPD(
      result,
      object,
      ppd$weights,
      n.chains,
      heteroscedasticScale(s, n.chains),
      trials = ppd$trials,
      out = ppd$out
    )
  }

  result
}

# The survival curves of the subjects a fit stored. An 'offset' replaces the
# fit's own at the subjects of 'sample', where every other type is read as the
# fit left it, and 'na.action' answers a missing value in it.
extractSurvival <- function(
  object,
  times,
  sample,
  combineChains,
  ...,
  offset = NULL,
  na.action = dbarts::na.keepPredictors
) {
  own <- c(names(formals(extract.bart)), names(formals(extractSurvival)))
  refuseUnusedGenericArgs(
    list(...),
    "extract",
    "bart",
    foreignArgsFor(extractForeignReasons, own)
  )
  warnUnusedDots(list(...), "extract", "bart")
  refuseNonNumericOffset(offset)
  survivalProbabilityDraws(
    object,
    times,
    offset = offset,
    combineChains = combineChains,
    na.action = na.action,
    sample = sample
  )
}

## The weights a predictive draw at a fit's rows reads. At the training rows
## predict's weights where it gave them (trainingRowDraws), each the trial
## count of the draw on the families that count trials; else the fit's own,
## each row one observation like it, and its rows out of the likelihood
## ('out') NA. At the test rows the test rows' own weights, read as the fit's.
fitPpdWeights <- function(object, sample) {
  if (sample == "test") {
    # a binomial test frame's own trials, where it carried them (dec-B638),
    # its weights holding out the rows of weight 0 and nothing else (dec-B690)
    trials <- object[["trials.test"]]
    if (!is.null(trials)) {
      weights <- object[["weights.test"]]
      out <- if (!is.null(weights)) rep_len(weights, length(trials)) == 0
      return(list(weights = trials, trials = TRUE, out = if (any(out)) out))
    }
    return(list(weights = object[["weights.test"]], trials = FALSE))
  }
  if (!is.null(object[["ppd.weights"]])) {
    return(list(weights = object[["ppd.weights"]], trials = TRUE))
  }
  out <- !fitRowsInLikelihood(object)
  # a binomial row draws as many trials as it holds, whatever its weight
  if (fitIsBinomial(object)) {
    return(list(
      weights = as.double(rowSums(object[["y"]])),
      trials = TRUE,
      out = if (any(out)) out
    ))
  }
  list(
    weights = object[["weights"]],
    trials = FALSE,
    out = if (any(out)) out
  )
}

## The 'weights' argument that a fit recorded (weightsArgumentRecord), NULL for
## none.
fitWeightsArgument <- function(object) {
  argument <- dataWritten(object$fit$data, "weights")
  if (is.null(argument)) object[["weights.argument"]] else argument
}

## What a warning says of weights that are the training rows' alone, naming them
## unless they are long, as a vector handed over by value is; NULL for others.
heldWeightsAdvice <- function(object) {
  argument <- fitWeightsArgument(object)
  if (length(argument$needs$held) == 0L) {
    return(NULL)
  }
  written <- argument$text
  if (is.null(written) || nchar(written) > 60L) {
    "; the fit's weights have values for the training rows alone"
  } else {
    paste0("; the fit's '", written, "' has values for the training rows alone")
  }
}

## The columns that would give new rows weights by the fit's own 'weights'
## expression, for a warning to name: none for the training rows' own.
fitWeightsColumns <- function(object) {
  needs <- fitWeightsArgument(object)$needs
  if (length(needs$held) == 0L) needs$columns$weights
}

## Says once that predictive draws at rows holding no weights took weight 1,
## on a fit that was weighted: 'where' is the frame the rows came in ("test"
## or "newdata") and 'columns' the weights' columns the frame lacks, named as
## what to add when they are known.
warnPredictiveWeightOne <- function(
  where,
  columns = character(),
  advice = NULL
) {
  warning(
    "predictive draws at rows with no weights assume weight 1",
    if (length(columns) > 0L) {
      paste0(
        "; add the column",
        if (length(columns) > 1L) "s",
        " ",
        paste0("'", columns, "'", collapse = ", "),
        " to '",
        where,
        "'"
      )
    },
    advice,
    call. = FALSE
  )
}

## Whether sampleFromPPD reads a row's weight as a precision: not on a binary
## fit, whose draw is a 0/1 or a count of trials, nor under weights.type =
## "frequency", where a weight counts copies of a row and the draw is one of
## them. A weight of 0 holds a row out whatever the fit, which sampleFromPPD
## reads from the weights it is given.
ppdReadsWeightAsPrecision <- function(object) {
  !fitIsBinary(object) && !identical(object[["weights.type"]], "frequency")
}

## Whether a predictive draw at a row with no weight depends on that weight, so
## that "weight 1" is an assumption: a fit that goes through sampleFromPPD and
## reads weights as precisions, a gaussian, Student-t or aft fit. Probit,
## ordinal, nbinom, multinomial and hurdle fits draw their own way and read none.
fitPpdReadsWeight <- function(object) {
  isTRUE(tryCatch(
    !inherits(object, "bartHurdle") &&
      fitHasResidual(object) &&
      ppdReadsWeightAsPrecision(object),
    error = function(e) FALSE
  ))
}

## The warning for predictive draws at a weighted fit's test rows that hold no
## weights. The fit does not record which columns of a test frame were absent,
## so a single weights column is named, and several are left unnamed.
warnPredictiveTestRowsWeightOne <- function(object, source = object) {
  if (
    is.null(object[["weights"]]) ||
      !is.null(object[["weights.test"]]) ||
      !is.null(object[["trials.test"]]) ||
      !fitPpdReadsWeight(object)
  ) {
    return(invisible(NULL))
  }
  columns <- fitWeightsColumns(source)
  warnPredictiveWeightOne(
    "test",
    if (length(columns) == 1L) columns,
    heldWeightsAdvice(source)
  )
  invisible(NULL)
}

## The warning for predictive draws at new rows that hold no weights on a
## weighted fit, where 'newdata' lacks the weights' columns, as many as it
## lacks being named. The caller gives it when no weights were stated and none
## were read from newdata.
warnPredictiveNewdataWeightOne <- function(object, newdata, source = object) {
  if (is.null(object[["weights"]]) || !fitPpdReadsWeight(object)) {
    return(invisible(NULL))
  }
  columns <- fitWeightsColumns(source)
  lacking <- setdiff(columns, newRowsNames(newdata))
  advice <- heldWeightsAdvice(source)
  outside <- fitWeightsArgument(source)$needs$outside
  if (!is.null(advice)) {
    advice <- paste0(advice, ", so give predict 'weights'")
  } else if (length(columns) > 1L && any(lacking %in% outside)) {
    # looked up by the other column, it has no value for each new row
    advice <- ", or, for a lookup table, give predict 'weights'"
  }
  warnPredictiveWeightOne("newdata", lacking, advice)
  invisible(NULL)
}

## The rows of 'nObs' whose predictive draws are NA under fitPpdWeights'
## 'ppd': those out of the likelihood and, where the weights are the fit's
## own, those of weight 0.
ppdRowsOut <- function(ppd, nObs) {
  out <- if (is.null(ppd$out)) rep_len(FALSE, nObs) else ppd$out
  if (!isTRUE(ppd$trials) && !is.null(ppd$weights)) {
    weights <- rep_len(ppd$weights, nObs)
    out <- out | is.na(weights) | weights == 0
  }
  out
}

# Selects one or more forests from a per-forest channel's trailing margin, by
# 1-based position or by label (selectForest reads a string); NULL selects
# every forest, in margin order. `labels` are the fit's forest.labels, NULL
# for a fit that records none. A string is mapped to its position and never
# matched against the margin's own names, which are the labels (forest<i> where
# a forest has none): forest<i> selects position i all the same.
resolveForestSelection <- function(forest, forestNames, labels = NULL) {
  if (is.null(forest)) {
    return(seq_along(forestNames))
  }
  forest <- selectForest(forest, labels, length(forestNames), several = TRUE)
  idx <- coerceOrError(forest, "integer")
  if (anyNA(idx) || any(idx < 1L | idx > length(forestNames))) {
    stop("'forest' index must be between 1 and ", length(forestNames))
  }
  idx
}

# keepFits = FALSE drops an amplitude-coupled fit's per-forest fits at the
# training rows but keeps its per-draw amplitudes, so a fit with the glue and
# no forestFits is one whose training-row channel was opted out. The arms that
# read the training rows name that here, rather than falling through to "this
# fit has none", which is wrong: it had one. New rows replay the saved trees
# and need none of it.
refuseDroppedForestChannel <- function(object) {
  if (is.null(object[["forestFits"]]) && fitIsCoupled(object)) {
    stop(
      "this amplitude-coupled fit's per-forest fits at the training rows ",
      "were dropped by 'keepFits' == FALSE (set automatically when ",
      "'callback' is supplied, unless overridden); refit with ",
      "'keepFits = TRUE', or predict at 'newdata', where the saved trees ",
      "are replayed"
    )
  }
}

## Whether a fit of several forests is amplitude-coupled, read off its
## per-draw amplitudes, which such a fit keeps whatever keepFits says.
fitIsCoupled <- function(object) {
  !is.null(object[["glue"]])
}

## An amplitude-coupled fit's forest names, its per-forest margins' names.
coupledForestNames <- function(object) {
  attr(object, "forest.labels", exact = TRUE)
}

## An amplitude-coupled fit's per-forest bases, in the form predict(bases = )
## takes them: the fit's own where keepFits kept them, else its sampler's, the
## same values.
fitForestBases <- function(object) {
  if (!is.null(object[["bases"]])) {
    return(object$bases)
  }
  setNames(
    storedForestBases(object$fit$data),
    coupledForestNames(object)
  )
}

## An amplitude-coupled fit's record of every basis written as code, from the
## same source as its bases (fitForestBases).
fitBasisTerms <- function(object) {
  if (!is.null(object[["bases"]])) {
    return(object[["basis.terms"]])
  }
  samplerBasisTerms(object$fit)
}

# extract(type = "forest"): the packaged per-forest response-scale raw total
# by default (forestFits already carries response.scale), or its
# per-observation contribution under contribution = TRUE, computed on
# demand as (basis %*% glue) * raw rather than stored. The selected forests
# always keep the trailing forest margin, even at length one. Refuses by name
# on a fit without forest reporting (the amplitude coupling, not the forest
# count) and on sample = "test" (an amplitude-coupled fit has no test fits).
extractForest <- function(object, sample, combineChains, forest, contribution) {
  refuseDroppedForestChannel(object)
  if (is.null(object[["forestFits"]])) {
    stop(
      "type = \"forest\" is only available on a fit with per-forest ",
      "reporting (an amplitude-coupled multi-forest fit); this fit has none"
    )
  }
  if (sample == "test") {
    stop(
      "type = \"forest\" does not support sample = \"test\": no test-sample ",
      "per-forest channel is stored, since an amplitude-coupled fit takes no ",
      "test predictors; predict(type = \"forest\") replays the forests at new ",
      "rows instead"
    )
  }
  n.chains <- if (!is.null(object[["fit"]])) {
    object$fit$control@n.chains
  } else {
    object$n.chains
  }

  fits <- reshapeChainedChannel(object$forestFits, n.chains, TRUE, 2L)
  forestNames <- dimnames(fits)[[3L]]
  idx <- resolveForestSelection(
    forest,
    forestNames,
    attr(object, "forest.labels", exact = TRUE)
  )

  if (!contribution) {
    result <- fits[,, idx, drop = FALSE]
    return(reshapeChainedChannel(result, n.chains, combineChains, 2L))
  }

  glue <- reshapeChainedChannel(object$glue, n.chains, TRUE, 1L)
  glueForest <- attr(object$glue, "forest")
  n.obs <- dim(fits)[2L]
  result <- array(
    0,
    c(dim(fits)[1L], n.obs, length(idx)),
    dimnames = list(NULL, dimnames(fits)[[2L]], forestNames[idx])
  )
  for (j in seq_along(idx)) {
    k <- idx[j]
    basis <- storedBasisBlock(object$bases[[k]])
    if (is.null(basis)) {
      basis <- matrix(1, n.obs, 1L)
    }
    g <- glue[, glueForest == forestNames[k], drop = FALSE]
    result[,, j] <- (g %*% t(basis)) * fits[,, k]
  }
  reshapeChainedChannel(result, n.chains, combineChains, 2L)
}

# predict(type = "forest"): the out-of-sample twin of extract(type = "forest")'s
# raw slice - each selected forest's own RESPONSE-scale total at newdata,
# replayed from the saved trees, which predict.bart requires keepTrees for on
# this arm (the sampler method under it still reads the current trees when
# there is no store). The engine reports the forests on their internal
# scale, so response.scale is applied here exactly as packageBartResults applies
# it to the in-sample channel; the amplitude glue, the response shift and any
# offset are deliberately NOT folded in, because the recombination needs the
# caller's own bases at the new rows (man/bart.Rd states the idiom), and there
# is no contribution = arm for the same reason. Refuses by name on a fit that
# is not amplitude-coupled, which keepFits does not change.
predictForest <- function(
  object,
  newdata,
  offset,
  combineChains,
  forest,
  n.threads,
  rowNames = NULL
) {
  if (!fitIsCoupled(object)) {
    stop(
      "type = \"forest\" is only available on a fit with per-forest ",
      "reporting (an amplitude-coupled multi-forest fit); this fit has none"
    )
  }
  n.chains <- object$fit$control@n.chains
  responseScale <- object$fit$getLeafPrior(1L)$response.scale
  raw <- predictForestsCodedTest(object$fit, newdata, offset, n.threads) *
    responseScale
  forestNames <- coupledForestNames(object)
  idx <- resolveForestSelection(forest, forestNames, forestNames)
  result <- shapeMultinomialChannel(
    raw,
    forestNames,
    n.chains,
    TRUE,
    leadNames = rowNames
  )
  reshapeChainedChannel(
    result[,, idx, drop = FALSE],
    n.chains,
    combineChains,
    2L
  )
}

# A list of bases given forest by forest: a named entry selects the forest
# whose label (or forest<i>) it is, an unnamed one the forest at its
# position, and a forest no entry reaches is left as it is (NULL). Without a
# name the list is one entry per forest. Two entries reaching one forest are
# refused.
placeBasesByLabel <- function(bases, labels, numForests) {
  given <- names(bases)
  named <- !is.na(given) & nzchar(given)
  if (!any(named)) {
    if (length(bases) != numForests) {
      stop(
        "'bases' must be a length-",
        numForests,
        " list, one entry per forest (NULL for a forest that declares none); ",
        "got ",
        length(bases)
      )
    }
    return(unname(bases))
  }
  target <- seq_along(bases)
  # a name that is the label of the forest at its own position selects it, as
  # it did when the list was read by position, even where it also reads as
  # another position's forest<i>
  ownLabel <- rep(FALSE, length(bases))
  if (is.character(labels) && length(labels) == numForests) {
    inRange <- named & seq_along(bases) <= numForests
    ownLabel[inRange] <- given[inRange] == labels[which(inRange)]
  }
  named <- named & !ownLabel
  target[named] <- tryCatch(
    selectForest(given[named], labels, numForests, several = TRUE),
    error = function(e) {
      message <- sub("^'forest' ", "'bases' ", conditionMessage(e))
      message <- sub(
        "; select by position, as forest = [0-9]+$",
        "; leave the name off to give the entry by position",
        message
      )
      message <- sub(
        "; a position is given as a number, forest = [0-9]+",
        "",
        message
      )
      stop(message, call. = FALSE)
    }
  )
  if (any(target > numForests)) {
    stop(
      "'bases' has an unnamed entry at position ",
      which(target > numForests)[[1L]],
      " and the fit has ",
      numForests,
      " forests; name the entry or give it at a position the fit has"
    )
  }
  twice <- which(duplicated(target))
  if (length(twice) > 0L) {
    first <- which(target == target[[twice[[1L]]]])
    stop(
      "'bases' gives forest ",
      target[[twice[[1L]]]],
      " twice, as entries ",
      first[[1L]],
      " and ",
      first[[2L]],
      "; give each forest once"
    )
  }
  placed <- vector("list", numForests)
  for (index in seq_along(bases)) {
    placed[target[[index]]] <- list(bases[[index]])
  }
  placed
}

# The per-forest bases at the PREDICTED rows. A caller's own 'bases' wins
# everywhere; failing that, a forest() term's stored formula is re-evaluated
# against newdata, and a fit whose bases arrived as raw values has nothing to
# re-evaluate and must be given them by name. A bare (non-list) value positions
# itself when exactly one forest carries a basis - the Bayesian causal forest
# call, bases = <arm at the new rows> - and is refused as ambiguous otherwise.
# Each value is held to its forest's kind and width (conformBasis), so its
# columns are the fit's own.
resolveForestBases <- function(
  object,
  bases,
  newdata,
  n.new,
  rows = "'newdata'",
  where = "the new rows",
  training = FALSE
) {
  storedBases <- fitForestBases(object)
  numForests <- length(storedBases)
  carriers <- which(!vapply(storedBases, is.null, logical(1L)))
  if (is.null(bases)) {
    refuseReplacedBasis(
      object$fit,
      where,
      paste("give them through", basesArgument(numForests))
    )
    terms <- fitBasisTerms(object)
    bases <- if (is.null(terms)) {
      vector("list", numForests)
    } else {
      lapply(seq_len(numForests), function(k) {
        if (is.null(terms[[k]])) {
          NULL
        } else {
          replayForestBasis(terms[[k]], newdata, k)
        }
      })
    }
  } else {
    if (!is.list(bases) || is.data.frame(bases)) {
      if (length(carriers) != 1L) {
        stop(
          "'bases' takes a bare value only when exactly one forest carries a ",
          "basis; ",
          length(carriers),
          " of this fit's ",
          numForests,
          " forests do - give a length-",
          numForests,
          " list instead"
        )
      }
      value <- bases
      bases <- vector("list", numForests)
      bases[[carriers]] <- value
    }
    bases <- placeBasesByLabel(
      bases,
      attr(object, "forest.labels", exact = TRUE),
      numForests
    )
    # a list's entry and a bare value alike: each forest takes the kind it
    # was created with, read from the fit's own entry for it
    labels <- attr(object, "forest.labels", exact = TRUE)
    bases <- lapply(seq_len(numForests), function(k) {
      if (is.null(bases[[k]])) {
        return(NULL)
      }
      bases[[k]] <- predictBasisByName(
        bases[[k]],
        newdata,
        forestName(k, labels)
      )
      conformBasis(
        bases[[k]],
        forestBasisKind(storedBases[[k]]),
        levels(storedBases[[k]]),
        "bases",
        forestName(k, labels)
      )
    })
  }
  bases <- validateForestBases(
    bases,
    n.new,
    argument = "bases",
    rows = rows
  )
  for (k in seq_len(numForests)) {
    width <- NCOL(storedBasisBlock(storedBases[[k]]))
    if (is.null(storedBases[[k]])) {
      next
    }
    if (is.null(bases[[k]]) && training) {
      # at the training rows the fit has bases of its own, which NULL does not
      # stand for: the way to keep them and change others starts from them
      given <- which(!vapply(bases, is.null, logical(1L)))
      change <- if (length(given) > 0L) given[[1L]] else k
      stop(
        forestKnobLabel(attr(object, "forest.labels", exact = TRUE), k),
        " carries a basis, so the blend needs its ",
        width,
        if (width == 1L) " column" else " columns",
        " at ",
        where,
        ", and NULL does not stand for the fit's own: start from them, ",
        "b <- fit$bases; b[[",
        change,
        "]] <- <the new values of forest ",
        change,
        ">, and give bases = b",
        call. = FALSE
      )
    }
    if (is.null(bases[[k]])) {
      stop(
        forestKnobLabel(attr(object, "forest.labels", exact = TRUE), k),
        " carries a basis, so the blend needs its ",
        width,
        if (width == 1L) " column" else " columns",
        " at ",
        where,
        ": give them through ",
        basesArgument(numForests)
      )
    }
  }
  bases
}

# How a stop says to give 'bases'.
basesArgument <- function(numForests, argument = "'bases ='") {
  paste0(
    argument,
    " (a length-",
    numForests,
    " list, or the bare value when only one forest carries a basis)"
  )
}

# A single string given in 'bases' names a column of 'newdata', read there,
# whatever the number of rows; a level is given as a factor.
predictBasisByName <- function(value, newdata, forest) {
  name <- singleBasisString(value)
  if (is.null(name)) {
    return(value)
  }
  column <- if (!is.null(newdata)) {
    namedBlockColumns(newdata, name)[[name]]
  }
  if (!is.null(column)) {
    return(column)
  }
  stop(
    "'bases' gives ",
    forest,
    " the name '",
    name,
    "', which names no column of ",
    if (is.null(newdata)) "the data: no 'newdata' was given" else "'newdata'",
    call. = FALSE
  )
}

# 'bases' is read only where forests recombine at the caller's rows: a fit
# with no per-forest reporting has none to take.
refuseBasesWithoutBlend <- function(object) {
  if (fitIsCoupled(object)) {
    return(invisible(NULL))
  }
  numForests <- fitNumForests(object)
  stop(
    "'bases' is only meaningful on an amplitude-coupled multi-forest fit; ",
    "this fit has ",
    numForests,
    if (numForests == 1L) " forest" else " forests",
    call. = FALSE
  )
}

# predict(type = "ev"/"ppd"/"bart") on an amplitude-coupled fit: the
# recombination predict(type = "forest") deliberately leaves out, performed
# here because at THIS level the bases at the predicted rows are available -
# the caller's own, or a forest() term's formula re-evaluated against newdata -
# where the sampler holds none. eta = response.shift +
# sum_k (glue_k %*% t(basis_k)) * forest_k + offset, the identity the packaged
# yhat.train satisfies in sample, with the family's link applied after (so
# "bart" is eta itself, as it is for a single forest) and "ppd" feeding the
# unchanged sampleFromPPD. The glue and the replay pair draw for draw only in
# the combined, chain-major layout both are stated in, so the whole
# accumulation runs there and the result is split at the end.
predictBlend <- function(
  object,
  newdata,
  offset,
  weights,
  type,
  combineChains,
  ci.level,
  bases,
  n.threads,
  rowNames = NULL,
  held = NULL
) {
  n.chains <- object$fit$control@n.chains
  perForest <- predictForest(object, newdata, NULL, TRUE, NULL, n.threads)
  n.new <- dim(perForest)[2L]
  forestNames <- dimnames(perForest)[[3L]]

  # the caller's own offset and weights at those rows, read as the sampler's
  # own predict reads them: numeric, length-1 recycled or one per row
  if (!is.null(offset)) {
    offset <- as.double(offset)
    if (length(offset) == 1L) {
      offset <- rep_len(offset, n.new)
    }
    if (length(offset) != n.new) {
      stop("'offset' must have the same number of rows as 'newdata'")
    }
  }
  if (!is.null(weights)) {
    weights <- as.double(weights)
    if (length(weights) == 1L) {
      weights <- rep_len(weights, n.new)
    }
    if (length(weights) != n.new) {
      stop("'weights' must have the same number of rows as 'newdata'")
    }
  }

  object <- withKeptDraws(object, c("glue", if (type == "ppd") "sigma"))
  glue <- reshapeChainedChannel(object$glue, n.chains, TRUE, 1L)
  # the ragged margin's forest key rides the STORED channel, which the reshape
  # above does not carry forward
  glueForest <- attr(object$glue, "forest")
  result <- matrix(
    object$fit$getLeafPrior(1L)$response.shift,
    nrow(glue),
    n.new
  )
  for (k in seq_along(forestNames)) {
    basis <- bases[[k]]
    if (is.null(basis)) {
      basis <- matrix(1, n.new, 1L)
    }
    g <- glue[, glueForest == forestNames[k], drop = FALSE]
    result <- result + (g %*% t(basis)) * perForest[,, k]
  }
  if (!is.null(offset)) {
    result <- result + rep(offset, each = nrow(result))
  }
  result <- nameObservationMargin(result, rowNames)
  result <- combineOrUncombineChains(result, n.chains, combineChains)

  if (type != "bart") {
    if (fitIsBinary(object)) {
      result <- probabilityFromLatents(result, object)
    }
    if (type == "ppd") {
      result <- sampleFromPPD(
        result,
        object,
        weights,
        n.chains,
        trials = TRUE,
        out = held
      )
    }
  }

  if (!is.null(ci.level)) {
    return(posteriorInterval(result, ci.level))
  }
  result
}

fitted.bart <- function(
  object,
  type = c("ev", "ppd", "bart", "forest"),
  sample = c("train", "test"),
  ci.level = NULL,
  ...
) {
  type <- validateType(type, eval(formals(fitted.bart)$type))
  if (readsAtTest(object, sample)) {
    return(atTestRead(
      fitted.bart,
      object,
      match.call(),
      parent.frame(),
      type,
      first = TRUE
    ))
  }
  sample <- validateSample(sample, eval(formals(fitted.bart)$sample))
  refuseUnusedGenericArgs(
    list(...),
    "fitted",
    "bart",
    c(
      bartUnusedArgs,
      foreignArgsFor(fittedForeignReasons, names(formals(fitted.bart)))
    )
  )
  warnUnusedDots(list(...), "fitted", "bart")

  result <- extract(object, type, sample)

  # a training-side quantity pads back to the caller's own row count through
  # whatever the fit's na.action recorded; the test side never lost a row
  padded <- if (identical(sample, "train")) {
    function(value) padOmittedRows(object[["na.action"]], value)
  } else {
    identity
  }

  # type = "forest" keeps its forest margin: the draws x rows x forests array
  # extract reports reduces to a rows x forests matrix, or a rows x forests x
  # 3 array under ci.level
  if (type == "forest") {
    if (!is.null(ci.level)) {
      return(padded(posteriorInterval(result, ci.level, trailing = 2L)))
    }
    return(padded(channelMeans(result, 2L)))
  }

  # ci.level opts into a per-observation est + credible band instead of the
  # posterior mean; the interval kind follows type (see posteriorInterval)
  if (!is.null(ci.level)) {
    return(padded(posteriorInterval(result, ci.level)))
  }

  if (!is.null(dim(result))) {
    padded(channelMeans(result))
  } else {
    padded(mean(result))
  }
}

# residuals are always against the training response, so a caller-supplied
# 'sample' collides with the fixed sample = "train" residuals.* passes to
# fitted - refuse it by name rather than let it reach fitted's own 'sample'
# formal twice and raise a raw 'formal argument "sample" matched by multiple
# actual arguments'.
refuseResidualsSample <- function(dots) {
  if ("sample" %in% names(dots)) {
    stop(
      "'sample' is not used by residuals: residuals are always against the ",
      "training response"
    )
  }
  invisible(NULL)
}

residuals.bart <- function(object, type = "ev", ...) {
  # type flows to fitted so link-scale (type = "bart") residuals are reachable;
  # residuals are always against the training response, so sample is pinned
  refuseResidualsSample(list(...))
  if (identical(type, "forest")) {
    stop(
      "type = \"forest\" is not used by residuals: a per-forest total is ",
      "not something a response can be subtracted from"
    )
  }
  refuseUnusedGenericArgs(
    list(...),
    "residuals",
    "bart",
    c(
      bartUnusedArgs,
      foreignArgsFor(residualsForeignReasons, names(formals(residuals.bart)))
    )
  )
  warnUnusedDots(list(...), "residuals", "bart")
  # the response the fit kept, padded the same way the fitted values are, so
  # the two line up row for row at the caller's own shape; a binomial's on
  # the scale of the type, a count for the draws and a proportion otherwise
  observed <- if (fitIsBinomial(object)) {
    binomialObserved(object$y, type)
  } else {
    object$y
  }
  padOmittedRows(object[["na.action"]], observed) -
    fitted.bart(object, type = type, sample = "train")
}

# bart2(family = "multinomial") generics. The
# fit object is class "bartMultinomial" - deliberately NOT "bart" - so it
# never falls through to the "bart" methods above: those assume an n x
# samples (x chains) shape with no K margin and would silently misread the
# K-widened arrays here rather than error.
#
# type = "ev" is the engine's own train channel: already softmax
# PROBABILITIES, so unlike the binary
# families there is no latent-to-probability transform. type = "bart" (the
# latent scale) is refused: the run records only the identified
# probabilities, and the raw per-category fits are non-identified and
# unrecorded. type = "ppd" draws one category per posterior draw from its
# probability vector, returned as integer codes (1-based, indexing
# object$levels) in an array shaped like "ev" minus the K margin - the same
# "ppd keeps ev's shape" convention the binary families use. type flows
# through validateType, as it does on a "bart" fit, so "response" and "link"
# are the predict.glm synonyms here too.

# The two latent-scale requests a multinomial fit refuses, by name and with
# the reason, from extract, fitted and predict alike: type = "bart", the raw
# per-category fits the run does not record, and type = "forest", the same
# fits replayed at new rows. Both are the one non-identification: the softmax
# is invariant to a common per-observation shift, so each row's level is free,
# and it is not noise either - the backfit reproduces it as a function of x -
# so a latent surface would be read as signal it is not. What IS identified is
# the log-ratio, which the logs of the reported probabilities carry exactly.
refuseMultinomialLatentType <- function(type) {
  if (type == "bart") {
    stop(
      "multinomial fits do not support type = \"bart\": the run records ",
      "only the identified softmax probabilities; the raw per-category ",
      "latent fits are non-identified and unrecorded"
    )
  }
  if (type == "forest") {
    stop(
      "multinomial fits do not support type = \"forest\": a category's ",
      "forest is a latent whose level is reproducibly structured yet not ",
      "identified, so a raw replay reads as signal; the identified content ",
      "is the log-ratio of the probabilities predict() reports"
    )
  }
  invisible(NULL)
}

# The posterior-mean n x K probability matrix of a K-widened draws array
# (observation margin next-to-last, category margin last in every chain
# layout), and its argmax as a factor over the fit's own levels - the class
# prediction fitted() and predict() share, so the two cannot drift.
meanCategoryProbabilities <- function(probs, levels) {
  meanProbs <- channelMeans(probs, 2L)
  dimnames(meanProbs) <- list(rownames(meanProbs), levels)
  meanProbs
}
categoryFromMeanProbabilities <- function(meanProbs, levels, ordered = FALSE) {
  nameObservationMargin(
    factor(
      levels[max.col(meanProbs, ties.method = "first")],
      levels = levels,
      ordered = ordered
    ),
    rownames(meanProbs)
  )
}

# 'forest'/'contribution' select among an amplitude-coupled fit's co-fit
# forests (extract.bart's own vocabulary); every own-class fit but
# bartMultinomial has a single forest per component to begin with, so both
# names refuse for the same reason there.
singleForestReason <- paste0(
  "this selects among an amplitude-coupled fit's co-fit forests; this fit ",
  "has a single forest"
)

# bart-family arguments this fit's K-widened shape has no room for: a single
# category's forest is not identified individually (refuseMultinomialLatentType
# already refuses type = "forest"; 'forest'/'contribution' are refused here so
# passing them does not silently vanish into '...' regardless of type).
multinomialUnusedArgs <- list(
  forest = paste0(
    "a multinomial fit's K category forests are not identified individually ",
    "- the identified content is the reported probabilities"
  ),
  contribution = paste0(
    "a multinomial fit's K category forests are not identified individually ",
    "- the identified content is the reported probabilities"
  )
)

extract.bartMultinomial <- function(
  object,
  type = c(
    "ev",
    "ppd",
    "bart",
    "forest",
    "loglik",
    "sigma",
    "k",
    "leaf.prior.sd",
    "varcount",
    "trees"
  ),
  sample = c("train", "test"),
  combineChains = TRUE,
  ...
) {
  combineChains <- checkCombineChains(combineChains)
  type <- validateType(type, eval(formals(extract.bartMultinomial)$type))
  if (readsAtTest(object, sample)) {
    return(atTestRead(
      extract.bartMultinomial,
      object,
      match.call(),
      parent.frame(),
      type
    ))
  }
  sampleSupplied <- !missing(sample)
  refuseMultinomialLatentType(type)

  # unlike 'bart'/'forest' above, a category's TREES are recorded and
  # identified (only the per-category level, not the structure, is
  # non-identified), so this forwards to the K-forest sampler's own getTrees
  # exactly as extract.bart does, ahead of multinomialUnusedArgs' blanket
  # 'forest' refusal below
  if (type == "trees") {
    if (is.null(object$fit)) {
      refuseWithoutTrees(
        "extract(type = \"trees\")",
        bartKeepTreesArgument(object)
      )
    }
    treesCall <- match.call()
    refuseTreesArguments(
      treesCall,
      c("sample", "combineChains", "contribution")
    )
    treesCall <- dropUnusedTreesArguments(
      treesCall,
      object$fit,
      "bartMultinomial"
    )
    target <- quote(object$fit$getTrees)
    target[[2L]][[2L]] <- treesCall$object
    treesCall[[1L]] <- target
    treesCall$object <- NULL
    treesCall$type <- NULL
    return(labelTreeForests(
      addTreesChainColumn(eval(treesCall, parent.frame())),
      object
    ))
  }

  refuseUnusedGenericArgs(
    list(...),
    "extract",
    "bartMultinomial",
    c(
      multinomialUnusedArgs,
      foreignArgsFor(
        extractForeignReasons,
        names(formals(extract.bartMultinomial))
      )
    )
  )
  warnUnusedDots(list(...), "extract", "bartMultinomial")

  if (type %in% c("sigma", "k", "leaf.prior.sd")) {
    refuseSampleOnModelType(type, sampleSupplied)
    return(extractParameter(object, type, combineChains))
  }

  if (type == "varcount") {
    refuseSampleOnModelType(type, sampleSupplied)
    return(reshapeChainedChannel(
      object$varcount,
      fitNChains(object),
      combineChains,
      2L
    ))
  }

  sample <- validateSample(
    sample,
    eval(formals(extract.bartMultinomial)$sample)
  )

  if (type == "loglik" && sample == "test") {
    stop("cannot extract a test sample log-likelihood; no test response exists")
  }

  probs <- if (sample == "test") {
    if (is.null(object$yhat.test)) {
      stop(
        "this multinomial fit carries no test channel; refit with 'test' ",
        "to report out-of-sample softmax probabilities"
      )
    }
    object$yhat.test
  } else {
    object$yhat.train
  }
  n.chains <- fitNChains(object)

  if (type == "loglik") {
    result <- multinomialLogLik(
      object,
      reshapeChainedChannel(probs, n.chains, FALSE, 2L)
    )
    return(combineOrUncombineChains(result, n.chains, combineChains))
  }

  probs <- reshapeChainedChannel(probs, n.chains, combineChains, 2L)
  if (type == "ev") {
    return(probs)
  }
  categoryPpd(object, probs, n.chains, sample)
}

# ONE formula covers both response ingestions: with p[s,i,k] the reported
# probability and n_i = sum_k y_ik (= 1 for a labeled response), the log
# density of the observed row is the multinomial log-pmf including its
# coefficient (as dmultinom reports it), which reduces to log(p[s,i,y_i]) when
# n_i = 1. The likelihood unit is the observation ROW (n_i trials), not a
# single trial or a (row, category) cell, so loo/WAIC on this channel is
# leave-one-row-out. probs enters in the split (chains x) samples x obs x K
# layout; the result drops the K margin (dim(ev) minus its trailing margin).
multinomialLogLik <- function(object, probs) {
  y <- object[["y"]]
  levels <- object[["levels"]]
  d <- dim(probs)
  K <- d[length(d)]
  nObs <- d[length(d) - 1L]
  counts <- if (is.factor(y)) {
    indicator <- matrix(0, length(y), K)
    indicator[cbind(seq_along(y), match(y, levels))] <- 1
    indicator
  } else {
    y
  }
  n <- rowSums(counts)
  logCoef <- lgamma(n + 1) - rowSums(lgamma(counts + 1))
  n.draws <- length(probs) %/% (nObs * K)
  flat <- probs
  dim(flat) <- c(n.draws * nObs, K)
  idx <- rep(seq_len(nObs), each = n.draws)
  # a zero-count cell contributes 0 even where its probability underflows to
  # 0, as in dmultinom, so a row with no trial is exactly 0
  expanded <- counts[idx, , drop = FALSE]
  cells <- expanded * log(flat)
  cells[expanded == 0] <- 0
  term <- rowSums(cells)
  result <- rep(logCoef, each = n.draws) + term
  # a row of count w is w observations of one density, a 0 out of the
  # likelihood with none to report
  weights <- object[["weights"]]
  if (!is.null(weights)) {
    weights <- rep(weights, each = n.draws)
    result <- weights * result
    result[weights == 0] <- NaN
  }
  array(result, d[-length(d)], dimnames(probs)[-length(d)])
}

# Runs 'draw' on probs in the split layout, (chains x) samples x obs x K, whose
# flat order is chain-fastest, then sample, then obs, and returns what it
# draws in probs' own layout. A combined channel, (chains * samples) x obs x
# K with chain-blocked rows, is split first and its draws combined after, so
# under one seed a merged draw is the merge of the per-chain draw, as every
# other family's is. A one-chain channel is the same flat order in either
# layout and a split one is already in it: both are drawn as they are, the
# split result being left split.
drawInSplitLayout <- function(probs, n.chains, draw) {
  combined <- n.chains > 1L && length(dim(probs)) == 3L
  if (!combined) {
    return(draw(probs))
  }
  result <- draw(reshapeChainedChannel(probs, n.chains, FALSE, 2L))
  reshapeChainedChannel(result, n.chains, TRUE, length(dim(result)) - 2L)
}

# shared by extract.bartMultinomial (stored channels) and
# predict.bartMultinomial (freshly replayed channels), so both draw
# categories from probabilities the identical way: K rides the trailing
# dimension already, so reinterpreting the same flat storage as a
# (draws * obs) x K matrix needs no permutation. codes are 1-based, indexing
# 'levels', in an array shaped like probs minus the K margin. n.chains is the
# fit's, for a combined probs (drawInSplitLayout).
multinomialPpdFromProbs <- function(probs, n.chains = 1L) {
  drawInSplitLayout(probs, n.chains, function(split) {
    d <- dim(split)
    K <- d[length(d)]
    flat <- split
    dim(flat) <- c(prod(d[-length(d)]), K)
    codes <- apply(flat, 1L, function(p) sample.int(K, 1L, prob = p))
    array(codes, d[-length(d)], dimnames(split)[-length(d)])
  })
}

# The posterior predictive draws of an ordinal or multinomial fit at its own
# rows, from its category probabilities 'probs' (K trailing), in the shape of
# its response: a category per draw and row, or on a multinomial fit to count
# rows a count vector, at the row's trials at a training row and at a test
# row whose frame gave them, else at one trial. A row is one observation like
# it, whatever its weight; a training row out of the likelihood and a row of
# weight 0 have NA draws, drawn first so the stream is the one without them.
# predict's weights at the training rows and a test frame's trials
# (fitPpdWeights) are trials instead: each draw the count per category over
# that many trials, a 0 all zeros, the test rows of weight 0 NA.
categoryPpd <- function(object, probs, n.chains, sample) {
  d <- dim(probs)
  nObs <- d[length(d) - 1L]
  ppd <- fitPpdWeights(object, sample)
  if (sample == "test") {
    warnPredictiveTestRowsWeightOne(object)
  }
  countFit <- isTRUE(ppd$trials) ||
    (inherits(object, "bartMultinomial") && !is.factor(object[["y"]]))
  result <- if (isTRUE(ppd$trials)) {
    multinomialCountPpdFromProbs(
      probs,
      rep_len(ppd$weights, nObs),
      n.chains,
      drawZero = TRUE
    )
  } else if (!countFit) {
    multinomialPpdFromProbs(probs, n.chains)
  } else if (sample == "train") {
    multinomialCountPpdFromProbs(probs, rowSums(object[["y"]]), n.chains)
  } else {
    multinomialCountPpdFromProbs(probs, rep_len(1L, nObs), n.chains)
  }
  out <- ppdRowsOut(ppd, nObs)
  if (!any(out)) {
    return(result)
  }
  if (countFit) {
    setCategoryRowsNA(result, which(out))
  } else {
    setObservationsNA(result, which(out))
  }
}

# Whether what predict returns of an ordinal or multinomial fit keeps the
# category margin: its probabilities (type = "ev"), and its posterior
# predictive draws where they are counts - under predict's weights, and on a
# multinomial fit to count rows, at a training row its trials' and at a new
# row the trials it gives or one trial's.
categoryDrawsCount <- function(object, type, weights) {
  type == "ev" ||
    (type == "ppd" &&
      (!is.null(weights) ||
        (inherits(object, "bartMultinomial") && !is.factor(object[["y"]]))))
}

# predict's posterior predictive draws at new rows of an ordinal or
# multinomial fit: under 'weights', or the trials the rows give, the count per
# category over that many new trials, a 0 all zeros; without them the
# response's shape, a category, or on a fit to count rows the count vector of
# one trial, a new row's trials being unknown. Every count vector is drawn by
# the one routine, so on a count fit no weights and weights of 1 draw alike.
newRowCategoryPpd <- function(object, probs, n.chains, weights) {
  countFit <- inherits(object, "bartMultinomial") && !is.factor(object[["y"]])
  if (is.null(weights) && !countFit) {
    return(multinomialPpdFromProbs(probs, n.chains))
  }
  d <- dim(probs)
  nObs <- d[length(d) - 1L]
  multinomialCountPpdFromProbs(
    probs,
    if (is.null(weights)) rep_len(1L, nObs) else rep_len(weights, nObs),
    n.chains,
    drawZero = TRUE
  )
}

# x, its observations on the margin before its last, the categories', with
# the observations 'rows' set to NA in every draw and category
setCategoryRowsNA <- function(x, rows) {
  d <- dim(x)
  index <- rep(list(quote(expr = )), length(d))
  index[[length(d) - 1L]] <- rows
  do.call(`[<-`, c(list(x), index, list(value = NA)))
}

# The count-row counterpart: a Multinomial(n_i, p) count vector per draw and
# row, laid out as probs is (K trailing), a row of zero trials all zeros. Drawn
# as rmultinom draws it, by sequential binomials - category k takes
# Binomial(the trials left, p_k / the probability left) - but one category at
# a time across every (draw, row) at once rather than one call per row. Under
# 'drawZero', for predict's weights, a row of zero trials is drawn at one and
# reported as zeros, so its weight moves no other row's draw.
multinomialCountPpdFromProbs <- function(
  probs,
  trials,
  n.chains = 1L,
  drawZero = FALSE
) {
  drawInSplitLayout(probs, n.chains, function(split) {
    d <- dim(split)
    K <- d[length(d)]
    nObs <- d[length(d) - 1L]
    n.draws <- length(split) %/% (nObs * K)
    flat <- split
    dim(flat) <- c(n.draws * nObs, K)
    remaining <- rep(as.integer(trials), each = n.draws)
    noTrials <- if (drawZero) which(!is.na(remaining) & remaining == 0L)
    remaining[noTrials] <- 1L
    probabilityLeft <- rowSums(flat)
    counts <- matrix(0L, n.draws * nObs, K)
    for (k in seq_len(K - 1L)) {
      conditional <- ifelse(
        probabilityLeft > 0,
        pmin(1, flat[, k] / probabilityLeft),
        0
      )
      counts[, k] <- stats::rbinom(length(remaining), remaining, conditional)
      remaining <- remaining - counts[, k]
      probabilityLeft <- pmax(0, probabilityLeft - flat[, k])
    }
    counts[, K] <- remaining
    counts[noTrials, ] <- 0L
    array(counts, d, dimnames(split))
  })
}

# The posterior-mean n x K probability matrix (colnames = levels(y)), or
# (type = "class") the argmax category of that mean as a factor over the
# original levels - the class-prediction convenience. ci.level opts into a
# per-(observation, category) credible band instead of the posterior mean,
# taken on the full probability draws before the class reduction so it is
# meaningful regardless of 'type'.
fitted.bartMultinomial <- function(
  object,
  type = c("ev", "class", "bart", "forest"),
  sample = c("train", "test"),
  ci.level = NULL,
  ...
) {
  type <- validateType(type, eval(formals(fitted.bartMultinomial)$type))
  if (readsAtTest(object, sample)) {
    return(atTestRead(
      fitted.bartMultinomial,
      object,
      match.call(),
      parent.frame(),
      type,
      first = TRUE
    ))
  }
  sample <- validateSample(
    sample,
    eval(formals(fitted.bartMultinomial)$sample)
  )
  refuseMultinomialLatentType(type)
  refuseUnusedGenericArgs(
    list(...),
    "fitted",
    "bartMultinomial",
    c(
      multinomialUnusedArgs,
      foreignArgsFor(
        fittedForeignReasons,
        names(formals(fitted.bartMultinomial))
      )
    )
  )
  warnUnusedDots(list(...), "fitted", "bartMultinomial")
  refuseClassCiLevel(type, ci.level)
  # a training-side quantity pads back to the caller's own row count through
  # whatever the fit's na.action recorded; the test side never lost a row
  padded <- if (identical(sample, "train")) {
    function(value) padOmittedRows(object[["na.action"]], value)
  } else {
    identity
  }
  probs <- extract.bartMultinomial(object, type = "ev", sample = sample)
  if (!is.null(ci.level)) {
    return(padded(posteriorInterval(probs, ci.level, trailing = 2L)))
  }
  meanProbs <- meanCategoryProbabilities(probs, object$levels)
  if (type == "ev") {
    return(padded(meanProbs))
  }
  padded(categoryFromMeanProbabilities(meanProbs, object$levels))
}

# residuals.bart is y - fitted() on the response scale; a multinomial fit has
# no single scalar response to subtract from, so the per-category analog is
# the observed proportion minus the fitted probability, an n x K matrix
# (columns named by 'levels'). For the labeled-response ingestion
# (bart2Multinomial) the observed proportion is the 1[y = k] indicator; for
# the grouped-count ingestion (bart2MultinomialCounts) it is y / rowSums(y),
# which reduces to the same indicator when every row is a single trial. There
# is no other residual to choose, so 'type' is refused by name.
multinomialResidualsTypeReason <- list(
  type = paste0(
    "the residual is the per-category observed proportion minus the ",
    "fitted probability"
  )
)

residuals.bartMultinomial <- function(object, ...) {
  refuseResidualsSample(list(...))
  refuseUnusedGenericArgs(
    list(...),
    "residuals",
    "bartMultinomial",
    c(
      multinomialUnusedArgs,
      multinomialResidualsTypeReason,
      foreignArgsFor(
        residualsForeignReasons,
        names(formals(residuals.bartMultinomial))
      )
    )
  )
  warnUnusedDots(list(...), "residuals", "bartMultinomial")
  # phat is already padded (fitted's own train-side na.action rule); build
  # 'observed' at the fit's own (unpadded) length and pad it the same way,
  # so the two align before differencing and before phat's own dimnames -
  # already at the padded length - are copied onto the result
  phat <- fitted.bartMultinomial(object, type = "ev")
  y <- object$y
  observed <- if (is.factor(y)) {
    indicator <- matrix(0, length(y), length(object$levels))
    indicator[cbind(seq_along(y), match(y, object$levels))] <- 1
    indicator
  } else {
    # a row with no trial has no observed proportion; as glm's response
    # residual at a zero-weight row, it is observed 0, so its residual is -p
    trials <- rowSums(y)
    y / ifelse(trials == 0, 1, trials)
  }
  observed <- padOmittedRows(object[["na.action"]], observed)
  result <- observed - phat
  dimnames(result) <- dimnames(phat)
  result
}

# Out-of-sample softmax probabilities by replaying the K forests' saved
# trees. Requires a fit kept with keepTrees: a kept
# $fit alone is not enough, since a sampler kept ONLY via keepSampler carries
# no saved trees to replay. Returns a levels-named (n.chains x) n.samples x
# n.new x K probability array, the yhat.test/train convention. type = "bart"
# (the raw per-category latent scale) stays unavailable, as it is for
# extract: only the identified probabilities are recoverable. type = "ppd"
# draws one category per posterior draw from that probability vector via the
# exact same construction extract.bartMultinomial's ppd uses
# (multinomialPpdFromProbs), so the two agree on semantics and encoding; it
# is the only branch that touches the RNG, so the default type = "ev" is
# unchanged and draw-neutral. The replay reads through $fit's own pointer:
# $fit is the K-forest sampler that actually ran, so getPointer() can
# re-create it from stored state after a save/reload.
#
# offset is the per-category shift at the PREDICTED rows, the same name
# predict.bart uses for its own new-row shift (R/generics.R's predict.bart):
# an nNew x K matrix entering the raw fits before the softmax. It is never
# taken from the fit, because these rows are not the fit's rows, so a fit
# trained under a category offset requires one here rather than being served
# the offset-free surface by default - an all-zero matrix asks for that
# surface on purpose. Passing the training offset back at the training rows
# reproduces yhat.train.
predict.bartMultinomial <- function(
  object,
  newdata,
  type = c("ev", "ppd", "bart", "forest", "class"),
  offset = NULL,
  weights = NULL,
  combineChains = TRUE,
  ci.level = NULL,
  na.action = dbarts::na.keepPredictors,
  n.threads = object$fit$control@n.threads,
  ...
) {
  combineChains <- checkCombineChains(combineChains)
  type <- validateType(type, eval(formals(predict.bartMultinomial)$type))
  refuseMultinomialLatentType(type)
  refuseUnusedGenericArgs(
    list(...),
    "predict",
    "bartMultinomial",
    c(
      multinomialUnusedArgs,
      predictOffsetUnusedArgs,
      foreignArgsFor(
        predictForeignReasons,
        names(formals(predict.bartMultinomial))
      )
    )
  )
  warnUnusedDots(list(...), "predict", "bartMultinomial")
  refuseNonNumericOffset(offset)
  refuseClassCiLevel(type, ci.level)
  if (predictsTrainingRows(newdata)) {
    offset <- alignCategoryColumns(
      offset,
      object$levels,
      "offset",
      identical(object$levels.source, "index")
    )
    if (type == "class") {
      return(trainingRowClass(
        object,
        extract.bartMultinomial,
        offset,
        na.action = na.action
      ))
    }
    return(trainingRowDraws(
      object,
      extract.bartMultinomial,
      type,
      offset,
      combineChains,
      ci.level,
      trailing = if (categoryDrawsCount(object, type, weights)) 2L else 1L,
      weights = weights,
      na.action = na.action
    ))
  }
  if (is.null(object[["fit"]]) || !object$fit$control@keepTrees) {
    refuseWithoutTrees("predict")
  }
  if (isAt(newdata)) {
    return(predictAt(
      predict.bartMultinomial,
      object,
      newdata,
      list(offset = offset, weights = weights),
      type = type,
      combineChains = combineChains,
      ci.level = ci.level,
      na.action = na.action,
      n.threads = n.threads,
      trailing = if (categoryDrawsCount(object, type, weights)) 1L else 0L,
      env = parent.frame()
    ))
  }
  # after the fit check, whose absence the default here would otherwise report
  # as a missing slot
  n.threads <- validatePredictThreads(n.threads)
  offset <- alignCategoryColumns(
    offset,
    object$levels,
    "offset",
    identical(object$levels.source, "index")
  )
  newdata <- newRows(newdata)
  weights <- readPredictWeights(weights, numNewRows(newdata))
  # a count fit's new rows giving its trials, and no weights stated, draw at
  # them, as a binomial's do (dec-B741)
  trials <- NULL
  if (type == "ppd" && is.null(weights)) {
    trials <- countNewDataTrials(
      object[["trials.response"]],
      newdata,
      object$K,
      multinomialCountsWhat
    )
  }
  # a missing offset, weight or count row is incomplete the same way an
  # unroutable predictor is (dec-A89)
  column <- if (type == "ppd" && is.null(weights)) {
    newdataWeightsColumn(object, newdata)
  }
  if (type == "ppd" && is.null(weights) && is.null(column) && is.null(trials)) {
    warnPredictiveNewdataWeightOne(object, newdata)
  }
  rows <- preparePredictRows(
    newdata,
    dataPredictors(object$fit$data),
    na.action,
    list(offset = offset, weights = weights, trials = trials, column = column),
    dataMissingSeen(object$fit$data),
    labels = c(
      if (!is.null(trials)) {
        list(
          trials = list(
            subject = countTrialsMissingSubject(trials),
            remedy = ", or state the trials in 'weights'"
          )
        )
      },
      weightsColumnLabels(column)
    )
  )
  if (isTRUE(rows$placeholder)) {
    restoreSeed <- protectRandomSeed()
    on.exit(restoreSeed(), add = TRUE)
  }
  weights <- subsetPredictInput(
    if (is.null(trials)) weights else as.double(trials),
    rows,
    "weights"
  )
  if (type == "ppd" && !is.null(weights)) {
    refuseUnfitPredictiveWeights(object, weights)
  }
  newdata <- rows$x
  offset <- subsetPredictInput(
    offset,
    rows,
    "offset",
    if (!is.null(dataCategoryOffset(object$fit$data))) matrix(0, 1L, object$K)
  )
  if (is.null(offset)) {
    if (!is.null(dataCategoryOffset(object$fit$data))) {
      stop(
        "'offset' is required on a multinomial fit trained with a category ",
        "offset: the predicted rows are not the training rows, so pass ",
        "their own ",
        nrow(newdata),
        " x ",
        object$K,
        " matrix, all-zero for the offset-free surface"
      )
    }
  } else {
    offset <- validateCategoryOffset(
      offset,
      nrow(newdata),
      object$K,
      "'offset'"
    )
  }
  # raw is n.new x K x n.samples (x n.chains), the run's test-channel shape
  raw <- predictCodedTest(object$fit, newdata, offset, n.threads)
  probs <- shapeMultinomialChannel(
    raw,
    object$levels,
    object$n.chains,
    combineChains,
    leadNames = rows$keptNames
  )
  counts <- categoryDrawsCount(object, type, weights)
  if (type == "ppd") {
    probs <- newRowCategoryPpd(object, probs, object$n.chains, weights)
    probs <- holdOutCategoryRows(
      object,
      probs,
      newdataWeightsHeldOut(subsetPredictInput(column, rows, "weights"))
    )
  }
  if (!is.null(ci.level)) {
    return(padPredictedRows(
      posteriorInterval(
        probs,
        ci.level,
        trailing = if (type == "class" || counts) 2L else 1L
      ),
      rows,
      first = TRUE
    ))
  }
  if (type == "class") {
    meanProbs <- meanCategoryProbabilities(probs, object$levels)
    return(padPredictedRows(
      categoryFromMeanProbabilities(meanProbs, object$levels),
      rows
    ))
  }
  padPredictedRows(probs, rows, trailing = if (counts) 1L else 0L)
}

# Shared "Call:" preamble for the print and summary methods. A fit kept with
# keepCall = FALSE stores no call, and one saved by an earlier version the
# placeholder call("NULL"); either is omitted.
printCall <- function(x) {
  if (is.call(x[["call"]]) && !identical(x[["call"]], call("NULL"))) {
    cat(
      "\nCall:\n",
      paste(deparse(x$call), sep = "\n", collapse = "\n"),
      "\n\n",
      sep = ""
    )
  }
  invisible(NULL)
}

print.bartMultinomial <- function(x, ...) {
  printCall(x)
  cat("family: multinomial\n")
  cat("levels: ", paste(x$levels, collapse = ", "), "\n", sep = "")
  cat("n.chains: ", x$n.chains, "\n", sep = "")
  cat("n.trees: ", x$n.trees, "\n", sep = "")
  d <- dim(x$yhat.train)
  # a 4-dim yhat.train (combineChains = FALSE) already separates chains, so
  # d[2L] is per-chain; a 3-dim one (single chain, or combineChains = TRUE,
  # the default) folds the chain margin into d[1L] and must be divided back
  # out
  n.kept <- if (length(d) == 4L) d[2L] else d[1L] %/% x$n.chains
  cat("kept draws (per chain): ", n.kept, "\n", sep = "")
  if (!is.null(x$yhat.test)) {
    dt <- dim(x$yhat.test)
    n.test <- if (length(dt) == 4L) dt[3L] else dt[2L]
    cat("test rows: ", testRowsText(x, n.test), "\n", sep = "")
  }
  invisible(x)
}

# bart2(family = "ordinal") generics. Like
# bartMultinomial, the fit object is class "bartOrdinal" - never "bart" - so the
# K-widened category-probability arrays never fall through to the single-forest
# "bart" methods. Unlike multinomial, ordinal DOES carry a latent scale: the
# cumulative-probit fits are formed from a single latent eta = f(x), so
# type = "bart"/"link" returns that latent (as it does for probit), while
# type = "ev"/"response" returns the n x K category probabilities computed from
# the latent and the sampled thresholds. type = "ppd" draws one category per
# posterior draw. The K-1 threshold draws ride the fit's $thresholds field.
# ordinal has a single forest, so 'forest'/'contribution' refuse for the same
# reason a bart-family single-forest fit does.
ordinalUnusedArgs <- list(
  forest = singleForestReason,
  contribution = singleForestReason
)

extract.bartOrdinal <- function(
  object,
  type = c(
    "ev",
    "ppd",
    "bart",
    "loglik",
    "thresholds",
    "sigma",
    "k",
    "leaf.prior.sd",
    "varcount"
  ),
  sample = c("train", "test"),
  combineChains = TRUE,
  ...
) {
  combineChains <- checkCombineChains(combineChains)
  type <- validateType(type, eval(formals(extract.bartOrdinal)$type))
  if (readsAtTest(object, sample)) {
    return(atTestRead(
      extract.bartOrdinal,
      object,
      match.call(),
      parent.frame(),
      type
    ))
  }
  sampleSupplied <- !missing(sample)
  refuseUnusedGenericArgs(
    list(...),
    "extract",
    "bartOrdinal",
    c(
      ordinalUnusedArgs,
      foreignArgsFor(extractForeignReasons, names(formals(extract.bartOrdinal)))
    )
  )
  warnUnusedDots(list(...), "extract", "bartOrdinal")
  n.chains <- fitNChains(object)

  if (type %in% c("sigma", "k", "leaf.prior.sd")) {
    refuseSampleOnModelType(type, sampleSupplied)
    return(extractParameter(object, type, combineChains))
  }

  if (type %in% c("thresholds", "varcount")) {
    refuseSampleOnModelType(type, sampleSupplied)
    channel <- if (type == "thresholds") object$thresholds else object$varcount
    return(reshapeChainedChannel(channel, n.chains, combineChains, 1L))
  }

  sample <- validateSample(sample, eval(formals(extract.bartOrdinal)$sample))

  if (type == "loglik") {
    if (sample == "test") {
      stop(
        "cannot extract a test sample log-likelihood; no test response exists"
      )
    }
    result <- ordinalLogLik(
      object,
      reshapeChainedChannel(object$yhat.train, n.chains, FALSE, 2L)
    )
    return(combineOrUncombineChains(result, n.chains, combineChains))
  }

  if (type == "bart") {
    latent <- if (sample == "test") {
      object$latent.test
    } else {
      object$latent.train
    }
    if (is.null(latent)) {
      stop(
        "this ordinal fit carries no test channel; refit with 'test' to ",
        "report out-of-sample latent fits"
      )
    }
    return(combineOrUncombineChains(latent, n.chains, combineChains))
  }
  probs <- if (sample == "test") {
    if (is.null(object$yhat.test)) {
      stop(
        "this ordinal fit carries no test channel; refit with 'test' to ",
        "report out-of-sample category probabilities"
      )
    }
    object$yhat.test
  } else {
    object$yhat.train
  }
  probs <- reshapeChainedChannel(probs, n.chains, combineChains, 2L)
  if (type == "ev") {
    return(probs)
  }
  categoryPpd(object, probs, n.chains, sample)
}

# log P(y_i = k | eta, gamma) IS the reported category probability at the
# observed level: the run already stores the cumulative-probit difference,
# so no recomputation from eta/thresholds is needed. probs enters in the split
# (chains x) samples x obs x K layout; the result drops the K margin, the same
# shape type = "ppd" already returns for this family.
ordinalLogLik <- function(object, probs) {
  y <- object[["y"]]
  levels <- object[["levels"]]
  d <- dim(probs)
  K <- d[length(d)]
  nObs <- d[length(d) - 1L]
  n.draws <- length(probs) %/% (nObs * K)
  flat <- probs
  dim(flat) <- c(n.draws * nObs, K)
  k <- match(y, levels)
  idx <- rep(seq_len(nObs), each = n.draws)
  result <- log(flat[cbind(seq_len(n.draws * nObs), k[idx])])
  # a row the active-row mask takes out of the data set has no likelihood to
  # report, as pointwiseLogLikelihood reports it
  active <- object[["active"]]
  if (!is.null(active)) {
    result[active[idx] == 0] <- NaN
  }
  array(result, d[-length(d)], dimnames(probs)[-length(d)])
}

# The posterior-mean n x K probability matrix (colnames = levels), or
# (type = "class") the argmax category as an ordered factor over the original
# levels, or (type = "bart") the posterior-mean latent eta per observation.
# ci.level opts into a credible band instead of the posterior mean, taken on
# the full draws before any mean/class reduction.
fitted.bartOrdinal <- function(
  object,
  type = c("ev", "class", "bart"),
  sample = c("train", "test"),
  ci.level = NULL,
  ...
) {
  type <- validateType(type, eval(formals(fitted.bartOrdinal)$type))
  if (readsAtTest(object, sample)) {
    return(atTestRead(
      fitted.bartOrdinal,
      object,
      match.call(),
      parent.frame(),
      type,
      first = TRUE
    ))
  }
  sample <- validateSample(sample, eval(formals(fitted.bartOrdinal)$sample))
  refuseUnusedGenericArgs(
    list(...),
    "fitted",
    "bartOrdinal",
    c(
      ordinalUnusedArgs,
      foreignArgsFor(fittedForeignReasons, names(formals(fitted.bartOrdinal)))
    )
  )
  warnUnusedDots(list(...), "fitted", "bartOrdinal")
  refuseClassCiLevel(type, ci.level)
  # a training-side quantity pads back to the caller's own row count through
  # whatever the fit's na.action recorded; the test side never lost a row
  padded <- if (identical(sample, "train")) {
    function(value) padOmittedRows(object[["na.action"]], value)
  } else {
    identity
  }
  if (type == "bart") {
    latent <- if (sample == "test") object$latent.test else object$latent.train
    if (is.null(latent)) {
      stop(
        "this ordinal fit carries no test channel; refit with 'test' to ",
        "report out-of-sample latent fits"
      )
    }
    if (!is.null(ci.level)) {
      return(padded(posteriorInterval(latent, ci.level, trailing = 1L)))
    }
    return(padded(channelMeans(latent)))
  }
  probs <- extract.bartOrdinal(object, type = "ev", sample = sample)
  if (!is.null(ci.level)) {
    return(padded(posteriorInterval(probs, ci.level, trailing = 2L)))
  }
  meanProbs <- meanCategoryProbabilities(probs, object$levels)
  if (type == "ev") {
    return(padded(meanProbs))
  }
  padded(categoryFromMeanProbabilities(
    meanProbs,
    object$levels,
    ordered = TRUE
  ))
}

ordinalResidualsTypeReason <- list(
  type = paste0(
    "the residual is the per-category observed-indicator minus the fitted ",
    "probability"
  )
)

# y - fitted() on the response scale has no single scalar for a categorical
# response, so the per-category analog is the observed 1[y = k] indicator minus
# the fitted probability, an n x K matrix (columns named by 'levels').
residuals.bartOrdinal <- function(object, ...) {
  refuseResidualsSample(list(...))
  refuseUnusedGenericArgs(
    list(...),
    "residuals",
    "bartOrdinal",
    c(
      ordinalUnusedArgs,
      ordinalResidualsTypeReason,
      foreignArgsFor(
        residualsForeignReasons,
        names(formals(residuals.bartOrdinal))
      )
    )
  )
  warnUnusedDots(list(...), "residuals", "bartOrdinal")
  phat <- fitted.bartOrdinal(object, type = "ev")
  y <- object$y
  indicator <- matrix(0, length(y), length(object$levels))
  indicator[cbind(seq_along(y), match(y, object$levels))] <- 1
  indicator <- padOmittedRows(object[["na.action"]], indicator)
  dimnames(indicator) <- dimnames(phat)
  indicator - phat
}

# Out-of-sample category probabilities by replaying the saved forest's trees to
# the newdata latent, then differencing the cumulative probit at the STORED
# per-draw thresholds. Requires a fit kept with
# keepTrees. The latent is f + o, as probit's: the fit's offset argument and
# offset() terms evaluated on newdata plus the 'offset' given here.
# type = "bart" returns the replayed latent eta; type = "ppd" draws
# one category per posterior draw. Only ppd touches the RNG, so type = "ev" is
# draw-neutral. The replay reads through $fit's own pointer: $fit is the
# sampler whose engine actually ran, so getPointer() can re-create it from
# stored state after a save/reload. The presence gate re-points to
# thresholds.raw, which this function already reads below and rides the same
# keepTrees gate.
predict.bartOrdinal <- function(
  object,
  newdata,
  type = c("ev", "ppd", "bart", "class"),
  offset = NULL,
  weights = NULL,
  combineChains = TRUE,
  ci.level = NULL,
  na.action = dbarts::na.keepPredictors,
  n.threads = object$fit$control@n.threads,
  ...
) {
  combineChains <- checkCombineChains(combineChains)
  type <- validateType(type, eval(formals(predict.bartOrdinal)$type))
  refuseUnusedGenericArgs(
    list(...),
    "predict",
    "bartOrdinal",
    c(
      ordinalUnusedArgs,
      predictOffsetUnusedArgs,
      foreignArgsFor(predictForeignReasons, names(formals(predict.bartOrdinal)))
    )
  )
  warnUnusedDots(list(...), "predict", "bartOrdinal")
  refuseNonNumericOffset(offset)
  refuseClassCiLevel(type, ci.level)
  if (predictsTrainingRows(newdata)) {
    if (type == "class") {
      return(trainingRowClass(
        object,
        extract.bartOrdinal,
        offset,
        ordered = TRUE,
        na.action = na.action
      ))
    }
    return(trainingRowDraws(
      object,
      extract.bartOrdinal,
      type,
      offset,
      combineChains,
      ci.level,
      trailing = if (categoryDrawsCount(object, type, weights)) 2L else 1L,
      weights = weights,
      na.action = na.action
    ))
  }
  if (is.null(object[["thresholds.raw"]])) {
    refuseWithoutTrees("predict")
  }
  if (isAt(newdata)) {
    return(predictAt(
      predict.bartOrdinal,
      object,
      newdata,
      list(offset = offset, weights = weights),
      type = type,
      combineChains = combineChains,
      ci.level = ci.level,
      na.action = na.action,
      n.threads = n.threads,
      trailing = if (categoryDrawsCount(object, type, weights)) 1L else 0L,
      env = parent.frame()
    ))
  }
  # after the store check, whose absence the default here would otherwise
  # report as a missing slot
  n.threads <- validatePredictThreads(n.threads)
  newdata <- newRows(newdata)
  weights <- readPredictWeights(weights, numNewRows(newdata))
  offset <- predictTermOffset(object$fit$data, newdata, offset)
  column <- if (type == "ppd" && is.null(weights)) {
    newdataWeightsColumn(object, newdata)
  }
  if (type == "ppd" && is.null(weights) && is.null(column)) {
    warnPredictiveNewdataWeightOne(object, newdata)
  }
  rows <- preparePredictRows(
    newdata,
    dataPredictors(object$fit$data),
    na.action,
    list(offset = offset, weights = weights, column = column),
    dataMissingSeen(object$fit$data),
    labels = weightsColumnLabels(column)
  )
  if (isTRUE(rows$placeholder)) {
    restoreSeed <- protectRandomSeed()
    on.exit(restoreSeed(), add = TRUE)
  }
  offset <- subsetPredictInput(offset, rows, "offset")
  weights <- subsetPredictInput(weights, rows, "weights")
  if (type == "ppd" && !is.null(weights)) {
    refuseUnfitPredictiveWeights(object, weights)
  }
  rowNames <- rows$keptNames
  n.chains <- object$n.chains
  # raw is n.new x n.samples (x n.chains): the replayed latent eta + o, the
  # test channel's shape
  raw <- predictCodedTest(object$fit, rows$x, offset, n.threads)
  if (type == "bart") {
    result <- nameObservationMargin(
      convertSamplesForCaller(raw, n.chains, combineChains),
      rowNames
    )
    if (!is.null(ci.level)) {
      return(padPredictedRows(
        posteriorInterval(result, ci.level, trailing = 1L),
        rows,
        first = TRUE
      ))
    }
    return(padPredictedRows(result, rows))
  }
  K <- object$K
  object <- withKeptDraws(object, "thresholds")
  thresholds <- object$thresholds.raw # (K-1) x n.samples x n.chains
  if (length(dim(raw)) == 2L) {
    dim(raw) <- c(dim(raw), 1L)
  }
  n.new <- dim(raw)[1L]
  n.samples <- dim(raw)[2L]
  probs <- array(0, c(n.new, K, n.samples, n.chains))
  for (s in seq_len(n.samples)) {
    for (chain in seq_len(n.chains)) {
      probs[,, s, chain] <-
        ordinalCategoryProbabilities(raw[, s, chain], thresholds[, s, chain])
    }
  }
  if (n.chains == 1L) {
    probs <- array(probs, dim(probs)[1:3])
  }
  probs <- shapeMultinomialChannel(
    probs,
    object$levels,
    n.chains,
    combineChains,
    leadNames = rowNames
  )
  counts <- categoryDrawsCount(object, type, weights)
  if (type == "ppd") {
    probs <- newRowCategoryPpd(object, probs, n.chains, weights)
    probs <- holdOutCategoryRows(
      object,
      probs,
      newdataWeightsHeldOut(subsetPredictInput(column, rows, "weights"))
    )
  }
  if (!is.null(ci.level)) {
    trailing <- if (type == "class" || counts) 2L else 1L
    return(padPredictedRows(
      posteriorInterval(probs, ci.level, trailing = trailing),
      rows,
      first = TRUE
    ))
  }
  if (type == "class") {
    meanProbs <- meanCategoryProbabilities(probs, object$levels)
    return(padPredictedRows(
      categoryFromMeanProbabilities(meanProbs, object$levels, ordered = TRUE),
      rows
    ))
  }
  padPredictedRows(probs, rows, trailing = if (counts) 1L else 0L)
}

print.bartOrdinal <- function(x, ...) {
  printCall(x)
  cat("family: ordinal (cumulative probit)\n")
  cat("levels: ", paste(x$levels, collapse = " < "), "\n", sep = "")
  cat("n.chains: ", x$n.chains, "\n", sep = "")
  cat("n.trees: ", x$n.trees, "\n", sep = "")
  d <- dim(x$yhat.train)
  n.kept <- if (length(d) == 4L) d[2L] else d[1L] %/% x$n.chains
  cat("kept draws (per chain): ", n.kept, "\n", sep = "")
  if (!is.null(x$yhat.test)) {
    dt <- dim(x$yhat.test)
    n.test <- if (length(dt) == 4L) dt[3L] else dt[2L]
    cat("test rows: ", testRowsText(x, n.test), "\n", sep = "")
  }
  invisible(x)
}

# bart2(family = "nbinom") generics. The fit object is class "bartNegbin" -
# never "bart" - so the count arrays never fall through to the single-forest
# "bart" methods. A single forest fits the log mean eta = f(x) + c + o, so
# type = "bart" returns eta, while type = "ev" returns the mean counts
# mu = exp(eta) (the reported posterior mean count) and type = "ppd" draws one
# count per posterior draw from NB(size = r, mu). The per-draw shape r
# rides the fit's $shape field, the count analog of gaussian's sigma, and
# a drawn leaf scale rides $k, as on a bart fit.
# nbinom has a single forest, so 'forest'/'contribution' refuse for the same
# reason a bart-family single-forest fit does.
negbinUnusedArgs <- list(
  forest = singleForestReason,
  contribution = singleForestReason
)

extract.bartNegbin <- function(
  object,
  type = c(
    "ev",
    "ppd",
    "bart",
    "loglik",
    "shape",
    "sigma",
    "k",
    "leaf.prior.sd",
    "varcount"
  ),
  sample = c("train", "test"),
  combineChains = TRUE,
  ...
) {
  combineChains <- checkCombineChains(combineChains)
  type <- validateType(type, eval(formals(extract.bartNegbin)$type))
  if (readsAtTest(object, sample)) {
    return(atTestRead(
      extract.bartNegbin,
      object,
      match.call(),
      parent.frame(),
      type
    ))
  }
  sampleSupplied <- !missing(sample)
  refuseUnusedGenericArgs(
    list(...),
    "extract",
    "bartNegbin",
    c(
      negbinUnusedArgs,
      foreignArgsFor(extractForeignReasons, names(formals(extract.bartNegbin)))
    )
  )
  warnUnusedDots(list(...), "extract", "bartNegbin")
  n.chains <- fitNChains(object)

  if (type %in% c("shape", "sigma", "k", "leaf.prior.sd", "varcount")) {
    refuseSampleOnModelType(type, sampleSupplied)
    if (type == "varcount") {
      return(reshapeChainedChannel(
        object$varcount,
        n.chains,
        combineChains,
        1L
      ))
    }
    return(extractParameter(object, type, combineChains))
  }

  sample <- validateSample(sample, eval(formals(extract.bartNegbin)$sample))

  if (type == "loglik" && sample == "test") {
    stop("cannot extract a test sample log-likelihood; no test response exists")
  }

  latent <- if (sample == "test") object$latent.test else object$latent.train
  mu <- if (sample == "test") object$yhat.test else object$yhat.train
  if (sample == "test" && is.null(mu)) {
    stop(
      "this nbinom fit carries no test channel; refit with 'test' to report ",
      "out-of-sample counts"
    )
  }
  if (type == "bart") {
    return(combineOrUncombineChains(latent, n.chains, combineChains))
  }
  if (type == "loglik") {
    result <- negbinLogLik(
      object,
      combineOrUncombineChains(mu, n.chains, FALSE),
      n.chains
    )
    return(combineOrUncombineChains(result, n.chains, combineChains))
  }
  if (type == "ev") {
    return(combineOrUncombineChains(mu, n.chains, combineChains))
  }
  # type == "ppd": pair mu with shape in a common split layout so the two
  # align regardless of either's own storage, then reshape the result to the
  # caller's request
  muSplit <- combineOrUncombineChains(mu, n.chains, FALSE)
  disp <- heldOrDrawnVec(object, "shape", n.chains, length(muSplit))
  ppd <- fitPpdWeights(object, sample)
  if (sample == "test") {
    warnPredictiveTestRowsWeightOne(object)
  }
  result <- negbinPpd(muSplit, disp, if (isTRUE(ppd$trials)) ppd$weights)
  # a row the fit's own weight holds out, or one out of the likelihood, has
  # NA draws, drawn first so the stream is the one without it
  out <- ppdRowsOut(ppd, dim(muSplit)[length(dim(muSplit))])
  if (any(out)) {
    result <- setObservationsNA(result, which(out))
  }
  combineOrUncombineChains(result, n.chains, combineChains)
}

# l[s,i] = dnbinom(y_i, size = shape[s], mu = yhat.train[s,i]); the
# per-draw shape pairs with the draws the same chain-fastest way the
# gaussian arm pairs sigma (shape is already sigma-shaped). mu enters
# forced to the split (chains x) samples x obs layout so it aligns with
# scalarDrawVec's own normalization regardless of either's own storage.
negbinLogLik <- function(object, mu, n.chains) {
  y <- object[["y"]]
  n.draws <- length(mu) %/% length(y)
  disp <- heldOrDrawnVec(object, "shape", n.chains, length(mu))
  result <- dnbinom(
    rep(y, each = n.draws),
    size = disp,
    mu = as.vector(mu),
    log = TRUE
  )
  # a row of count w is w observations of one density
  weights <- object[["weights"]]
  if (!is.null(weights)) {
    result <- rep(weights, each = n.draws) * result
  }
  # a row the active-row mask takes out of the data set has no likelihood to
  # report, as pointwiseLogLikelihood reports it
  active <- object[["active"]]
  if (!is.null(active)) {
    result[rep(active, each = n.draws) == 0] <- NaN
  }
  array(result, dim(mu), dimnames(mu))
}

# The posterior-mean count per observation (type = "ev"), the posterior-mean
# log mean per observation (type = "bart"), or a Monte Carlo mean over
# ppd draws (type = "ppd"). The observation margin is the array's last
# dimension in every chain layout, so we take the mean over that observation
# margin. ci.level opts into a credible band instead, taken on the full draws
# before the mean.
fitted.bartNegbin <- function(
  object,
  type = c("ev", "ppd", "bart"),
  sample = c("train", "test"),
  ci.level = NULL,
  ...
) {
  type <- validateType(type, eval(formals(fitted.bartNegbin)$type))
  if (readsAtTest(object, sample)) {
    return(atTestRead(
      fitted.bartNegbin,
      object,
      match.call(),
      parent.frame(),
      type,
      first = TRUE
    ))
  }
  sample <- validateSample(sample, eval(formals(fitted.bartNegbin)$sample))
  refuseUnusedGenericArgs(
    list(...),
    "fitted",
    "bartNegbin",
    c(
      negbinUnusedArgs,
      foreignArgsFor(fittedForeignReasons, names(formals(fitted.bartNegbin)))
    )
  )
  warnUnusedDots(list(...), "fitted", "bartNegbin")
  if (sample == "test" && is.null(object$yhat.test)) {
    stop(
      "this nbinom fit carries no test channel; refit with 'test' to report ",
      "out-of-sample counts"
    )
  }
  channel <- switch(
    type,
    bart = if (sample == "test") object$latent.test else object$latent.train,
    ev = if (sample == "test") object$yhat.test else object$yhat.train,
    # the ppd arm is a draw, not a stored channel; extract pairs each mu with
    # its own draw's shape, and the mean over the observation margin
    # below is invariant to the chain layout it returns
    ppd = extract.bartNegbin(object, type = "ppd", sample = sample)
  )
  # a training-side quantity pads back to the caller's own row count through
  # whatever the fit's na.action recorded; the test side never lost a row
  padded <- if (identical(sample, "train")) {
    function(value) padOmittedRows(object[["na.action"]], value)
  } else {
    identity
  }
  if (!is.null(ci.level)) {
    return(padded(posteriorInterval(channel, ci.level, trailing = 1L)))
  }
  padded(channelMeans(channel))
}

negbinResidualsTypeReason <- list(
  type = "the residual is the observed count minus the posterior-mean count"
)

# y - fitted() on the count scale: the observed count minus the posterior-mean
# count, an n-vector (the gaussian residual, on counts).
residuals.bartNegbin <- function(object, ...) {
  refuseResidualsSample(list(...))
  refuseUnusedGenericArgs(
    list(...),
    "residuals",
    "bartNegbin",
    c(
      negbinUnusedArgs,
      negbinResidualsTypeReason,
      foreignArgsFor(
        residualsForeignReasons,
        names(formals(residuals.bartNegbin))
      )
    )
  )
  warnUnusedDots(list(...), "residuals", "bartNegbin")
  padOmittedRows(object[["na.action"]], object$y) -
    fitted.bartNegbin(object, type = "ev")
}

# Out-of-sample mean counts by replaying the saved forest's trees to the newdata
# log mean eta, then mu = exp(eta). A log-exposure offset enters eta
# additively, the fit-time convention. Requires a fit kept with keepTrees.
# type = "bart" returns the replayed log mean; type = "ppd" draws one count per
# posterior draw at that draw's STORED shape r; type = "bart" and "ev"
# read no r. Only ppd touches the RNG, so type = "ev" is draw-neutral. The
# replay reads through $fit's own pointer: $fit is the sampler whose engine
# actually ran, so getPointer() can re-create it from stored state after a
# save/reload. The presence gate is the sampler and its keepTrees.
predict.bartNegbin <- function(
  object,
  newdata,
  type = c("ev", "ppd", "bart"),
  offset = NULL,
  weights = NULL,
  combineChains = TRUE,
  ci.level = NULL,
  na.action = dbarts::na.keepPredictors,
  n.threads = object$fit$control@n.threads,
  ...
) {
  combineChains <- checkCombineChains(combineChains)
  type <- validateType(type, eval(formals(predict.bartNegbin)$type))
  refuseUnusedGenericArgs(
    list(...),
    "predict",
    "bartNegbin",
    c(
      negbinUnusedArgs,
      predictOffsetUnusedArgs,
      foreignArgsFor(predictForeignReasons, names(formals(predict.bartNegbin)))
    )
  )
  warnUnusedDots(list(...), "predict", "bartNegbin")
  refuseNonNumericOffset(offset)
  if (predictsTrainingRows(newdata)) {
    return(trainingRowDraws(
      object,
      extract.bartNegbin,
      type,
      offset,
      combineChains,
      ci.level,
      weights = weights,
      na.action = na.action
    ))
  }
  if (is.null(object[["fit"]]) || !object$fit$control@keepTrees) {
    refuseWithoutTrees("predict")
  }
  if (isAt(newdata)) {
    return(predictAt(
      predict.bartNegbin,
      object,
      newdata,
      list(offset = offset, weights = weights),
      type = type,
      combineChains = combineChains,
      ci.level = ci.level,
      na.action = na.action,
      n.threads = n.threads,
      env = parent.frame()
    ))
  }
  # after the store check, whose absence the default here would otherwise
  # report as a missing slot
  n.threads <- validatePredictThreads(n.threads)
  newdata <- newRows(newdata)
  weights <- readPredictWeights(weights, numNewRows(newdata))
  offset <- predictTermOffset(object$fit$data, newdata, offset)
  # a missing offset or weight row is incomplete the same way an unroutable
  # predictor is (dec-A89)
  column <- if (type == "ppd" && is.null(weights)) {
    newdataWeightsColumn(object, newdata)
  }
  if (type == "ppd" && is.null(weights) && is.null(column)) {
    warnPredictiveNewdataWeightOne(object, newdata)
  }
  rows <- preparePredictRows(
    newdata,
    dataPredictors(object$fit$data),
    na.action,
    list(offset = offset, weights = weights, column = column),
    dataMissingSeen(object$fit$data),
    labels = weightsColumnLabels(column)
  )
  if (isTRUE(rows$placeholder)) {
    restoreSeed <- protectRandomSeed()
    on.exit(restoreSeed(), add = TRUE)
  }
  rowNames <- rows$keptNames
  offset <- subsetPredictInput(offset, rows, "offset")
  weights <- subsetPredictInput(weights, rows, "weights")
  if (type == "ppd" && !is.null(weights)) {
    refuseUnfitPredictiveWeights(object, weights)
  }
  held <- newdataWeightsHeldOut(subsetPredictInput(column, rows, "weights"))
  n.chains <- object$n.chains
  # raw is n.new x n.samples (x n.chains): the replayed log mean eta
  raw <- predictCodedTest(object$fit, rows$x, offset, n.threads)
  if (type == "bart") {
    result <- nameObservationMargin(
      convertSamplesForCaller(raw, n.chains, combineChains),
      rowNames
    )
    if (!is.null(ci.level)) {
      return(padPredictedRows(
        posteriorInterval(result, ci.level, trailing = 1L),
        rows,
        first = TRUE
      ))
    }
    return(padPredictedRows(result, rows))
  }
  if (length(dim(raw)) == 2L) {
    dim(raw) <- c(dim(raw), 1L)
  }
  n.new <- dim(raw)[1L]
  n.samples <- dim(raw)[2L]
  object <- withKeptDraws(object, "shape")
  # n.samples x n.chains; a held shape is not stored per draw
  disp <- if (is.null(object[["shape.raw"]])) {
    matrix(object[["fixed"]][["shape"]], n.samples, n.chains)
  } else {
    object$shape.raw
  }
  means <- array(0, c(n.new, n.samples, n.chains))
  for (s in seq_len(n.samples)) {
    for (chain in seq_len(n.chains)) {
      means[, s, chain] <- negbinMeanCounts(raw[, s, chain])
    }
  }
  if (n.chains == 1L) {
    means <- matrix(means, n.new, n.samples)
  }
  if (type == "ppd") {
    # each count is drawn with its own draw's shape, in the split layout's
    # chain-fastest order as extract.bartNegbin draws, and then taken to the
    # caller's layout, so the counts depend on neither combineChains nor on
    # whether the rows are the training rows
    shapes <- array(
      rep(disp, each = n.new),
      c(n.new, n.samples, n.chains)
    )
    if (n.chains == 1L) {
      shapes <- matrix(shapes, n.new, n.samples)
    }
    means <- combineOrUncombineChains(
      negbinPpd(
        nameObservationMargin(
          convertSamplesForCaller(means, n.chains, FALSE),
          rowNames
        ),
        convertSamplesForCaller(shapes, n.chains, FALSE),
        weights
      ),
      n.chains,
      combineChains
    )
    if (!is.null(held)) {
      means <- setObservationsNA(means, which(held))
    }
  } else {
    means <- nameObservationMargin(
      convertSamplesForCaller(means, n.chains, combineChains),
      rowNames
    )
  }
  if (!is.null(ci.level)) {
    return(padPredictedRows(
      posteriorInterval(means, ci.level, trailing = 1L),
      rows,
      first = TRUE
    ))
  }
  padPredictedRows(means, rows)
}

print.bartNegbin <- function(x, ...) {
  printCall(x)
  cat("family: negative binomial (log link)\n")
  if (is.null(x[["fixed"]][["shape"]])) {
    cat(
      "posterior mean shape (r): ",
      format(mean(x$shape), digits = 4L),
      "\n",
      sep = ""
    )
  } else {
    cat(
      "shape (r): fixed at ",
      format(x[["fixed"]][["shape"]], digits = 4L),
      "\n",
      sep = ""
    )
  }
  cat("n.chains: ", x$n.chains, "\n", sep = "")
  cat("n.trees: ", x$n.trees, "\n", sep = "")
  d <- dim(x$yhat.train)
  n.kept <- if (length(d) == 3L) d[2L] else d[1L] %/% x$n.chains
  cat("kept draws (per chain): ", n.kept, "\n", sep = "")
  if (!is.null(x$yhat.test)) {
    dt <- dim(x$yhat.test)
    n.test <- if (length(dt) == 3L) dt[3L] else dt[2L]
    cat("test rows: ", testRowsText(x, n.test), "\n", sep = "")
  }
  invisible(x)
}

# bart2(family = "hurdle.lognormal") generics. The fit object is class
# "bartHurdle" - never "bart" - holding the two
# conditionally-independent component fits ($zero, a probit fit of
# 1{y > 0} over all n; $positive, a gaussian fit of log(y) over the y > 0
# subset whose x.test is the full-n x). The report-time combine glues their
# posterior draws by sample index (any pairing is a valid joint draw, the parts
# share no parameters) and retransforms the positive part to the natural scale.
#
# type = "prob" is pi(x) = P(y > 0 | x), the zero part's own probability;
# type = "bart"/"link"/"log"
# the positive part's log-scale linear predictor f(x); type = "ev"/"response"
# the combined natural-scale mean via posterior-predictive Monte Carlo,
# E[y | x]_s = pi_s exp(f_s + sigma_s^2 / 2) PER DRAW s then aggregated across
# draws - NOT the biased plug-in of posterior means into one exponential.
# type = "ppd" is the proper bimodal
# predictive the plain gaussian ppd cannot make: per draw a Bernoulli(pi_s)
# spike at zero, else a lognormal exp(f_s + sigma_s z), z ~ N(0, 1).

# Fold the "response"/"link" type aliases onto the canonical "ev"/"bart" (the
# non-hurdle predict/extract/fitted idiom). Validation of the folded value
# against each method's allowed set stays at the call site, since those vary
# (some also reject length-0 input).
foldTypeAliases <- function(type) {
  # a missing or empty type is left for the caller's "type must be in"
  if (is.character(type) && length(type) > 0L && !is.na(type[1L])) {
    if (type[1L] == "response") {
      type[1L] <- "ev"
    } else if (type[1L] == "link") {
      type[1L] <- "bart"
    }
  }
  type
}

# Fold the response/link aliases, then validate the requested type against the
# method's allowed set (its own 'type' formal, evaluated once at the call site
# and passed in) and return the canonical scalar. Centralizes the fold +
# %not_in% + stop shared by the bart predict/extract/fitted methods.
validateType <- function(type, allowed) {
  type <- foldTypeAliases(type)
  if (!is.character(type) || length(type) == 0L || type[1L] %not_in% allowed) {
    stop("type must be in '", paste0(allowed, collapse = "', '"), "'")
  }
  type[1L]
}

# Validate a 'sample' argument (train/test) against the method's own allowed
# set and return the canonical scalar - one wording for every class instead of
# a bare match.arg's "'arg' should be one of ...".
validateSample <- function(sample, allowed) {
  if (!is.character(sample) || sample[1L] %not_in% allowed) {
    stop("sample must be in '", paste0(allowed, collapse = "', '"), "'")
  }
  sample[1L]
}

# The own-class extract/fitted/predict/residuals/summary methods share the
# bart-family generics' NAMES but not their whole vocabulary: a K-widened or
# two-part shape has no single forest to select, no per-observation
# contribution to decompose, no separate test-sample fitted values, and (for
# a fixed-formula residual or vars channel) no caller choice to make. Reading
# a caller-supplied name out of '...' and stopping on the first hit refuses
# these by name instead of letting it fall through silently and discarding
# them.
refuseUnusedGenericArgs <- function(dots, generic, class, reasons) {
  supplied <- intersect(names(reasons), names(dots))
  if (length(supplied) > 0L) {
    stop(
      "'",
      supplied[1L],
      "' is not used by ",
      generic,
      " on a ",
      class,
      " fit: ",
      reasons[[supplied[1L]]]
    )
  }
  # A positional extra is the same caller mistake as a named one, and the more
  # likely one: the sibling method that does take the name takes it in a slot
  # this method's own formals do not reach, so the value lands in '...' and
  # would otherwise be discarded without a word.
  unnamed <- if (is.null(names(dots))) {
    seq_along(dots)
  } else {
    which(!nzchar(names(dots)))
  }
  if (length(unnamed) > 0L) {
    stop(
      generic,
      " on a ",
      class,
      " fit does not support unnamed arguments: ",
      length(unnamed),
      " supplied, the first at position ",
      unnamed[1L],
      " of '...'"
    )
  }
  invisible(NULL)
}

# A name that is a formal on one method of this surface and not on another
# is a caller mistake wherever it is foreign, not an argument to discard.
# Deriving each method's list from its own formals - rather than listing
# the foreign names by hand per class - is what keeps a name added to one
# signature refused on every sibling that does not take it.
foreignArgsFor <- function(reasons, own) {
  reasons[setdiff(names(reasons), own)]
}

# 'forest' selects among the per-forest channels only the "forest" arm
# reports, and among the forests' own k and leaf.prior.sd on a fit that has
# several; every other arm has already recombined them into the reported
# location, so a selection there would silently choose nothing. The model
# parameters and varcount are no recombined location, so they get their own
# wording, and so does a heteroscedastic fit's sigma, which is the variance
# forest's surface rather than a model parameter.
refuseForestSelectionOutsideForestArm <- function(
  type,
  forest,
  heteroscedastic = FALSE,
  numForests = 1L
) {
  if (is.null(forest)) {
    return(invisible(NULL))
  }
  if (type == "sigma" && heteroscedastic) {
    stop(
      "type = \"sigma\" on a heteroscedastic fit is the variance forest's ",
      "per-observation scale, not a per-forest quantity of the mean"
    )
  }
  if (type %in% c("k", "leaf.prior.sd") && numForests > 1L) {
    return(invisible(NULL))
  }
  if (type %in% c("sigma", "k", "leaf.prior.sd", "shape", "thresholds")) {
    stop(
      "type = \"",
      type,
      "\" is a model parameter, not a per-forest quantity"
    )
  }
  if (type == "varcount") {
    stop(
      "type = \"varcount\" keeps every forest on its trailing margin; ",
      "subset that margin"
    )
  }
  if (type != "forest") {
    stop(
      "type = \"",
      type,
      "\" does not support 'forest': every forest is ",
      "already recombined into the location it reports"
    )
  }
  invisible(NULL)
}

# type = "class" is a label, not a quantity with a credible band; the class
# reduction below is otherwise unreachable whenever ci.level is supplied (the
# ci.level branch returns first), so the combination is refused by name
# instead of the ev band being silently returned in the class request's
# place.
refuseClassCiLevel <- function(type, ci.level) {
  if (type == "class" && !is.null(ci.level)) {
    stop(
      "type = \"class\" does not support 'ci.level': a class prediction is ",
      "a label rather than a quantity with a credible band"
    )
  }
  invisible(NULL)
}

# Every own-class family has its own list of names its K-widened or two-part
# shape has no room for; bart did not, so the two names a
# fit-reduction never selects among had nowhere to be refused.
bartUnusedArgs <- list(
  forest = paste0(
    "the reduction is over the combined location, in which every forest ",
    "is already included"
  ),
  contribution = paste0(
    "the per-observation contribution decomposes one forest's fit, and the ",
    "reduction here is over the combined location"
  )
)

survivalTimesReason <- paste0(
  "survival probabilities at 'times' are type = \"survival\" of predict and ",
  "extract, on a fit to survival times"
)

# The derived reason tables the surface's predict/extract/fitted/residuals
# methods compose via foreignArgsFor above, one entry per name that is a
# formal on some method of the generic and foreign on another. Composed
# AFTER a method's own class list (multinomialUnusedArgs and siblings,
# bartUnusedArgs), so a class-specific reason for the same
# name still wins - refuseUnusedGenericArgs reports the first hit in
# 'reasons', and composition order is priority order.
predictForeignReasons <- list(
  times = survivalTimesReason,
  sample = "the fit's stored train and test channels are extract's 'sample'",
  bases = "only an amplitude-coupled multi-forest fit takes 'bases' at the predicted rows",
  contribution = "the per-observation contribution decomposition belongs to extract(type = \"forest\")",
  value = "predict's channel argument is named 'type'"
)

# Every predict method's own dots are otherwise inert (handed nowhere but to
# refuseUnusedGenericArgs above), so a name that survives the blocklist -
# neither a foreign name from another method of this surface nor a
# class-specific one - would otherwise be silently discarded rather than
# pointing the caller at a typo. warnUnusedDots warns on it (never errors,
# so a subclass method forwarding its own extra formals through NextMethod's
# '...' is not refused for arguments its caller legitimately supplied). It is
# package-local rather than base's chkDots, which quotes with the locale's
# fancy quotes before R 4.6; this diagnosis must be matchable by message on
# every R the package supports.

extractReplaysNothingReason <- "extract reads stored channels and replays nothing"
extractForeignReasons <- list(
  times = survivalTimesReason,
  ci.level = "extract returns the draws that fitted() and predict() take a band over",
  newdata = "predict(object, newdata) is the read at new rows",
  offset = extractReplaysNothingReason,
  weights = extractReplaysNothingReason,
  n.threads = extractReplaysNothingReason,
  bases = extractReplaysNothingReason
)

fittedSummarizesNothingReason <- "fitted summarizes stored channels and replays nothing"
fittedForeignReasons <- list(
  times = survivalTimesReason,
  combineChains = "the per-chain draws are extract(object, combineChains = FALSE)",
  sample = "this fit carries no test channel; call predict on newdata",
  newdata = fittedSummarizesNothingReason,
  offset = fittedSummarizesNothingReason,
  weights = fittedSummarizesNothingReason,
  n.threads = fittedSummarizesNothingReason,
  bases = fittedSummarizesNothingReason
)

residualsSummarizeNothingReason <- "residuals summarize stored channels and replay nothing"
residualsForeignReasons <- list(
  times = survivalTimesReason,
  ci.level = "residuals are the observed response minus the posterior-mean fit",
  combineChains = "the per-chain draws are extract(object, combineChains = FALSE)",
  newdata = residualsSummarizeNothingReason,
  offset = residualsSummarizeNothingReason,
  weights = residualsSummarizeNothingReason,
  n.threads = residualsSummarizeNothingReason,
  bases = residualsSummarizeNothingReason
)

# Resolve a hurdle type argument: fold the "response"/"link"/"log" aliases onto
# the canonical "ev"/"bart" and validate against 'allowed' (the predict.bart
# idiom, so a mis-typed request errors rather than silently mis-reporting).
resolveHurdleType <- function(type, allowed) {
  if (is.character(type) && length(type) > 0L) {
    type <- foldTypeAliases(type)
    if (isTRUE(type[1L] == "log")) {
      type[1L] <- "bart"
    }
  }
  if (!is.character(type) || length(type) == 0L || type[1L] %not_in% allowed) {
    stop("type must be in '", paste0(allowed, collapse = "', '"), "'")
  }
  type[1L]
}

hurdleNChains <- function(object) {
  zero <- object$zero
  if (!is.null(zero[["fit"]])) {
    zero$fit$control@n.chains
  } else {
    zero$n.chains
  }
}

# A scalar-per-draw field (sigma, shape, ...) as a flat vector aligned,
# draw for draw, with the fit draws' as.vector order (chain-fastest, then
# sample, then observation - the layout pointwiseLogLikelihood and
# sampleFromPPD pair sigma with fits in); the field may be stored combined
# (flat, chain-major) or split ((n.chains x) n.samples matrix, chain-fastest),
# so it is normalized to the split matrix first, exactly as chainFastest does
# in pointwiseLogLikelihood, THEN recycled across the n.obs draw-blocks with
# rep_len so it aligns with a channel of any shape (combined or split) whose
# trailing margin is the observations - regardless of the field's own
# storage, or of a caller-requested combineChains that differs from it.
scalarDrawVec <- function(x, n.chains, n.total) {
  if (is.null(dim(x))) {
    x <- uncombineChains(as.vector(x), n.chains)
  }
  rep_len(as.vector(x), n.total)
}

# A scalar-per-draw field of a fit (sigma, shape) laid out for `n.total`
# elements by scalarDrawVec, or, where the fit held it, the held value
# repeated: a held value is stored in fit$fixed alone (dec-B376).
heldOrDrawnVec <- function(object, name, n.chains, n.total) {
  channel <- object[[name]]
  if (!is.null(channel)) {
    return(scalarDrawVec(channel, n.chains, n.total))
  }
  held <- object[["fixed"]][[name]]
  if (is.null(held)) {
    return(NULL)
  }
  rep_len(as.double(held), n.total)
}

# Glue the flat, draw-aligned zero-part-probability, positive-log-mean, and
# positive-sigma vectors into the requested channel and reshape to the fit's
# uncombined draw layout ('shape'). Only "ppd" touches the RNG (Bernoulli then
# lognormal), so the default "ev" is draw-neutral.
combineHurdleChannel <- function(
  type,
  piVec,
  fVec,
  sigmaVec,
  shape,
  shapeNames = NULL
) {
  channel <- switch(
    type,
    prob = piVec,
    bart = fVec,
    ev = piVec * exp(fVec + 0.5 * sigmaVec^2),
    ppd = rbinom(length(piVec), 1L, piVec) *
      exp(fVec + sigmaVec * rnorm(length(fVec)))
  )
  array(channel, shape, shapeNames)
}

# A single-forest fit's draws at coded rows, uncombined, as
# predict(type = "ev") and predict(type = "bart") report them: a hurdle
# component's, or a discrete-time hazard fit's per-period hazards.
codedRowDraws <- function(
  component,
  x,
  type,
  n.threads,
  rowNames,
  offset = NULL
) {
  raw <- predictCodedTest(component$fit, x, offset, n.threads)
  if (is.list(raw)) {
    raw <- raw$mean
  }
  result <- convertSamplesFromDbartsToBart(
    raw,
    component$fit$control@n.chains,
    FALSE
  )
  if (type == "ev") {
    result <- probabilityFromLatents(result, component)
  }
  nameObservationMargin(result, rowNames)
}

# The positive part's log-scale draws at the training rows or the test rows,
# both read from its one test channel: the n training rows, which hold the zero
# rows it never trained on, then the m test rows. A fit kept without its
# training fits holds the test rows alone.
hurdleLogMean <- function(object, sample) {
  f <- extract(
    object$positive,
    type = "bart",
    sample = "test",
    combineChains = FALSE
  )
  n <- length(object$y)
  width <- dim(f)[length(dim(f))]
  trainingKept <- !is.null(object$zero[["yhat.train"]])
  columns <- if (!trainingKept) {
    seq_len(width)
  } else if (sample == "train") {
    seq_len(n)
  } else {
    n + seq_len(width - n)
  }
  if (length(columns) == width) {
    return(f)
  }
  index <- rep(list(TRUE), length(dim(f)))
  index[[length(index)]] <- columns
  do.call(`[`, c(list(f), index, list(drop = FALSE)))
}

# The zero part's pi(x), positive log-mean f(x), and positive per-observation
# sigma draws for the combine, each a flat vector in the fit's uncombined
# as.vector order, plus the uncombined 'shape' to fold back to. In-sample reads
# the stored channels - the zero fit's ev over all n, and the positive
# fit's log-scale (bart) fits at the FULL-n rows through its x.test channel (the
# zero rows it never trained on included); out-of-sample replays both saved
# forests at the rows preparePredictRows kept, coded once for each component.
hurdleParts <- function(
  object,
  rows = NULL,
  n.threads = 1L,
  sample = "train",
  offsets = NULL
) {
  if (is.null(rows)) {
    if (sample == "test") {
      refuseWithoutTestDraws(object$zero)
    } else {
      refuseWithoutTrainingDraws(object$zero)
    }
    pi <- extract(
      object$zero,
      type = "ev",
      sample = sample,
      combineChains = FALSE
    )
    f <- hurdleLogMean(object, sample)
  } else {
    pi <- codedRowDraws(
      object$zero,
      rows$x,
      "ev",
      n.threads,
      rows$keptNames,
      offsets$zero
    )
    # the positive part codes the same rows against its own training design;
    # the caller has already been warned about anything the coding says
    positiveTrain <- dataPredictors(object$positive$fit$data)
    positiveX <- suppressTestMatchWarnings(validateXTest(
      if (isTRUE(rows$placeholder)) {
        positiveTrain[1L, , drop = FALSE]
      } else {
        rows$newdata
      },
      positiveTrain,
      refuseMissing = FALSE
    ))
    f <- codedRowDraws(
      object$positive,
      positiveX,
      "bart",
      n.threads,
      rows$keptNames,
      offsets$positive
    )
  }
  sigmaVec <- heldOrDrawnVec(
    object$positive,
    "sigma",
    hurdleNChains(object),
    length(f)
  )
  list(
    pi = as.vector(pi),
    f = as.vector(f),
    sigma = sigmaVec,
    shape = dim(f),
    # the positive part's names: its test rows are the full design
    names = dimnames(f)
  )
}

# The observations (the last margin) at 'index' set to NA.
setObservationsMissing <- function(x, index) {
  if (length(index) == 0L) {
    return(x)
  }
  indices <- rep(list(TRUE), length(dim(x)))
  indices[[length(indices)]] <- index
  do.call(`[<-`, c(list(x), indices, list(value = NA_real_)))
}

# The observations (the last margin) at 'index' kept.
keepObservations <- function(x, index) {
  indices <- rep(list(quote(expr = )), length(dim(x)))
  indices[[length(indices)]] <- index
  do.call(`[`, c(list(x), indices, list(drop = FALSE)))
}

# The weights of the rows a read at 'sample' covers, one per row, or NULL where
# the fit was given none: a row of weight 0 is out of both parts.
hurdleRowWeights <- function(object, sample) {
  weights <- object[[if (sample == "train") "weights" else "weights.test"]]
  if (is.null(weights)) NULL else as.double(weights)
}

finishHurdle <- function(
  parts,
  type,
  n.chains,
  combineChains,
  ci.level,
  weights = NULL
) {
  channel <- combineHurdleChannel(
    type,
    parts$pi,
    parts$f,
    parts$sigma,
    parts$shape,
    parts$names
  )
  # a row of weight 0 is out of both parts, so its predictive draws are NA. The
  # draw is made first, which leaves the random stream and every other row's
  # draw as they are.
  if (type == "ppd" && !is.null(weights)) {
    channel <- setObservationsMissing(channel, which(weights == 0))
  }
  result <- combineOrUncombineChains(channel, n.chains, combineChains)
  if (!is.null(ci.level)) {
    return(posteriorInterval(result, ci.level))
  }
  result
}

# hurdle's two components are each a single forest, so 'forest'/'contribution'
# refuse for the same reason a bart-family single-forest fit does.
hurdleUnusedArgs <- list(
  forest = singleForestReason,
  contribution = singleForestReason
)

extract.bartHurdle <- function(
  object,
  type = c(
    "ev",
    "ppd",
    "prob",
    "bart",
    "loglik",
    "sigma",
    "k",
    "leaf.prior.sd",
    "varcount"
  ),
  sample = c("train", "test"),
  combineChains = TRUE,
  ...
) {
  combineChains <- checkCombineChains(combineChains)
  type <- resolveHurdleType(type, eval(formals(extract.bartHurdle)$type))
  if (readsAtTest(object, sample)) {
    return(atTestRead(
      extract.bartHurdle,
      object,
      match.call(),
      parent.frame(),
      type
    ))
  }
  sampleSupplied <- !missing(sample)
  refuseUnusedGenericArgs(
    list(...),
    "extract",
    "bartHurdle",
    c(
      hurdleUnusedArgs,
      foreignArgsFor(extractForeignReasons, names(formals(extract.bartHurdle)))
    )
  )
  warnUnusedDots(list(...), "extract", "bartHurdle")

  # sigma is positive$sigma, the only one the composition carries; k,
  # leaf.prior.sd and varcount are lists keyed zero/positive, each part's own
  if (type %in% c("sigma", "k", "leaf.prior.sd", "varcount")) {
    refuseSampleOnModelType(type, sampleSupplied)
    n.chains <- hurdleNChains(object)
    if (type == "sigma") {
      return(extractParameter(object$positive, "sigma", combineChains))
    }
    parts <- object[c("zero", "positive")]
    if (type == "varcount") {
      return(lapply(parts, function(part) {
        reshapeChainedChannel(part$varcount, n.chains, combineChains, 1L)
      }))
    }
    return(lapply(parts, extractParameter, type, combineChains))
  }

  sample <- validateSample(sample, eval(formals(extract.bartHurdle)$sample))
  if (type == "loglik" && sample == "test") {
    stop("cannot extract a test sample log-likelihood; no test response exists")
  }
  n.chains <- hurdleNChains(object)
  if (type == "loglik") {
    return(combineOrUncombineChains(
      hurdleLogLik(object),
      n.chains,
      combineChains
    ))
  }
  if (type == "ppd" && sample == "test") {
    warnPredictiveTestRowsWeightOne(object, object$zero)
  }
  finishHurdle(
    hurdleParts(object, sample = sample),
    type,
    n.chains,
    combineChains,
    NULL,
    hurdleRowWeights(object, sample)
  )
}

# Reuses hurdleParts() verbatim: the pi/f/sigma draws the ev/ppd channels
# already glue, flat and draw-aligned, at ALL n rows (the zero part's own
# channel; the positive part's x.test channel, zero rows included). y == 0
# rows take the zero part's own log(1 - pi); y > 0 rows take the zero part's
# log(pi) plus the lognormal density of y on its NATURAL scale (a -log(y)
# Jacobian against the stored log-scale channel) - comparable to any other
# model of y, not of log(y); NO truncation, since the positive part's
# lognormal support is already (0, Inf) - a future truncated (count) hurdle
# would need one and must not reuse this formula unchanged. This is NOT the
# sum of the two components' own loglik channels: the positive fit's channel
# covers only its y > 0 rows, sits on the log scale, and carries no Jacobian.
hurdleLogLik <- function(object) {
  parts <- hurdleParts(object)
  y <- object[["y"]]
  n.draws <- length(parts$f) %/% length(y)
  yRep <- rep(y, each = n.draws)
  positive <- yRep > 0
  result <- numeric(length(parts$f))
  result[!positive] <- log1p(-parts$pi[!positive])
  result[positive] <- log(parts$pi[positive]) +
    dnorm(
      log(yRep[positive]),
      parts$f[positive],
      parts$sigma[positive],
      log = TRUE
    ) -
    log(yRep[positive])
  # a row of weight 0 is out of the fit, and its likelihood is NaN
  weights <- hurdleRowWeights(object, "train")
  if (!is.null(weights)) {
    result[rep(weights, each = n.draws) == 0] <- NaN
  }
  array(result, parts$shape, parts$names)
}

fitted.bartHurdle <- function(
  object,
  type = c("ev", "ppd", "prob", "bart"),
  sample = c("train", "test"),
  ci.level = NULL,
  ...
) {
  type <- resolveHurdleType(type, eval(formals(fitted.bartHurdle)$type))
  if (readsAtTest(object, sample)) {
    return(atTestRead(
      fitted.bartHurdle,
      object,
      match.call(),
      parent.frame(),
      type,
      first = TRUE
    ))
  }
  sample <- validateSample(sample, eval(formals(fitted.bartHurdle)$sample))
  refuseUnusedGenericArgs(
    list(...),
    "fitted",
    "bartHurdle",
    c(
      hurdleUnusedArgs,
      foreignArgsFor(fittedForeignReasons, names(formals(fitted.bartHurdle)))
    )
  )
  warnUnusedDots(list(...), "fitted", "bartHurdle")
  draws <- extract(object, type = type, sample = sample, combineChains = TRUE)
  # the training rows pad back to the caller's own row count through whatever
  # the fit's na.action recorded; the test rows are all the caller's
  pad <- if (sample == "train") {
    function(value) padOmittedRows(object[["na.action"]], value)
  } else {
    identity
  }
  if (!is.null(ci.level)) {
    return(pad(posteriorInterval(draws, ci.level)))
  }
  pad(channelMeans(draws))
}

residuals.bartHurdle <- function(object, type = "ev", ...) {
  # natural-scale residual against the stored original response over all n;
  # call the method by name (the residuals.bart idiom) so the package namespace
  # need not import the stats fitted generic
  refuseResidualsSample(list(...))
  refuseUnusedGenericArgs(
    list(...),
    "residuals",
    "bartHurdle",
    c(
      hurdleUnusedArgs,
      foreignArgsFor(
        residualsForeignReasons,
        names(formals(residuals.bartHurdle))
      )
    )
  )
  warnUnusedDots(list(...), "residuals", "bartHurdle")
  padOmittedRows(object[["na.action"]], object$y) -
    fitted.bartHurdle(object, type = type)
}

# Out-of-sample combined draws by replaying BOTH saved forests at newdata and
# gluing them the same way the in-sample channels are. Requires a fit kept
# with keepTrees (both components keep trees
# when the hurdle does).
predict.bartHurdle <- function(
  object,
  newdata,
  type = c("ev", "ppd", "prob", "bart"),
  offset = NULL,
  weights = NULL,
  combineChains = TRUE,
  ci.level = NULL,
  na.action = dbarts::na.keepPredictors,
  n.threads = object$zero$fit$control@n.threads,
  ...
) {
  combineChains <- checkCombineChains(combineChains)
  type <- resolveHurdleType(type, eval(formals(predict.bartHurdle)$type))
  refuseUnusedGenericArgs(
    list(...),
    "predict",
    "bartHurdle",
    c(
      hurdleUnusedArgs,
      predictNoOffsetUnusedArgs,
      foreignArgsFor(predictForeignReasons, names(formals(predict.bartHurdle)))
    )
  )
  warnUnusedDots(list(...), "predict", "bartHurdle")
  given <- splitHurdleOffset(offset)
  if (predictsTrainingRows(newdata)) {
    return(hurdleTrainingDraws(
      object,
      type,
      given,
      weights,
      combineChains,
      ci.level,
      na.action
    ))
  }
  if (is.null(object$zero[["fit"]]) || !object$zero$fit$control@keepTrees) {
    refuseWithoutTrees("predict")
  }
  if (isAt(newdata)) {
    return(predictAt(
      predict.bartHurdle,
      object,
      newdata,
      list(offset = offset, weights = weights),
      type = type,
      combineChains = combineChains,
      ci.level = ci.level,
      na.action = na.action,
      n.threads = n.threads,
      env = parent.frame()
    ))
  }
  newdata <- newRows(newdata)
  weights <- readPredictWeights(weights, numNewRows(newdata))
  # after the zero fit check, whose absence the default here would
  # otherwise report as a missing slot
  n.threads <- validatePredictThreads(n.threads)
  n.chains <- hurdleNChains(object)
  # both parts share one routable set (refuseHurdlePositiveMissingness), so
  # the rows are resolved once, against the zero part's design
  # each part's recorded offset is evaluated on newdata, and one given adds to
  # its part's (dec-B184); a missing value in either marks its row incomplete
  offsets <- list(
    zero = hurdlePartOffset(object$zero, newdata, given$zero, "zero"),
    positive = hurdlePartOffset(
      object$positive,
      newdata,
      given$positive,
      "positive"
    )
  )
  # no weights stated, the zero part's weights column found in newdata is read
  # as a stated 0 or 1 is (dec-B648)
  fromColumn <- type == "ppd" && is.null(weights)
  if (fromColumn) {
    weights <- newdataWeightsColumn(object$zero, newdata)
    fromColumn <- !is.null(weights)
    if (!fromColumn) {
      warnPredictiveNewdataWeightOne(object, newdata, object$zero)
    }
  }
  rows <- preparePredictRows(
    newdata,
    dataPredictors(object$zero$fit$data),
    na.action,
    list(
      offset = if (!all(vapply(offsets, is.null, NA))) {
        (if (is.null(offsets$zero)) 0 else offsets$zero) +
          (if (is.null(offsets$positive)) 0 else offsets$positive)
      },
      weights = weights
    ),
    dataMissingSeen(object$zero$fit$data),
    labels = if (fromColumn) {
      list(weights = weightsColumnLabels(weights)$column)
    }
  )
  if (isTRUE(rows$placeholder)) {
    restoreSeed <- protectRandomSeed()
    on.exit(restoreSeed(), add = TRUE)
  }
  offsets <- lapply(
    offsets,
    subsetPredictInput,
    rows = rows,
    argument = "offset"
  )
  weights <- subsetPredictInput(weights, rows, "weights")
  # only a posterior predictive draw reads a weight: 1 draws a held-out row as
  # a new observation, 0 holds it out
  if (type == "ppd" && !is.null(weights)) {
    refuseUnfitPredictiveWeights(object, weights)
  } else {
    weights <- NULL
  }
  object$positive <- withKeptDraws(object$positive, "sigma")
  parts <- hurdleParts(object, rows, n.threads, offsets = offsets)
  padPredictedRows(
    finishHurdle(
      parts,
      type,
      n.chains,
      combineChains,
      ci.level,
      if (!is.null(weights)) {
        rep_len(as.double(weights), parts$shape[length(parts$shape)])
      }
    ),
    rows,
    first = !is.null(ci.level)
  )
}

# The positive part with the first n columns of its test channel, the training
# rows, moved onto the offset given there. A fit stores the offset of those rows
# as the first n of its offset.test, and the part's own training channel holds
# the positive rows alone.
withPositiveTrainingOffset <- function(object, offset, nObs) {
  yhat <- object$yhat.test
  width <- dim(yhat)[length(dim(yhat))]
  old <- object[["offset.test"]]
  shift <- trainingOffsetShift(
    object,
    offset,
    nObs,
    old = if (!is.null(old)) old[seq_len(nObs)]
  )
  object$yhat.test <- shiftObservations(
    yhat,
    c(shift, rep(0, width - nObs))
  )
  object
}

# An offset given to predict as one number or vector, which enters the positive
# part, or as list(zero = , positive = ), either left out.
splitHurdleOffset <- function(offset) {
  result <- list(zero = NULL, positive = NULL)
  if (is.null(offset)) {
    return(result)
  }
  if (is.list(offset) && !is.data.frame(offset)) {
    labels <- names(offset)
    if (
      is.null(labels) ||
        anyNA(labels) ||
        any(!labels %in% c("zero", "positive")) ||
        anyDuplicated(labels)
    ) {
      stop(
        "'offset' written as a list is named 'zero' and 'positive' (either ",
        "may be left out)",
        call. = FALSE
      )
    }
    result[labels] <- offset
  } else {
    result["positive"] <- list(offset)
  }
  for (element in result) {
    refuseNonNumericOffset(element)
  }
  result
}

# A part's offset at newdata: its recorded argument and offset() terms
# evaluated there, and what the caller gave added.
hurdlePartOffset <- function(part, newdata, offset, name) {
  own <- atOwn(newdata, paste0("offset.", name))
  if (!is.null(own)) {
    return(own[[1L]])
  }
  tryCatch(
    predictTermOffset(part$fit$data, newdata, offset),
    error = function(e) {
      stop(
        "the ",
        name,
        " part's offset: ",
        conditionMessage(e),
        call. = FALSE
      )
    }
  )
}

# The combined draws at the training rows with no newdata: read off the stored
# draws (dec-B341), under the weights given, which replace the fit's own for the
# predictive draw alone (dec-B470). A weight that is missing marks its row
# incomplete, and na.action answers it as it does at newdata (dec-B482): the row
# is drawn at a stand-in, which leaves the stream and every other row's draw as
# they are, and then set aside.
hurdleTrainingDraws <- function(
  object,
  type,
  given,
  weights,
  combineChains,
  ci.level,
  na.action
) {
  givenOffset <- !all(vapply(given, is.null, NA))
  if (!is.null(weights) || givenOffset) {
    refuseWithoutTrainingDraws(object$zero)
  }
  nObs <- length(object$y)
  if (!is.null(weights)) {
    weights <- readTrainingRowWeights(nObs, weights)
  }
  for (name in names(given)) {
    given[name] <- list(
      valuePerRow(given[[name]], "offset", nObs, rows = "training row")
    )
  }
  rows <- trainingRowsAnswered(
    nObs,
    na.action,
    if (givenOffset) {
      (if (is.null(given$zero)) 0 else given$zero) +
        (if (is.null(given$positive)) 0 else given$positive)
    },
    weights
  )
  if (!is.null(rows)) {
    weights <- fillMissingChannel(weights, 1)
    given <- lapply(given, fillMissingChannel, 0)
  }
  # an offset given replaces its part's at the training rows, read off the stored
  # draws: the zero part's training channel is shifted, and the positive part's
  # are the first n columns of its test channel
  if (!is.null(given$zero)) {
    object$zero <- withTrainingOffset(object$zero, given$zero)
  }
  if (!is.null(given$positive)) {
    object$positive <- withPositiveTrainingOffset(
      object$positive,
      given$positive,
      nObs
    )
  }
  used <- if (!is.null(weights) && type == "ppd") {
    refuseUnfitPredictiveWeights(object, weights)
    rep_len(as.double(weights), nObs)
  } else {
    hurdleRowWeights(object, "train")
  }
  if (!is.null(rows) && rows$placeholder) {
    restoreSeed <- protectRandomSeed()
    on.exit(restoreSeed(), add = TRUE)
  }
  result <- finishHurdle(
    hurdleParts(object),
    type,
    hurdleNChains(object),
    combineChains,
    NULL,
    used
  )
  if (!is.null(rows)) {
    rows$names <- dimnames(result)[[length(dim(result))]]
    result <- keepObservations(
      result,
      if (rows$placeholder) 1L else which(rows$keep)
    )
  }
  if (!is.null(ci.level)) {
    result <- posteriorInterval(result, ci.level)
  }
  if (is.null(rows)) {
    return(result)
  }
  padPredictedRows(result, rows, first = !is.null(ci.level))
}

print.bartHurdle <- function(x, ...) {
  printCall(x)
  cat("family: hurdle.lognormal (probit zero part + lognormal positive part)\n")
  cat("zero n (all rows): ", length(x$zero$y), "\n", sep = "")
  cat("positive-part n (y > 0): ", length(x$positive$y), "\n", sep = "")
  invisible(x)
}

# The gaussian posterior predictive's noise scale, in the split layout's
# chain-fastest order sampleFromPPD draws in: the per-draw scalar sigma
# recycled across the observation margin, or a heteroscedastic fit's own
# per-observation s(x), which is already on the response scale and so stands
# in for sigma rather than scaling it. A case weight is a precision multiplier
# on whichever of the two it is, giving sd_i = scale_i / sqrt(w_i).
ppdNoiseScale <- function(sigma, s, weights, n.obs, n.draws) {
  sd <- if (is.null(s)) {
    rep_len(as.vector(sigma), n.obs * n.draws)
  } else if (length(s) != n.obs * n.draws) {
    stop("the fit's 's(x)' draws do not match its predicted draws")
  } else {
    as.vector(s)
  }
  if (!is.null(weights)) {
    sd <- sd * rep(sqrt(1 / weights), each = n.draws)
  }
  sd
}

# The posterior predictive noise at scale 'sd', laid out as ppdNoiseScale lays
# it out: gaussian, or, given a student() fit's per-draw degrees of freedom
# (chain-fastest, as sigma), t with each draw's own, sd * t_nu.
ppdNoise <- function(n, sd, df = NULL) {
  if (is.null(df)) {
    return(rnorm(n, 0, sd))
  }
  sd * stats::rt(n, rep_len(as.vector(df), n))
}

# the number of draws the noise scale spans: one per sigma draw, or, on a
# heteroscedastic fit, which carries no sigma, one per row of s(x)'s draws
ppdNumDraws <- function(sigma, s, n.obs) {
  if (is.null(s)) length(sigma) else length(s) %/% n.obs
}

# ev (expected value) enters in the caller's requested layout: chains split
# ((n.chains x) n.samples x n.obs, obs last) or chains combined ((n.chains *
# n.samples) x n.obs, chain-blocked rows - all of chain 1's samples, then
# chain 2's). Every family draws in the split layout's chain-fastest order,
# then reshapes to the caller's shape with the same combineChains() helper
# the stored draws go through, so a combined and a split ppd draw from the
# same seed agree bit-for-bit after accounting for row order. Gaussian draws
# noise in sigma's chain-fastest order, normalized below from whichever of
# its two storage layouts the fit used (combined: flat, chain-major; split:
# (n.chains x) n.samples matrix, already chain-fastest) - and adds it
# (reshaped when ev is combined); binary draws rbinom against the
# split-order probabilities and reshapes the outcome, since the draw
# depends on ev and cannot be reshaped after the fact. Single chain and
# already-split ev take the flat path unchanged. n.chains is needed only to
# perform that reshape. s carries a heteroscedastic fit's per-observation
# residual scale in that same split layout (heteroscedasticScale); it is NULL
# for a homoscedastic fit, whose scale is the per-draw scalar sigma.
#
# 'weights' are the fit's own at its training or test rows, each row drawn as
# one observation like it, or, under 'trials', predict's, which on a binary
# fit are the trial counts of the draw, Binomial(w, p), a 0 drawing 0. On a
# gaussian-type fit both are precisions, sd sigma / sqrt(w), or under
# weights.type = "frequency" counts whose draw is one observation at sd sigma.
# A row of weight 0 the draw does not count as trials, and each row 'out'
# names (the training rows out of the likelihood), are drawn as a row of
# weight 1 and then set to NA, so the random stream is the one a draw without
# them consumes.
sampleFromPPD <- function(
  ev,
  object,
  weights,
  n.chains = 1L,
  s = NULL,
  trials = FALSE,
  out = NULL
) {
  oldSeed <- NULL
  if (!is.null(object[["seed"]])) {
    oldSeed <- .GlobalEnv$.Random.seed
    .GlobalEnv$.Random.seed <- object$seed
  }

  responseIsBinary <- fitIsBinary(object)
  sigma <- object$sigma
  # a held sigma is stored in fit$fixed alone (dec-B376): one value per draw
  if (
    is.null(sigma) &&
      !responseIsBinary &&
      !is.null(object[["fixed"]][["sigma"]])
  ) {
    sigma <- rep(
      object[["fixed"]][["sigma"]],
      length(ev) %/% dim(ev)[length(dim(ev))]
    )
  }
  if (!responseIsBinary && !is.null(sigma) && is.null(dim(sigma))) {
    sigma <- uncombineChains(as.vector(sigma), n.chains)
  }

  # a student() fit's noise is t with each draw's own degrees of freedom,
  # one scalar per draw as sigma is and paired with it the same way, as the
  # pointwise log-likelihood pairs them
  df <- NULL
  if (fitIsStudent(object)) {
    df <- object[["resid.df"]]
    if (is.null(df)) {
      stop(
        "posterior predictive sampling needs the fit's per-draw residual ",
        "degrees of freedom, which it does not store"
      )
    }
    if (is.null(dim(df))) {
      df <- uncombineChains(as.vector(df), n.chains)
    }
  }

  # a weight of 0 holds a row out of the fit and leaves it no noise scale, sd
  # sigma / sqrt(w), so its draws are NA. The row is drawn at weight 1 and its
  # draws overwritten, which leaves the random stream and every other row's
  # draw as they are. A binary draw's trial counts stay, and a weight that
  # counts copies of a row draws one observation, at unit weight.
  heldOut <- if (is.null(out)) integer(0L) else which(out)
  countsTrials <- responseIsBinary && trials
  # a row of 0 trials is drawn at one and reported as 0 successes, so its
  # weight moves no other row's draw
  noTrials <- integer(0L)
  if (!is.null(weights) && countsTrials) {
    weights <- rep_len(weights, dim(ev)[length(dim(ev))])
    noTrials <- which(!is.na(weights) & weights == 0)
    weights[noTrials] <- 1
  }
  if (!is.null(weights) && !countsTrials) {
    weights <- rep_len(weights, dim(ev)[length(dim(ev))])
    heldOut <- union(heldOut, which(is.na(weights) | weights == 0))
    weights[heldOut] <- 1
    if (!ppdReadsWeightAsPrecision(object)) {
      weights <- NULL
    }
  }

  if (is.null(weights)) {
    if (responseIsBinary) {
      if (n.chains > 1L && length(dim(ev)) < 3L) {
        # ev is combined (chain-blocked rows). Draw in the split layout's
        # chain-fastest order and reshape with combineChains, so a combined
        # and a split draw from the same seed agree bit-for-bit (the gaussian
        # branch's guarantee), instead of consuming the RNG stream in the
        # combined layout's differing order.
        ev.split <- uncombineChains(ev, n.chains)
        draws <- rbinom(length(ev), 1L, as.vector(ev.split))
        result <- combineChains(array(draws, dim(ev.split)))
        dimnames(result) <- dimnames(ev)
      } else if (length(dim(ev)) > 2L) {
        result <- array(
          rbinom(length(ev), 1L, ev),
          dim(ev),
          dimnames = dimnames(ev)
        )
      } else {
        result <- matrix(
          rbinom(length(ev), 1L, ev),
          nrow(ev),
          ncol(ev),
          dimnames = list(rownames(ev), colnames(ev))
        )
      }
    } else {
      n.obs <- dim(ev)[length(dim(ev))]
      n.draws <- ppdNumDraws(sigma, s, n.obs)
      noise <- ppdNoise(
        n.obs * n.draws,
        ppdNoiseScale(sigma, s, NULL, n.obs, n.draws),
        df
      )
      if (n.chains > 1L && length(dim(ev)) < 3L) {
        noise <- combineChains(array(
          noise,
          c(n.chains, n.draws %/% n.chains, n.obs)
        ))
      }
      result <- ev + noise
    }
  } else {
    if (responseIsBinary) {
      # a weight-w row is w iid bernoulli trials; the coherent posterior
      # predictive draw is the number of successes, rbinom(, w, ev), not a
      # bernoulli draw scaled by w. size is recycled to match ev's own
      # column-major fill so each obs's weight lines up with its draws.
      if (n.chains > 1L && length(dim(ev)) < 3L) {
        # combined ev: draw in the split layout's chain-fastest order and
        # reshape, matching the unweighted binary and gaussian branches so a
        # combined and a split draw from the same seed agree bit-for-bit.
        ev.split <- uncombineChains(ev, n.chains)
        size <- rep(weights, each = prod(dim(ev.split)[1L:2L]))
        draws <- rbinom(length(ev), size, as.vector(ev.split))
        result <- combineChains(array(draws, dim(ev.split)))
        dimnames(result) <- dimnames(ev)
      } else if (length(dim(ev)) > 2L) {
        size <- rep(weights, each = prod(dim(ev)[1L:2L]))
        result <- array(
          rbinom(length(ev), size, ev),
          dim(ev),
          dimnames = dimnames(ev)
        )
      } else {
        size <- rep(weights, each = nrow(ev))
        result <- matrix(
          rbinom(length(ev), size, ev),
          nrow(ev),
          ncol(ev),
          dimnames = list(rownames(ev), colnames(ev))
        )
      }
    } else {
      n.obs <- dim(ev)[length(dim(ev))]
      n.draws <- ppdNumDraws(sigma, s, n.obs)
      sd <- ppdNoiseScale(sigma, s, weights, n.obs, n.draws)
      noise <- ppdNoise(n.obs * n.draws, sd, df)
      if (n.chains > 1L && length(dim(ev)) < 3L) {
        noise <- combineChains(array(
          noise,
          c(n.chains, n.draws %/% n.chains, n.obs)
        ))
      }
      result <- ev + noise
    }
  }
  if (!is.null(oldSeed)) {
    .GlobalEnv$.Random.seed <- oldSeed
  }

  if (length(noTrials) > 0L) {
    result <- setObservationsNA(result, noTrials, 0L)
  }
  if (length(heldOut) > 0L) {
    result <- setObservationsNA(result, heldOut)
  }
  result
}

# x with its observations 'rows' (the last margin) set to NA, or to 'value',
# in every draw
setObservationsNA <- function(x, rows, value = NA) {
  d <- dim(x)
  perObservation <- prod(d[-length(d)])
  x[
    rep(seq_len(perObservation), length(rows)) +
      rep((rows - 1L) * perObservation, each = perObservation)
  ] <- value
  x
}

# The tree count of each forest of a kept sampler, in the forests' order:
# from the engine, or from the model's forest records, which hold the same
# counts, where the sampler's pointer did not survive a reload. A model of one
# forest, or a multinomial one, reads its one record.
fitTreeCounts <- function(fit) {
  records <- fit$model@forests
  if (length(records) < 2L) {
    return(records[[1L]]@n.trees)
  }
  if (!.Call(C_dbarts_bartcore_isValidPointer, fit$pointer)) {
    return(vapply(records, methods::slot, 0L, "n.trees"))
  }
  vapply(
    seq_along(records),
    function(index) bartcoreForestTreeCount(fit$pointer, index - 1L),
    0L
  )
}

# family/chain-count/tree-count/burn-in/kept-draws synopsis for print.bart,
# built only from fields that exist regardless of keepCall and keepSampler -
# so a fit created with keepCall = FALSE still prints something useful. n.trees and
# n.burn are only recoverable when the sampler itself was kept (keepTrees/
# keepSampler = TRUE); they are omitted otherwise, since the fit object
# does not retain them on its own. The kept draws are counted from the draws
# the fit stores, which a kept sampler run further or given another control
# does not change.
fitSynopsis <- function(x) {
  fit <- x[["fit"]]

  n.chains <- if (!is.null(fit)) fit$control@n.chains else x$n.chains
  control <- if (!is.null(fit)) fit$control else NULL

  varcountDims <- dim(x[["varcount"]])
  # a multi-forest fit's varcount carries a trailing forest margin (the
  # shapeMultinomialChannel shape: draws x p x n.forests), so its rank is one
  # higher throughout and the single-forest arms below would read the predictor
  # count as the draw count. n.forests, not the rank, is what separates the two
  # - a single-forest uncombined varcount is rank 3 as well.
  n.forests <- fitNumForests(x)
  n.kept <- if (is.null(varcountDims)) {
    if (!is.null(control)) control@n.samples else NA_integer_
  } else if (n.forests > 1L) {
    if (length(varcountDims) == 4L) {
      varcountDims[2L]
    } else {
      varcountDims[1L] %/% n.chains
    }
  } else if (length(varcountDims) == 3L) {
    varcountDims[2L]
  } else if (n.chains > 1L) {
    varcountDims[1L] %/% n.chains
  } else {
    varcountDims[1L]
  }

  cat("family: ", fitFamily(x), "\n", sep = "")
  cat("n.chains: ", n.chains, "\n", sep = "")
  if (!is.null(control)) {
    # the block below shows a fit of several forests' counts, and their total
    if (is.null(attr(x, "forest.trees", exact = TRUE))) {
      cat("n.trees: ", toString(fitTreeCounts(fit)), "\n", sep = "")
    }
    cat("n.burn: ", control@n.burn, "\n", sep = "")
  }
  if (!is.na(n.kept)) {
    cat("kept draws (per chain): ", n.kept, "\n", sep = "")
  }
  if (!is.null(x[["monotone.prior"]])) {
    cat("monotone prior: ", x[["monotone.prior"]], "\n", sep = "")
  }
  writeLines(fitForestLines(x))
  invisible(NULL)
}

print.bart <- function(x, ...) {
  printCall(x)
  # a fit saved by 0.9-x shows its call and says what to do as a note: print
  # is the one door that can answer without the trees
  if (samplerSavedBy09x(x[["fit"]])) {
    message("Note: ", savedBy09xSentence())
    return(invisible(x))
  }
  fitSynopsis(x)
  invisible(x)
}
