# expects n.pars x n.samples x n.chains if n.chains > 1
# returns n.chains x n.samples x n.pars or (n.chains x n.samples) x n.pars
#
# for quantities such as yhat.train, n.pars is n.obs; for sigma, it is 1
# and the dimension is dropped
#
# when combineChains is TRUE and n.chains > 1, the chain margin collapses
# chain-major regardless of n.pars: chain 1's whole run, then chain 2's,
# and so on - so a combined draw index means the same thing for every
# field a fit returns (sigma, k, yhat.train, varcount, ...)
#
# preserves the per-parameter dimnames if they exist
convertSamplesFromDbartsToBart <-
  function(
    samples,
    n.chains = dim(samples)[length(dim(samples))],
    combineChains = FALSE
  ) {
    if (!combineChains) {
      ifelse_3(
        is.null(dim(samples)),
        length(dim(samples)) == 2L,
        samples,
        t(samples),
        aperm(samples, c(3L, 2L, 1L))
      )
    } else {
      ifelse_3(
        is.null(dim(samples)),
        length(dim(samples)) == 2L,
        samples,
        # chain-major: chain 1's whole run, then chain 2's, ... - the same
        # order the n.pars > 1 branch below produces, so a combined sigma[i]
        # pairs with a combined yhat.train[i, ]
        if (n.chains <= 1L) t(samples) else as.vector(samples),
        {
          x <- NULL
          # ONE permutation, not matrix() then t(). Rotating the parameter
          # margin to the end and flattening the rest with dim<- lands the
          # same (n.samples * n.chains) x n.pars layout the pair produced,
          # but through a single full-size allocation: dim<- rewrites an
          # attribute of an array nothing else references. On a channel the
          # size of yhat.train that second copy is the whole peak.
          res <- evalx(dim(samples), {
            permuted <- aperm(samples, c(seq_along(x)[-1L], 1L))
            dim(permuted) <- c(prod(x[-1L]), x[1L])
            permuted
          })
          if (!is.null(dimnames(samples))) {
            colnames(res) <- dimnames(samples)[[1L]]
          }
          res
        }
      )
    }
  }

# The posterior mean of a channel over its LAST 'trailing' margins - the
# reported ones (an observation, or an observation and a category), which the
# returned layout puts outermost, so each reported cell's draws are one
# contiguous slab. apply() would do the same reduction, but it aperms its
# argument first - even when the permutation is the identity - so on a
# channel the size of yhat.train it allocates a second full-size array while
# the engine's own is still bound. Reducing a slab at a time allocates the
# slab. The slab ORDER is load-bearing: mean() sums in the order it is handed
# and corrects over the same order, so reducing here rather than over the
# engine's own observation-major array is what keeps every value bit-for-bit
# what apply() returned. The result matches apply()'s shape too: a named vector
# over the last margin at trailing = 1, an array over the last 'trailing'
# margins otherwise.
channelMeans <- function(samples, trailing = 1L) {
  d <- dim(samples)
  numDims <- length(d)
  kept <- seq.int(numDims - trailing + 1L, numDims)
  blockLength <- prod(d[seq_len(numDims - trailing)])
  means <- vapply(
    seq_len(prod(d[kept])),
    function(i) {
      mean(samples[seq.int(i * blockLength - blockLength + 1, i * blockLength)])
    },
    0
  )
  if (trailing == 1L) {
    names(means) <- dimnames(samples)[[numDims]]
  } else {
    dim(means) <- d[kept]
    dimnames(means) <- dimnames(samples)[kept]
  }
  means
}

# input n.samples x n.chains x n.pars, or n.samples x n.pars when n.chains = 1
# output (n.samples * n.chains) x n.pars
combineChains <- function(samples) {
  ifelse_3(
    is.null(dim(samples)),
    length(dim(samples)) == 2L,
    samples,
    # chain-major, inverting uncombineChains' vector branch: samples is
    # (n.chains, n.samples), so transpose before flattening to get chain
    # 1's whole run first, then chain 2's, ...
    as.vector(t(samples)),
    {
      x <- NULL
      res <- evalx(
        dim(samples),
        matrix(aperm(samples, c(2L, 1L, 3L)), prod(x[1L:2L]), x[3L])
      )
      if (!is.null(dimnames(samples))) {
        dimnames(res) <- evalx(dimnames(samples), list(NULL, x[[length(x)]]))
      }
      res
    }
  )
}

uncombineChains <- function(samples, n.chains) {
  if (is.null(dim(samples))) {
    if (n.chains == 1L) {
      samples
    } else {
      # samples is chain-major (chain 1's whole run, then chain 2's, ...,
      # convertSamplesFromDbartsToBart's combined scalar-field order);
      # filling n.samples x n.chains column-major, then transposing, lands
      # each chain's contiguous block in its own row
      t(matrix(samples, length(samples) %/% n.chains, n.chains))
    }
  } else {
    res <- if (n.chains == 1L) {
      samples
    } else {
      aperm(
        array(
          samples,
          c(dim(samples)[1L] %/% n.chains, n.chains, ncol(samples))
        ),
        c(2L, 1L, 3L)
      )
    }
    if (!is.null(dimnames(samples))) {
      dimnames(res) <- list(NULL, NULL, dimnames(samples)[[2L]])
    }
    res
  }
}

# One chain's sample-s column of a run channel; the engine drops the trailing
# chain margin when n.chains == 1. Shared by the ordinal and nbinom fit loops
# that read a run channel column by column.
channelColumn <- function(channel, s, chain, n.chains) {
  if (n.chains == 1L) channel[, s] else channel[, s, chain]
}

# Reshapes a raw varcount channel to bart2's draws-first convention and, when
# the coded design carries column names, threads them onto the trailing
# predictor margin (2-D combined or 3-D by-chain). Pure reshape of an
# already-computed count channel; shared by the gaussian/binary, ordinal, and
# nbinom packagers.
nameVarcount <- function(raw, predictorNames, n.chains, combineChains) {
  varcount <- convertSamplesFromDbartsToBart(raw, n.chains, combineChains)
  if (!is.null(predictorNames) && !is.null(dim(varcount))) {
    dimnames(varcount) <- if (length(dim(varcount)) > 2L) {
      list(NULL, NULL, predictorNames)
    } else {
      list(NULL, predictorNames)
    }
  }
  varcount
}

# One value for a quantity every chain holds alike, and each chain's own, in
# chain order, where they differ.
sharedValue <- function(x) {
  values <- as.vector(x)
  if (length(unique(values)) == 1L) values[1L] else values
}

# Whether a forest's k is drawn from a hyperprior: a calibration-mapped
# forest pins it, and elsewhere the reader states a drawn k as a distribution
# object and a fixed one as a number.
leafPriorIsDrawn <- function(prior) {
  # a forest whose size the calibration map sets has no k to draw; one taking
  # the fitting function's leaf prior runs under it, as one forest does
  if (
    !is.null(prior[["multiplier"]]) && !is(prior$leaf.prior, "dbartsLeafPrior")
  ) {
    return(FALSE)
  }
  spec <- prior$leaf.prior
  isS4(spec@k) || isS4(spec@prior.sd)
}

# The name of each forest on a per-forest margin of a fit (its k and held
# coefficient, its leaf priors, its channels of draws): the forest's label, a
# forest with none of its own being forest<i>, so one forest has one name
# everywhere. The labels are the record the sampler was created with.
forestMarginNames <- function(model, numForests) {
  if (numForests >= 2L && length(model@forests) == numForests) {
    return(vapply(model@forests, methods::slot, "", "label"))
  }
  paste0("forest", seq_len(numForests))
}

# The two descriptors a fit carries about the sampler that made it, both read
# from the sampler's readers rather than the model: leaf.prior, the reader's
# list as the run ended (one list on a single forest, one per forest on
# several, a multinomial sampler's forests sharing the first's), and fixed,
# the scalars the sampler held fixed - sigma, shape, k and resid.df, among
# those the fit has - empty when none. Whether a quantity is fixed is the
# model's distribution; its value is the sampler's. 'samples' is the run's
# channels, the one place a Student-t df is recorded.
fitDescriptors <- function(sampler, samples = NULL) {
  priors <- sampler$getLeafPrior()
  multinomial <- samplerCarriesCounts(sampler)
  # the reader names a list of several by the forests' labels, which may be
  # any string, so the count is asked of the engine and not of the names
  several <- bartcoreNumForests(sampler$getPointer()) > 1L
  if (several && multinomial) {
    priors <- priors[[1L]]
    several <- FALSE
  }
  forestNames <- if (several) {
    forestMarginNames(sampler$model, length(priors))
  }
  if (several) {
    names(priors) <- forestNames
  }

  model <- sampler$model
  fixed <- list()
  if (
    model@family %in%
      c("gaussian", "aft") &&
      is(model@resid.prior, "dbartsFixedPrior")
  ) {
    sigmas <- sampler$getSigmas()
    if (!is.null(sigmas)) {
      fixed$sigma <- sharedValue(sigmas)
    }
  }
  # the model's resolved shape is what the engine reads: positive where it is
  # held, non-positive where it is drawn, whatever the family object wrote
  if (identical(model@family, "nbinom") && isTRUE(model@shape > 0)) {
    fixed$shape <- sharedValue(sampler$getShape())
  }
  if (
    !any(vapply(if (several) priors else list(priors), leafPriorIsDrawn, NA))
  ) {
    k <- sampler$getK()
    fixed$k <- if (is.matrix(k) && several) {
      perForest <- lapply(seq_len(nrow(k)), function(i) sharedValue(k[i, ]))
      if (all(lengths(perForest) == 1L)) {
        setNames(unlist(perForest), forestNames)
      } else {
        `rownames<-`(
          do.call(rbind, lapply(perForest, rep_len, ncol(k))),
          forestNames
        )
      }
    } else if (is.matrix(k)) {
      sharedValue(k[1L, ])
    } else {
      sharedValue(k)
    }
  }
  # a forest whose coefficient is held by amplitude = fixed(), per forest:
  # the coefficient is 1, the basis carrying any coding (dec-B354)
  held <- vapply(sampler$model@forests, methods::slot, NA, "held.amplitude")
  # a forest with no basis has its coefficient held whether or not fixed() is
  # written, as the reader says
  if (several) {
    held <- held |
      vapply(
        priors,
        function(prior) is(prior[["amplitude"]], "dbartsFixedPrior"),
        NA,
        USE.NAMES = FALSE
      )
  }
  if (any(held)) {
    fixed$amplitude <- setNames(
      rep(1, sum(held)),
      forestMarginNames(sampler$model, length(held))[held]
    )
  }
  df <- attr(model, "resid.df")
  if (!is.null(df) && df > 0 && !is.null(samples[["resid.df"]])) {
    fixed$resid.df <- sharedValue(samples[["resid.df"]])
  }
  list(leaf.prior = priors, fixed = fixed)
}

## The rows a fit records as out of the data set, its 'active' vector: on a
## family whose 0/1 weights are membership (isMaskedWeightFamily) those
## weights composed with the active-row mask, and on any other the mask alone;
## NULL with no row out.
## The log-likelihood channel reports NaN at such a row, as the engine's own
## does, and cannot find the rows otherwise.
fitActiveRows <- function(sampler) {
  active <- dataActive(sampler$data)
  weights <- if (isMaskedWeightFamily(sampler$model@family)) {
    maskOrNone(dataWeights(sampler$data))
  }
  if (is.null(weights)) {
    return(active)
  }
  # an nbinom count's row is in at any positive count
  if (!all(weights == 0 | weights == 1)) {
    weights <- as.double(weights > 0)
  }
  if (is.null(active)) weights else weights * active
}

## Puts on a packaged fit the weights its sampler fit with, on every family:
## the training rows' as given over the fit's rows, and the test rows', which a
## test row is drawn under as a training row of that weight is. On probit,
## ordinal and nbinom 0/1 weights are membership, which fitActiveRows also
## records, and every reader takes them as such. A gaussian-type fit
## (gaussian, Student-t, a variance forest) also records how they are read,
## weights.type, weighted or not; every other family reads its weights as
## counts or 0/1 membership, which its family says.
withFitWeights <- function(result, sampler) {
  data <- sampler$data
  if (length(data@weights.test) > 0L) {
    result$weights.test <- data@weights.test
  }
  record <- fitWeightsRecord(sampler)
  result[names(record)] <- record
  result
}

## The weights a fit of `sampler` carries, as they were given over its rows,
## and, on a gaussian-type fit, their reading, as a list of the fit's
## elements. Where the fit was given none the element is there as NULL, on
## every family, so fit$weights matches it exactly and never partially matches
## weights.test or weights.type. A weights expression naming columns of the
## fit's data rides along as weights.argument.
fitWeightsRecord <- function(sampler) {
  data <- sampler$data
  weights <- if (length(dataWeights(data)) > 0L) {
    dataWeights(data)
  }
  record <- list(weights = weights)
  # the weights' columns, which a fit without its trees could not otherwise
  # name to a caller whose rows hold none
  argument <- dataWritten(data, "weights")
  if (!is.null(argument)) {
    record$weights.argument <- argument
  }
  if (identical(sampler$model@family, "gaussian")) {
    record$weights.type <- sampler$model@weights.type
  }
  record
}

## A sampler's record of every basis written as code, by the forests' labels,
## which rebuilds the same basis at new rows; NULL where every basis arrived as
## a value.
samplerBasisTerms <- function(sampler) {
  records <- sampler$model@forests
  terms <- lapply(records, methods::slot, "basis.term")
  if (all(vapply(terms, is.null, NA))) {
    return(NULL)
  }
  setNames(terms, vapply(records, methods::slot, "", "label"))
}

packageBartResults <- function(
  fit,
  samples,
  burnInSigma,
  burnInK,
  combineChains,
  keepSampler
) {
  responseIsBinary <- fit$control@binary
  n.chains <- fit$control@n.chains
  # every observation margin is named in place, while its array is still
  # unshared, so that extract can hand the stored array back uncopied
  trainNames <- dataRowNames(fit$data, "train")
  testNames <- dataRowNames(fit$data, "test")

  # the channel's own presence, not fit$control@keepTrainingFits alone: the
  # bridge nulls samples$train whenever EITHER keepTrainingFits or keepFits
  # is FALSE, so testing the channel directly covers both switches without
  # restating their conjunction here
  yhat.train <- NULL
  yhat.train.mean <- NULL
  if (!is.null(samples$train)) {
    yhat.train <- convertSamplesFromDbartsToBart(
      samples$train,
      n.chains,
      combineChains
    )
    yhat.train <- nameObservationMargin(yhat.train, trainNames)
    if (!responseIsBinary) {
      yhat.train.mean <- padOmittedRows(
        fit$data@na.action,
        channelMeans(yhat.train)
      )
    }
  }

  # likewise: NROW(fit$data@x.test) > 0 says a test set exists, but
  # samples$test is additionally null when keepFits dropped it, which
  # keepTrainingFits alone never did
  yhat.test <- NULL
  yhat.test.mean <- NULL
  if (NROW(fit$data@x.test) > 0 && !is.null(samples$test)) {
    yhat.test <- convertSamplesFromDbartsToBart(
      samples$test,
      n.chains,
      combineChains
    )
    yhat.test <- nameObservationMargin(yhat.test, testNames)
    if (!responseIsBinary) {
      yhat.test.mean <- channelMeans(yhat.test)
    }
  }

  # a heteroscedastic run reports no sigma, so this stays NULL there
  sigma <- NULL
  if (!responseIsBinary && !is.null(samples[["sigma"]])) {
    sigma <- convertSamplesFromDbartsToBart(
      samples[["sigma"]],
      n.chains,
      combineChains
    )
  }

  # a multi-forest sampler's varcount channel carries a forest axis (raw
  # p x n.forests x n.samples (x n.chains), prognostic first); shapeMultinomialChannel
  # is the K-margin reshape that handles it, landing the forest axis on the
  # trailing margin exactly as multinomial's category axis does. The forest
  # count comes from the sampler rather than the array's rank, which is
  # ambiguous (a single-forest multi-chain channel is 3-D too); dataBases(data) is
  # the same probe samplerCarriesAmplitudes uses.
  numForests <- if (!is.null(dataBases(fit$data))) {
    length(dataBases(fit$data))
  } else {
    1L
  }
  forestNames <- if (numForests > 1L) {
    forestMarginNames(fit$model, numForests)
  } else {
    NULL
  }
  varcount <- if (numForests > 1L) {
    shapeMultinomialChannel(
      samples$varcount,
      forestNames,
      n.chains,
      combineChains,
      leadNames = colnames(dataPredictors(fit$data))
    )
  } else {
    nameVarcount(
      samples$varcount,
      colnames(dataPredictors(fit$data)),
      n.chains,
      combineChains
    )
  }

  # the per-forest in-sample channels: forestFits is each forest's own
  # RESPONSE-scale raw total (response.scale * f_k, no glue
  # folded in - $getForestFits' meaning up to that one scalar) and glue the
  # multiplier channel unchanged, so yhat = response.shift +
  # sum_k (basis_k %*% glue_k) * forestFits_k reconstructs train exactly. The
  # response transform is fixed at data creation and shared by every chain, so
  # one chain's reading of it is the whole fit's. Gated on the COUPLING, not
  # the forest count: forestReportingIsDefined() is true only for the
  # amplitude-coupled combiner, so a K-forest multinomial run has numForests
  # > 1 but samples$forestFits NULL (it packages through its own reshaper),
  # and samples$forestFits's presence is this R-side shadow of that predicate.
  # The glue is kept whatever keepFits says, which drops only the per-row
  # arrays: a prediction at new rows reads the per-draw amplitudes and nothing
  # keepFits drops.
  forestFits <- NULL
  glue <- NULL
  coupled <- numForests > 1L && !is.null(samples$glue)
  hasForestReporting <- coupled && !is.null(samples$forestFits)
  if (hasForestReporting) {
    responseScale <- fit$getLeafPrior(1L)$response.scale
    forestFits <- shapeMultinomialChannel(
      samples$forestFits * responseScale,
      forestNames,
      n.chains,
      combineChains,
      leadNames = trainNames
    )
  }
  if (coupled) {
    glue <- convertSamplesFromDbartsToBart(
      samples$glue,
      n.chains,
      combineChains
    )
    # the ragged margin's forest-major width per forest (a basis-less forest's
    # implicit intercept is one column), the same layout $getForestAmplitudes()
    # documents
    widths <- vapply(
      dataBases(fit$data),
      function(basis) if (is.null(basis)) 1L else ncol(basis),
      integer(1L)
    )
    attr(glue, "forest") <- rep(forestNames, widths)
  }

  # heteroscedastic variance surface s(x) = sqrt(s^2(x)), train and test, on the
  # original scale; NULL for a homoscedastic fit
  #
  # hasVariance is whether the MODEL is heteroscedastic, which survives
  # keepFits = FALSE where !is.null(samples$variance) would not: the bridge
  # names the "variance" slot in samples whenever the model carries the
  # channel, even when keepFits nulls its VALUE, so the resid.scale
  # descriptor below still tells a homoscedastic fit from a heteroscedastic
  # one whose s.train/s.test keepFits dropped - predict()'s
  # posterior-predictive guard needs exactly that (see predict.bart)
  hasVariance <- "variance" %in% names(samples)
  s.train <- NULL
  s.test <- NULL
  if (!is.null(samples[["variance"]])) {
    s.train <- sqrt(convertSamplesFromDbartsToBart(
      samples$variance,
      n.chains,
      combineChains
    ))
    s.train <- nameObservationMargin(s.train, trainNames)
    if (!is.null(samples[["varianceTest"]])) {
      s.test <- sqrt(convertSamplesFromDbartsToBart(
        samples$varianceTest,
        n.chains,
        combineChains
      ))
      s.test <- nameObservationMargin(s.test, testNames)
    }
  }

  varprobs <- NULL
  if (!is.null(samples[["varprobs"]])) {
    varprobs <- convertSamplesFromDbartsToBart(
      samples$varprobs,
      n.chains,
      combineChains
    )
    if (
      !is.null(colnames(dataPredictors(fit$data))) && !is.null(dim(varprobs))
    ) {
      dimnames(varprobs) <- if (length(dim(varprobs)) > 2L) {
        list(NULL, NULL, colnames(dataPredictors(fit$data)))
      } else {
        list(NULL, colnames(dataPredictors(fit$data)))
      }
    }
  }

  if (!is.null(burnInSigma)) {
    burnInSigma <- convertSamplesFromDbartsToBart(
      burnInSigma,
      n.chains,
      combineChains
    )
  }

  # The model descriptors: which ones a fit carries is fixed by its family,
  # never by run options, and each always holds a value, so no reader infers
  # the model from which draw channels a run kept. $family is the family as
  # specified, and whatever follows from it - the link, the engine family,
  # the residual distribution's shape - is looked up from it
  # (fitEngineFamily) rather than stored. resid.scale, the residual
  # distribution's scale model, is set by the variance argument rather than
  # by the family, and exists only on a family with a residual distribution
  # (gaussian and aft).
  residScale <- if (hasVariance) "forest" else "constant"
  # a sampler whose model was built outside dbarts()/dbartsSpec() carries
  # only the engine token, and a Student-t distribution only on its resid.df
  # attribute
  familySpec <- attr(fit$model, "family.spec")
  if (is.null(familySpec)) {
    familySpec <- newValidated(
      "dbartsFamily",
      token = if (is.null(attr(fit$model, "resid.df"))) {
        fit$model@family
      } else {
        "student"
      }
    )
  }

  # what the fit's na.action dropped, in base R's own shape and under base
  # R's own name, so that fitted() and residuals() pad through naresid
  naOmitted <- fit$data@na.action

  if (responseIsBinary) {
    result <- list(
      call = storedFitCall(fit$control@call),
      family = familySpec@token,
      family.spec = familySpec,
      yhat.train = yhat.train,
      yhat.test = yhat.test,
      varcount = varcount,
      binaryOffset = dataOffset(fit$data),
      # kept so residuals() works on binary fits (y - fitted); for gaussian
      # fits y rides the other branch. A binomial's is the two columns as
      # the caller wrote them, successes and failures
      y = if (is.null(dataCounts(fit$data))) {
        dataResponse(fit$data)
      } else {
        dataCounts(fit$data)
      }
    )
  } else {
    result <- list(
      call = storedFitCall(fit$control@call),
      family = familySpec@token,
      family.spec = familySpec,
      resid.scale = residScale,
      first.sigma = burnInSigma,
      sigma = sigma,
      sigest = fit$data@sigma,
      yhat.train = yhat.train,
      yhat.train.mean = yhat.train.mean,
      yhat.test = yhat.test,
      yhat.test.mean = yhat.test.mean,
      s.train = s.train,
      s.test = s.test,
      varcount = varcount,
      y = dataResponse(fit$data)
    )
  }

  # absent, not NULL, off a complete fit, so an ordinary fit object carries
  # exactly the elements it always did
  if (!is.null(naOmitted)) {
    result$na.action <- naOmitted
  }
  # the training offset, for predict() with no newdata to replace; absent
  # off a fit with none
  if (!is.null(dataOffset(fit$data))) {
    result$offset <- dataOffset(fit$data)
  }
  # and the test rows' own, which a hazard fit's stored test grid is shifted
  # from when survivalProbabilities is given an offset
  if (!is.null(fit$data@offset.test) && length(fit$data@offset.test) > 0L) {
    result$offset.test <- fit$data@offset.test
  }
  # a heteroscedastic fit has no scalar residual scale: its run reports no
  # sigma, the engine holding the scalar fixed, so the elements are absent and
  # s.train is the scale
  if (hasVariance) {
    result$sigma <- NULL
    result$first.sigma <- NULL
  }
  # absent when the rows carry no names, as for a bare matrix
  result$row.names.train <- trainNames
  result$row.names.test <- testNames

  if (!is.null(varprobs)) {
    result$varprobs <- varprobs
  }

  # the per-draw residual degrees of freedom a student() fit conditions each
  # draw on - a fixed nu repeats, an estimated one is that sweep's grid draw -
  # in sigma's own layout, since it is one scalar per draw as sigma is. The
  # channel is absent (not NULL) off a Student-t error distribution, so a
  # gaussian fit keeps exactly the elements it had; pointwiseLogLikelihood
  # reads it as the t marginal's df.
  if (!is.null(samples[["resid.df"]])) {
    result[["resid.df"]] <- convertSamplesFromDbartsToBart(
      samples[["resid.df"]],
      n.chains,
      combineChains
    )
  }

  # the per-observation censoring status an aft (survival) fit needs so its
  # log-likelihood can take the survival tail on censored rows; the data
  # object carries it, and it is NULL (so the element stays absent) for every
  # non-survival family
  result$status <- dataStatus(fit$data)

  # the discrete-time hazard period grid, present on every hazard fit (the
  # model records it) and NULL - so absent - on every other;
  # survivalProbabilities reads it once family() has said the fit is a hazard
  # one
  result$periods <- fit$model@hazard.periods

  # the forest count, a descriptor every fit carries (1 for a single forest):
  # the widened varcount channel's trailing margin, the multi-forest analog
  # of the multinomial packager's K. fitSynopsis reads it to tell a forest
  # margin from a chain margin, which the packaged rank alone cannot do
  result$n.forests <- numForests
  # the monotone prior the fit was drawn under, absent without a constraint
  result$monotone.prior <- attr(fit$model, "monotone.prior")
  result$glue <- glue
  if (hasForestReporting) {
    result$forestFits <- forestFits
    # the per-forest bases, no draw axis: a forest of levels' as the factor
    # and a forest of numbers' as its block, each what predict(bases = )
    # takes for its forest (storedBasisBlock gives an entry's block)
    result$bases <- setNames(storedForestBases(fit$data), forestNames)
    # the record of every basis written as code, at either door, which is
    # what lets the same basis be rebuilt at NEW rows; the element stays
    # absent on a fit whose bases all arrived as values, whose blend then
    # needs the caller's own at those rows
    result$basis.terms <- samplerBasisTerms(fit)
  }
  # a fit of several forests under an amplitude coupling keeps its forests'
  # labels, tree counts and unit whatever keepFits says, which dropped only
  # the per-draw arrays
  if (coupled) {
    records <- fit$model@forests
    # one label for each forest, always
    attr(result, "forest.labels") <- vapply(
      records,
      methods::slot,
      "",
      "label"
    )
    # each forest's tree count, which the printed block shows
    attr(result, "forest.trees") <- vapply(
      records,
      function(record) as.integer(record@n.trees),
      0L
    )
    # the number the forests' sds are stated in, which the printed block names,
    # as the data object records it
    attr(result, "forest.unit") <- dataForestCalibration(fit$data)[["unit"]]
    # without the bases, the numbers the block and summary read from them: a
    # numeric basis's mean, sd, range and whether it is constant over the rows
    # in the likelihood, a factor basis's levels
    if (!hasForestReporting) {
      result$basis.summary <- setNames(
        storedBasisColumns(
          storedForestBases(fit$data),
          dataWeights(fit$data),
          samplerRowCounts(fit$model, fit$data)
        ),
        forestNames
      )
    }
  }

  if (keepSampler) {
    # a fit that keeps its trees holds them behind a pointer, which saveRDS
    # keeps only through the stored state
    if (fit$control@keepTrees) {
      fit$storeState()
    }
    result$fit <- fit
  }
  # the Gaussian-process fallback census of the run that produced this fit:
  # the leaf evaluations that reached a GP entry point and the ones that found
  # the leaf over max.leaf.size and scored it as a constant leaf instead. NULL
  # (and so dropped below) on every other leaf model. The warning that fires
  # above a quarter is raised at the run, not here; these are the counts behind
  # it, so any other threshold can be checked by hand.
  result$gp.fallback <- attr(samples, "gp.fallback")
  # the compiled callback's values, in yhat.train's layout; absent without one
  result$callback <- convertSamplesFromDbartsToBart(
    samples$callback,
    n.chains,
    combineChains
  )
  result$n.chains <- n.chains
  descriptors <- fitDescriptors(fit, samples)
  result$leaf.prior <- descriptors$leaf.prior
  result$fixed <- descriptors$fixed
  # a held sigma lives only in fit$fixed, as a held k does (dec-B376)
  if (!is.null(descriptors$fixed[["sigma"]])) {
    result$sigma <- NULL
    result$first.sigma <- NULL
  }
  # the sampler's k as it recorded it, whatever terms the leaf prior was named
  # in, present only when drawn
  if (!is.null(samples[["k"]])) {
    result[["k"]] <- convertSamplesFromDbartsToBart(
      samples[["k"]],
      n.chains,
      combineChains
    )
    if (!is.null(burnInK)) {
      result[["first.k"]] <- convertSamplesFromDbartsToBart(
        burnInK,
        n.chains,
        combineChains
      )
    }
  }

  # a component absent from this fit (no test set, no heteroscedastic
  # variance, ...) was still written into the list above as an explicit
  # NULL, which names(fit) then lists as present; drop those, order-
  # preserving, rather than reporting a component the fit does not have.
  # '[' on a plain list keeps only 'names' of the attributes present, so
  # "forest.labels" (attached above, when present) is carried across by hand
  extraAttrs <- attributes(result)[
    setdiff(names(attributes(result)), "names")
  ]
  result <- result[!vapply(result, is.null, NA)]
  attributes(result)[names(extraAttrs)] <- extraAttrs

  class(result) <- "bart"
  invisible(result)
}

## Builds the quoted leaf prior call the entry points hand to dbarts. nodeK is
## the leaf prior's k argument exactly as it should enter the call -
## unevaluated for functions that redirect their matched call, evaluated for
## those that forward through do.call from internal frames - or NULL for no
## leaf prior. The tree prior's power, base and split.probs are dbarts()'s own
## arguments, which the redirected call carries as the caller wrote them.
buildSamplerPriors <- function(matchedCall, nodeK) {
  # A caller-supplied leaf.prior object fully replaces the flat build below
  # and is forwarded UNEVALUATED, exactly as k already is (nodeK), so a bare
  # vocabulary name inside it (linear(), gp(), ...) resolves in the caller's
  # own frame, not here. k beside it would help build the same prior, a
  # collision refused by name before anything is built.
  leafPriorObj <- matchedCall[["leaf.prior"]]
  if (!is.null(leafPriorObj)) {
    refuseColliding(matchedCall, "leaf.prior", "k")
    leaf.prior <- leafPriorObj
  } else if (!is.null(nodeK)) {
    leaf.prior <- quote(normal(k))
    leaf.prior[[2L]] <- nodeK
  } else {
    leaf.prior <- NULL
  }

  list(leaf.prior = leaf.prior)
}

# Builds the dbarts() sampler call shared by bart2's standard path and its
# alternate-family paths (multinomial/ordinal/nbinom): redirect the matched
# call to dbarts(), install the resolved control, drop n.samples (the sampler
# is driven by run() rather than sampled at construction), and thread the
# prebuilt leaf prior. 'family', when supplied, overrides the
# forwarded family token - NULL removes it, a string sets it (dbarts() accepts
# "multinomial", "ordinal", and "nbinom" as family tokens directly); left
# missing it keeps the user's forwarded family (the normal path). 'sigest',
# when supplied, sets the sampler's sigma; left missing it is not touched
# (ordinal/nbinom read no sigma). The multinomial call sites set
# samplerCall$data to the real response (a factor or count matrix, which
# dbarts()'s own resolveMultinomialCounts one-hot expands) after this call
# returns; it is not a placeholder.
buildHostSamplerCall <- function(
  matchedCall,
  control,
  priors,
  family,
  sigest
) {
  samplerCall <- redirectCall(
    matchedCall,
    dbarts::dbarts,
    callFormals = formals(dbarts::bart)
  )
  # the count and the cut settings go flat, and what the caller stated of them
  # rides the control: a wrapper's default is never a statement
  samplerCall[names(attr(control, wrapperCopiesAttr))] <- attr(
    control,
    wrapperCopiesAttr
  )
  attr(control, wrapperCopiesAttr) <- NULL
  samplerCall$control <- control
  samplerCall$n.samples <- NULL
  samplerCall$leaf.prior <- priors$leaf.prior
  if (!missing(family)) {
    # the caller's own family object is already stamped on the matched call
    # and carries that family's settings; an override that names the same
    # family keeps it rather than flattening it back to a bare token
    stamped <- matchedCall$family
    samplerCall$family <- if (
      is(stamped, "dbartsFamily") && identical(stamped@token, family)
    ) {
      stamped
    } else {
      family
    }
  }
  # the estimate arrives resolved: NA_real_ is "not given" and is not forwarded
  if (!missing(sigest) && !is.na(sigest)) {
    samplerCall$sigest <- as.numeric(sigest)
  }
  samplerCall
}

# The two-phase burn-in/sample split shared by both doors' standard path.
# When burn-in is requested the test set is dropped and keepTrainingFits/verbose
# forced FALSE for the burn run (a draw-neutral speedup - test fits do not feed
# the MCMC), then restored for the kept-sample run, with keepTrees re-enabled
# after burn when requested. Returns the kept samples plus the burn-in
# sigma/k channels and the close calls of both runs.
#
# 'callback', validateCallback's result, is installed on the KEPT-sample run
# only. Every burn-in sweep is a recorded draw at this layer (the burn phase is
# its own run call, so nothing here tells the engine those draws are burn-in),
# so a callback installed for both calls would see burn-in draws and count the
# kept ones from the wrong place; the split never hands it the burn call.
runWithBurnIn <- function(sampler, control, keepTrees, callback = NULL) {
  burnInSigma <- NULL
  burnInK <- NULL
  # slow monotone counts in either run are warned once, after both
  slowCountTally <- NULL
  keepSlowCount <- function(w) {
    slowCountTally <<- mergeSlowCountTallies(slowCountTally, w$tally)
    invokeRestart("muffleWarning")
  }
  # and so are close calls
  closeCalls <- 0
  keepCloseCalls <- function(w) {
    closeCalls <<- closeCalls + w$count
    invokeRestart("muffleWarning")
  }
  if (control@n.burn > 0L) {
    oldX.test <- sampler$data@x.test
    oldOffset.test <- sampler$data@offset.test
    # the coded test set restored below carries no row names of its own
    oldTestNames <- dataRowNames(sampler$data, "test")

    oldKeepTrainingFits <- control@keepTrainingFits
    oldVerbose <- control@verbose

    if (length(oldX.test) > 0L) {
      sampler$setTestPredictorAndOffset(NULL, NULL)
    }
    control@keepTrainingFits <- FALSE
    control@verbose <- FALSE
    sampler$setControl(control)

    # the Gaussian-process fallback share is a property of the model and the
    # data, so the burn run would raise the same warning the kept-sample run
    # raises just below; muffled here so one fit warns once, as the burn run's
    # verbose output is silenced for the same reason
    samples <- withCallingHandlers(
      sampler$run(0L, control@n.burn, updateState = FALSE),
      dbartsGPFallbackWarning = function(w) invokeRestart("muffleWarning"),
      dbartsSlowCountWarning = keepSlowCount,
      dbartsCloseCallWarning = keepCloseCalls
    )
    if (!is.null(samples[["sigma"]])) {
      burnInSigma <- samples[["sigma"]]
    }
    if (!is.null(samples[["k"]])) {
      burnInK <- samples[["k"]]
    }

    if (length(oldX.test) > 0L) {
      withCodedPredictors(
        sampler$setTestPredictorAndOffset(oldX.test, oldOffset.test)
      )
      sampler$dataHeld <- setDataRowNames(sampler$data, "test", oldTestNames)
    }
    control@keepTrainingFits <- oldKeepTrainingFits
    control@verbose <- oldVerbose
    if (keepTrees == TRUE) {
      control@keepTrees <- TRUE
    }
    sampler$setControl(control)
  }
  samples <- withCallingHandlers(
    bartcoreSamplerRun(sampler, 0L, control@n.samples, callback),
    dbartsSlowCountWarning = keepSlowCount,
    dbartsCloseCallWarning = keepCloseCalls
  )
  warnOnSlowCount(structure(list(), slow.count = slowCountTally))
  warnOnCloseCalls(structure(list(), close.calls = closeCalls))
  list(
    samples = samples,
    burnInSigma = burnInSigma,
    burnInK = burnInK,
    closeCalls = closeCalls
  )
}

# The line bart prints for a warm start under verbose = TRUE, from the
# report installDonorTrees returns. Trees taken and offered are counted per
# chain, as a range where the chains differ, and changes are summed over the
# chains, each changed tree under one name. The single leaves that fill a
# forest are counted per chain too, as a range, and said before the changes
# in both forests' clauses. The variance forest has its own clause where one of its
# trees changed or was left out or it took single leaves, and each way the
# leaves are not the donor's has its own, as has a part one side alone has.
# Donor columns the fit lacks, matched by name, are named after the trees.
warmStartLine <- function(report) {
  changes <- c(
    moved = "moved to this fit's cut points",
    cut.back = "pruned",
    side.dropped = "with a side for missing values dropped"
  )
  span <- function(values) {
    bounds <- as.integer(range(values))
    if (bounds[1L] == bounds[2L]) {
      return(sprintf("%d", bounds[1L]))
    }
    sprintf("%d to %d", bounds[1L], bounds[2L])
  }
  taken <- function(counts) {
    paste(span(counts[, "taken"]), "of", span(counts[, "offered"]))
  }
  single <- function(counts, noun = NULL) {
    count <- counts[, "single.leaves"]
    if (all(count == 0L)) {
      return("")
    }
    paste(c(span(count), noun, "started as single leaves"), collapse = " ")
  }
  changed <- function(counts) {
    totals <- colSums(counts[, names(changes), drop = FALSE])
    said <- paste(totals[totals > 0L], changes[totals > 0L], collapse = ", ")
    if (nzchar(said) && nrow(counts) > 1L) {
      said <- paste0(said, ", over ", nrow(counts), " chains")
    }
    said
  }
  clauses <- c(
    paste(taken(report$trees), "donor trees taken"),
    single(report$trees, "trees"),
    changed(report$trees),
    if (length(report$lacked) > 0L) {
      paste(
        "donor columns not in this fit:",
        paste(report$lacked, collapse = ", ")
      )
    }
  )
  variance <- report$variance.trees
  if (!is.null(variance)) {
    said <- c(single(variance), changed(variance))
    said <- said[nzchar(said)]
    if (length(said) > 0L || any(variance[, "taken"] < variance[, "offered"])) {
      clauses <- c(
        clauses,
        paste(
          c(paste0("variance trees: ", taken(variance), " taken"), said),
          collapse = ", "
        )
      )
    }
  }
  clauses <- c(
    clauses,
    if (report$fits.cold) "gp fits started at 0",
    c("slopes left behind", "slopes started at 0")[
      bitwAnd(report$slopes, c(1L, 2L)) != 0L
    ],
    c("DART weights started fresh", "donor's DART weights left behind")[
      report$dart
    ],
    c("variance forest started fresh", "donor's variance forest left behind")[
      report$variance
    ]
  )
  paste0("warm start: ", paste(clauses[nzchar(clauses)], collapse = "; "))
}

# The starting forests of a fit bart makes, once its sampler is built: a
# warm-start donor installed by force, trees grown from the root over
# n.grow.sweeps sweeps, or, with neither, a draw from the prior where
# fromPrior asks for one; a sampler that starts from its creation's trees
# passes FALSE. A data object carrying forest bases reaches here as an
# ordinary fit, so the multi-forest donor refusal is owed here, named for the
# argument the caller wrote; grow-from-root composes through the combiner
# and is not held to it. Under verbose a warm start says what it took.
initializeForests <- function(
  sampler,
  warm.start,
  n.grow.sweeps,
  fromPrior = TRUE
) {
  n.grow.sweeps <- coerceOrError(n.grow.sweeps, "integer")[1L]
  if (is.na(n.grow.sweeps) || n.grow.sweeps < 0L) {
    stop("'n.grow.sweeps' must be a non-negative integer")
  }
  if (!is.null(warm.start) && n.grow.sweeps > 0L) {
    stop(
      "'warm.start' and 'n.grow.sweeps' both request an initialization; ",
      "supply at most one"
    )
  }
  if (!is.null(warm.start)) {
    refuseMultiForestWarmStart(sampler$getPointer(), "'warm.start'")
    # best effort: a donor that does not fit as it stands goes in changed
    report <- installDonorTrees(
      sampler,
      warm.start,
      NULL,
      TRUE,
      c("'warm.start'", "fit"),
      quiet = !sampler$control@verbose
    )
    if (sampler$control@verbose) {
      cat(warmStartLine(report), "\n", sep = "")
    }
  } else if (n.grow.sweeps > 0L) {
    sampler$growFromRoot(n.grow.sweeps, updateState = FALSE)
  } else if (fromPrior) {
    sampler$sampleTreesFromPrior(updateState = FALSE)
  }
  invisible(NULL)
}

# The alternate-family bart2 arcs (multinomial/ordinal/nbinom/hurdle.lognormal)
# all refuse keepTrainingFits = FALSE and keepFits = FALSE, differing only in the family name and the reason (which
# completes "requires keepTrainingFits = TRUE (the default): " /
# "requires keepFits = TRUE (the default): "). samplerOnly is refused by
# default too, but allow.samplerOnly lets a caller whose returned sampler is
# load-bearing (ordinal, nbinom) opt back in; hurdle.lognormal's $fit is a
# PAIR of samplers, so it stays refused.
#
# keepFits = FALSE reaches here two ways: the caller wrote it, or 'callback'
# set it AUTOMATICALLY (bart()'s own default expression). Both are refused
# alike - these families' packaging reads the training channel keepFits
# drops - but the message names 'callback' too, since the automatic path is
# the one a caller is least likely to expect.
checkFamilyUnsupportedArgs <- function(
  family,
  samplerOnly,
  control,
  reason,
  allow.samplerOnly = FALSE
) {
  if (isTRUE(samplerOnly) && !allow.samplerOnly) {
    stop("family = \"", family, "\" does not support 'samplerOnly'")
  }
  if (!control@keepTrainingFits) {
    stop(
      "family = \"",
      family,
      "\" requires keepTrainingFits = TRUE (the default): ",
      reason
    )
  }
  if (!control@keepFits) {
    stop(
      "family = \"",
      family,
      "\" requires keepFits = TRUE (the default; a supplied 'callback' ",
      "sets it FALSE automatically unless 'keepFits' is given explicitly): ",
      reason
    )
  }
}

bart <- function(
  formula,
  data,
  test,
  subset,
  weights,
  offset,
  offset.test = offset,
  sigest = NULL,
  k = NULL,
  power = 2,
  base = 0.95,
  split.probs = NULL,
  n.trees = 75L,
  n.samples = 500L,
  n.burn = 500L,
  n.chains = 4L,
  n.threads = dbarts::defaultNumThreads(n.chains),
  combineChains = TRUE,
  n.cuts = 100L,
  useQuantiles = FALSE,
  n.thin = 1L,
  keepTrainingFits = TRUE,
  printEvery = 100L,
  printCutoffs = 0L,
  verbose = TRUE,
  keepTrees = NULL,
  keepCall = TRUE,
  samplerOnly = FALSE,
  seed = NULL,
  monotone = NULL,
  interactions = NULL,
  blocks = NULL,
  variance = NULL,
  keepSampler = keepTrees,
  warm.start = NULL,
  n.grow.sweeps = 0L,
  factors = c("categorical", "indicators"),
  family = c(
    "auto",
    "gaussian",
    "student",
    "probit",
    "logistic",
    "aft",
    "multinomial",
    "ordinal",
    "nbinom",
    "hazard",
    "hazard.probit",
    "hazard.logistic",
    "hurdle.lognormal"
  ),
  weights.type = NULL,
  na.action = dbarts::na.keepPredictors,
  leaf.prior = NULL,
  storage = c("double", "single"),
  updateState = TRUE,
  keepFits = is.null(callback),
  callback = NULL,
  n.callback.values = NULL,
  callback.channels = NULL,
  control = dbarts::dbartsControl(),
  ...
) {
  matchedCall <- match.call()
  callingEnv <- parent.frame()
  if (!missing(formula) && inherits(formula, "dbartsData")) {
    formula <- resolveDataObject(formula)
  }
  # taken first, so no path below leaves it for another call
  aliasForward <- takeAliasForward()
  # the name the call was made by, for the refusals
  calledAs <- if (is.null(aliasForward)) "bart" else "bart2"

  # Two doors, one name for one release. A call carrying a BayesTree
  # spelling is a 0.9-x call and is fit by the legacy door with 0.9-x's
  # defaults; everything else is fit here. Both checks precede every other
  # read of the arguments, so a forwarded call is never partly interpreted
  # under the modern vocabulary first.
  suppliedCall <- sys.call()
  forwarded <- withFitCall(
    forwardToLegacyDoor(
      suppliedCall,
      names(matchedCall)[-1L],
      callingEnv,
      calledAs
    ),
    suppliedCall
  )
  if (!is.null(forwarded)) {
    return(forwarded$value)
  }
  refuseLegacyPositionalCall(suppliedCall, callingEnv)
  matchedCall <- bindArguments(matchedCall, callingEnv)
  matchedCall <- takeOwnNaAction(matchedCall)
  # the dots are inspected by NAME, never forced as a list: a retired
  # argument may be written in a vocabulary only this package holds
  # (resid.prior = chisq(3, 0.9)), which would not resolve in the caller's
  # frame
  supplied <- dotNames(...)
  if ("tree.prior" %in% supplied) {
    refuseRetiredTreePrior(matchedCall[["tree.prior"]], callingEnv, calledAs)
  }
  refuseForeignFrontDoorArgs(
    supplied,
    "bart",
    names(formals(dbarts::bart)),
    calledAs
  )
  # a NULL where the default is not NULL is refused by name, ahead of the
  # statements read from what is written
  refuseNullArguments(n.trees, n.cuts, useQuantiles, power, base)
  if (!missing(samplerOnly)) {
    refuseNullArguments(samplerOnly)
  }
  # the forest with no basis written in the formula states the count and the
  # tree prior this function's own 'n.trees', 'power' and 'base' state: one
  # of them, not both
  givenPlain <- c(
    if (!missing(n.trees)) "n.trees",
    if (!missing(power)) "power",
    if (!missing(base)) "base"
  )
  if (
    length(givenPlain) > 0L &&
      !missing(formula) &&
      formulaHasForestTerm(formula)
  ) {
    refuseGivenTwiceInFormula(formula, givenPlain)
  }
  # ahead of sampler construction below, so a callback refused fails here
  # rather than after the (possibly expensive) sampler is already built
  fitCallback <- validateCallback(
    callback,
    n.callback.values,
    callback.channels
  )
  # refused by name, as the control's own flags (keepTrees, verbose) are,
  # before anything branches on it
  combineChains <- checkFlag(combineChains, "combineChains")
  keepCall <- checkFlag(keepCall, "keepCall")
  samplerOnly <- checkFlag(samplerOnly, "samplerOnly")
  # left out, keepSampler is keepTrees, which the control checks by its name
  if (!missing(keepSampler)) {
    keepSampler <- checkFlag(keepSampler, "keepSampler")
  }
  # the names dec-B98's consolidation moved onto the family and prior
  # objects: read once, then cleared from the matched call so no forwarding
  # can carry an old spelling on to dbarts()
  consolidated <- resolveConsolidatedArgs(
    matchedCall,
    supplied,
    "bart",
    callingEnv
  )
  # cleared from the matched call before anything is forwarded: dbarts() and
  # dbartsControl() both carry a '...', so a name left here would reach one of
  # them as a foreign argument
  if (length(consolidated) > 0L) {
    matchedCall[names(consolidated)] <- NULL
  }
  # the residual prior's scalars dec-B116 moved onto the family, under their
  # own 0.9-x defaults
  consolidatedScalar <- function(name, default) {
    if (name %in% names(consolidated)) consolidated[[name]] else default
  }
  # the shorthand names the caller wrote, for the collision refusals: they no
  # longer stand in the matched call the prior builder reads
  shorthandSupplied <- names(consolidated)
  sigdf <- consolidatedScalar("sigdf", 3.0)
  sigquant <- consolidatedScalar("sigquant", 0.90)
  if ("rngSeed" %in% supplied) {
    seed <- resolveRenamedSeed(
      eval(matchedCall$rngSeed, callingEnv),
      "bart",
      seed,
      calledAs
    )
    # stamped onto the matched call as well: the control is built by
    # redirecting that call by name, which the old spelling never reaches
    matchedCall$rngSeed <- NULL
    matchedCall$seed <- seed
  }
  # an NA for either is read as NULL, after one warning here; the matched
  # call is restated so the calls forwarded from it do not warn again
  if (isSingleNA(seed)) {
    warnNAForNull("seed", "bart")
    seed <- NULL
    if ("seed" %in% names(matchedCall)) {
      matchedCall["seed"] <- list(NULL)
    }
  }
  # NULL is no sigest written and "auto" is its documented synonym, so
  # neither is an argument a fixed-scale family could have no use for
  sigestUnwritten <- is.null(sigest) || identical(sigest, "auto")
  sigestGiven <- !is.null(sigest)
  sigestWasNA <- isSingleNA(sigest)
  sigest <- resolveSigestArg(sigest, "bart", "warn")
  if (sigestWasNA) {
    if ("sigest" %in% names(matchedCall)) {
      matchedCall["sigest"] <- list(NULL)
    }
  } else if (sigestGiven) {
    # the name of a rule stays on the matched call, for the sampler's own
    # door to read; here it is "no number given"
    sigest <- resolveSigestRule(sigest, "bart")$value
    if (!isSingleNA(sigest)) {
      sigest <- validateSigest(sigest, "bart")
    }
  }

  # 'family' is resolved from the caller's own unevaluated argument, so a
  # bare family constructor (student(3), hazard(breaks)) resolves in the
  # family vocabulary; nothing may force the argument before this. The
  # resolved object is stamped back on, so every forwarding below - the
  # dbarts() call, the hurdle components - carries the settings rather than
  # a spelling that has to be re-resolved against a different environment.
  familySpec <- resolveFamily(
    matchedCall$family,
    eval(formals(dbarts::bart)$family),
    "bart",
    callingEnv
  )
  family <- familySpec@token
  # the caller's own 'family' expression, kept for the stored call: the
  # resolved object below is a forwarding detail, and a fit whose call was
  # never written with a family should not print one
  suppliedFamily <- writtenCall(matchedCall)$family

  # The residual scale's prior has one home, the family object it rides
  # (gaussian(sigma = )), so it is resolved here rather than built from
  # formals this signature no longer carries. The retired flat spellings are
  # still read - 'resid.prior', and the sigdf/sigquant pair that builds a
  # chisq - and one written beside a family that named 'sigma' too is
  # refused unless the two say the same thing. NULL leaves the package
  # default (chisq(3, 0.9)) standing exactly where it did.
  residPrior <- consolidatedResidPrior(consolidated)
  residPriorName <- "resid.prior"
  if (!is.null(residPrior)) {
    refuseColliding(
      matchedCall,
      "resid.prior",
      c("sigdf", "sigquant", "sigest"),
      shorthandSupplied
    )
  } else if (any(c("sigdf", "sigquant") %in% shorthandSupplied)) {
    residPrior <- chisq(sigdf, sigquant)
    # both, when both are supplied: reconcileResidPrior names every entry
    # of residPriorName in its one refusal, rather than the first
    residPriorName <- intersect(c("sigdf", "sigquant"), shorthandSupplied)
  }
  residPrior <- reconcileResidPrior(residPrior, residPriorName, familySpec)
  refuseSigestUnderFixedPrior(residPrior, sigest)
  # every sampler this door builds reaches the prior through the family
  # object it forwards, so a retired spelling is stamped onto it here
  familySpec <- withResidPrior(familySpec, residPrior)
  matchedCall$family <- familySpec
  # refused here by its own rule, before any family's arc reads the weights;
  # each arc's sampler resolves it against its family
  validateWeightsType(weights.type)

  # A data object carrying an n x K count matrix declares the multinomial
  # (softmax) model, which family = "multinomial" and, for three or more
  # columns, family = "auto" fit as the matrix interface does. Under any other
  # family the single-location packaging after the fit would reshape the K
  # columns as if they were n rows and report them without a word, so the
  # object is refused here, ahead of every family branch.
  refuseCountsCarryingData(formula, "bart()", family, fitsMultinomial = TRUE)
  refuseResponseFreeFormula(formula, "bart()")
  noteFrontDoorDefaults(formula, callingEnv)

  # family = "auto" with an n x K (K >= 3) matrix of non-negative whole
  # numbers, or a 3+-level UNORDERED factor/character response, is
  # multinomial; a 3+-level ORDERED factor is ordinal (the disjoint
  # is.ordered() key). Route either into its branch below and announce.
  # Every other response stays on the standard path, where dbarts() resolves
  # (and announces) probit/gaussian/aft.
  pendingAuto <- NULL
  announcePendingAuto <- function() {
    if (!is.null(pendingAuto)) {
      announceAutoFamily(verbose, pendingAuto$family, pendingAuto$description)
    }
  }
  if (family == "auto") {
    dataMissing <- missing(data)
    autoData <- if (dataMissing) NULL else data
    # the response is judged on the rows 'subset' keeps; a subset read for that
    # is handed on to every later reader
    read <- readAutoSubset(
      matchedCall,
      formula,
      autoData,
      dataMissing,
      callingEnv,
      subset
    )
    matchedCall <- read$call
    autoSubset <- read$subset
    autoCounts <- detectAutoCounts(
      formula,
      autoData,
      dataMissing,
      callingEnv,
      autoSubset
    )
    autoMultinomial <- if (is.null(autoCounts)) {
      detectAutoMultinomial(
        formula,
        autoData,
        dataMissing,
        callingEnv,
        autoSubset
      )
    }
    autoOrdinal <- if (is.null(autoCounts) && is.null(autoMultinomial)) {
      detectAutoOrdinal(
        formula,
        autoData,
        dataMissing,
        callingEnv,
        autoSubset
      )
    }
    if (!is.null(autoCounts)) {
      family <- "multinomial"
      pendingAuto <- list(
        family = family,
        description = paste0(autoCounts$K, "-column count matrix response")
      )
    } else if (!is.null(autoMultinomial)) {
      family <- "multinomial"
      pendingAuto <- list(
        family = family,
        description = describeCategoricalResponse(
          autoMultinomial$type,
          autoMultinomial$n.levels
        )
      )
    } else if (!is.null(autoOrdinal)) {
      family <- "ordinal"
      pendingAuto <- list(
        family = family,
        description = describeCategoricalResponse(
          autoOrdinal$type,
          autoOrdinal$n.levels
        )
      )
    }
  }

  # keepTrees = NULL, written or by default, is the family's own setting for a
  # fit: a hazard fit's survival curves replay the saved trees. A sampler
  # returned unrun keeps none unless asked. A written TRUE or FALSE stands, and
  # the name is dropped from the matched call only when NULL, so the control
  # merge below sees it as left out.
  keepTreesDefault <- family %in% hazardFamilyTokens && !samplerOnly
  if ("keepTrees" %in% names(matchedCall) && is.null(keepTrees)) {
    matchedCall[["keepTrees"]] <- NULL
  }

  # the retired names have left the matched call, and the family gating below
  # reads what the CALLER wrote
  argNames <- unique(c(names(matchedCall)[-1L], supplied))
  if (sigestUnwritten) {
    argNames <- setdiff(argNames, "sigest")
  }

  # 'factors' is a forwarded formal default: redirectCall only carries a name
  # into the dbarts() call when the caller supplied it, so an unsupplied
  # one must be resolved here, in this function's own frame, and stamped onto
  # matchedCall unconditionally, or it would silently take dbarts()'s own
  # default rather than the token this signature advertises.
  # A dbartsData object was already built, so an unsupplied 'factors' is not
  # stamped onto it, where it would be reported as ignored.
  factorsSupplied <- !missing(factors)
  factors <- match.arg(factors)
  if (factorsSupplied || !inherits(formula, "dbartsData")) {
    matchedCall$factors <- factors
  }

  controlSupplied <- "control" %in% names(matchedCall)
  suppliedControl <- if (controlSupplied) {
    releaseCarriedControl(requireDbartsControl(control, "bart"), "bart")
  } else {
    NULL
  }
  if (!is.null(suppliedControl) && is.na(suppliedControl@n.threads)) {
    stop(naThreadsControlMessage, call. = FALSE)
  }
  # a control's counts are kept draws; only the counts this call's own
  # arguments (or bart()'s defaults) supply are sweeps to divide by n.thin
  countsFromControl <- vapply(
    c("n.samples", "n.burn", "printEvery"),
    function(name) {
      controlSupplied &&
        name %not_in% names(matchedCall) &&
        controlSlotStates(suppliedControl, name)
    },
    logical(1L)
  )
  controlCall <- redirectCall(matchedCall, dbarts::dbartsControl)
  # the control built here names none of these, which go flat to the sampler
  controlCall[controlWrittenNames] <- NULL
  missingDefaultArgs <- setdiff(controlFlatSettings(), names(matchedCall))
  if (length(missingDefaultArgs) > 0L) {
    currentEnv <- sys.frame(sys.nframe())
    # the thread count's default is read against the chain count the fit
    # runs, which a supplied control may state, so it waits for the merge
    threadsDefault <- "n.threads" %in% missingDefaultArgs
    defaultValues <- lapply(
      formals(dbarts::bart)[setdiff(missingDefaultArgs, "n.threads")],
      eval,
      envir = currentEnv
    )
    if (threadsDefault) {
      defaultValues["n.threads"] <- list(NULL)
    }
    if ("keepTrees" %in% missingDefaultArgs) {
      defaultValues[["keepTrees"]] <- keepTreesDefault
    }
    merged <- mergeFrontDoorControl(suppliedControl, matchedCall, defaultValues)
    # an unstated count whose default could not count the cores is one
    if (threadsDefault && is.null(merged[["n.threads"]])) {
      chainCount <- if ("n.chains" %in% names(merged)) {
        merged[["n.chains"]]
      } else {
        n.chains
      }
      merged[["n.threads"]] <- fallBackToOneThread(
        eval(
          formals(dbarts::bart)[["n.threads"]],
          list(n.chains = chainCount),
          currentEnv
        ),
        TRUE
      )
    }
    controlCall[missingDefaultArgs] <- merged[missingDefaultArgs]
  }
  # the settings bart spells no flat name for - the four engine limits, the
  # level Gibbs step, the tree-move mixture - reach the fit through the
  # supplied control alone; with none supplied dbartsControl()'s own defaults
  # already stand, so the call is left as it is
  if (controlSupplied) {
    controlOnlyArgs <- setdiff(
      names(formals(dbarts::dbartsControl)),
      names(formals(dbarts::bart))
    )
    controlCall[controlOnlyArgs] <- lapply(
      controlOnlyArgs,
      controlArgumentFromSlot,
      suppliedControl
    )
  }
  control <- evalHandedOn(controlCall, callingEnv)
  # The control built here always names a tree count, so what this
  # function's own caller stated of the arguments that are the forest with no
  # basis's is recorded on the control, for the sampler specification to read
  # and take off.
  # 'k' and 'leaf.prior' default to NULL: a written NULL is the name left out
  nullRead <- evaluateWrittenNull(matchedCall, c("k", "leaf.prior"), callingEnv)
  nullByDefault <- nullRead$null
  attr(control, plainStatedAttr) <- plainForestStated(
    suppliedControl,
    setdiff(c(names(matchedCall), shorthandSupplied), nullByDefault),
    remedy = !inherits(formula, "dbartsData")
  )
  # a value this function's caller wrote flat beats the control's, and one
  # left out takes the control's or the default
  flatCopies <- checkFlatCopies(
    if (!missing(n.trees)) n.trees,
    if (!missing(n.cuts)) n.cuts,
    if (!missing(useQuantiles)) useQuantiles,
    orNull = FALSE
  )
  if (!is.null(suppliedControl)) {
    read <- readWrittenCopies(suppliedControl, flatCopies)
    flatCopies <- read$flat
    attr(control, controlCarriedAttr) <- read$carried
  }
  defaults <- formals(dbarts::bart)[controlWrittenNames]
  defaults[names(flatCopies)] <- flatCopies
  attr(control, wrapperCopiesAttr) <- defaults
  # the retired flat spelling of the mixture wins over the control's slot, as
  # every other flat name does - unless the control's own call NAMED that slot,
  # which is one setting written twice and is refused by name. A slot merely
  # EDITED to differ from a fresh control's is not a collision.
  if ("proposal.probs" %in% names(consolidated)) {
    refuseCollidingMixture(suppliedControl)
    control@proposal.probs <- resolveProposalProbs(
      consolidated[["proposal.probs"]]
    )
    validObject(control)
  }
  # the tree retention the burn-in split re-enables is taken off the merged
  # control, which already holds the flat value where the caller named one.
  # Reading the formal instead would drop a control that speaks for it.
  keepTrees <- control@keepTrees
  # 'seed' is resolved from its value, not off the merged control above: that
  # merge keys precedence off presence in the call, and a wrapper forwarding
  # its own seed = NULL must still defer to a supplied control. NULL and NA
  # mean "not given"; a value overrides the control.
  seed <- resolveSeedArg(seed, "bart")
  if (is.na(seed) && !is.null(suppliedControl)) {
    seed <- suppliedControl@seed
  }
  control@seed <- seed

  # what a caller that handed its arguments on by value wrote, as pdbart does
  storedCall <- writtenCall(matchedCall)
  storedCall$family <- suppliedFamily
  # the factors stamp is for the calls forwarded below; the fit keeps the
  # call as written
  if (!factorsSupplied) {
    storedCall$factors <- NULL
  }
  # bart2 forwards here; the fit keeps the call as bart2 was written
  if (!is.null(aliasForward)) {
    storedCall[[1L]] <- aliasForward$head
    storedCall[aliasForward$injected] <- NULL
  }
  control@call <- if (keepCall) {
    expandForwardedCall(storedCall, callingEnv)
  } else {
    call("NULL")
  }
  # Every argument that holds rows is evaluated once for a fit. The first
  # argument and 'data' have been read above, in that order, by this
  # function's own arguments, and every call built from the matched one below
  # is handed those values (handOn): evaluated again, predictors or a response
  # that draw their rows would be those of other rows. The stored call, taken
  # above, keeps the expressions. The other arguments are not read here and go
  # on as written, to be evaluated once where the rows are cut.
  matchedCall <- handOn(
    matchedCall,
    c(list(formula = formula), if (!missing(data)) list(data = data))
  )
  matchedCall[nullByDefault] <- NULL
  matchedCall <- withEvaluated(matchedCall, nullRead)
  # k forwarded through a wrapper's dots arrives as ..N, which the leaf prior
  # built below would force where the wrapper's caller wrote it, outside the
  # prior vocabulary; it is resolved here instead, as dbarts() resolves its
  # own prior arguments, once the stored call has its written form
  if (isDotsReference(matchedCall[["k"]])) {
    matchedCall["k"] <- list(evalInVocabulary(
      matchedCall[["k"]],
      dbartsPriors,
      callingEnv
    ))
  }
  if (!countsFromControl[["n.burn"]]) {
    control@n.burn <- control@n.burn %/% control@n.thin
  }
  if (!countsFromControl[["n.samples"]]) {
    control@n.samples <- control@n.samples %/% control@n.thin
  }
  # printEvery counts post-thinning samples and must stay positive: thinning
  # heavier than it would otherwise drive it to 0, which the sampler refuses
  if (!countsFromControl[["printEvery"]]) {
    control@printEvery <- max(1L, control@printEvery %/% control@n.thin)
  }

  # the multinomial branch below keeps its own family-named check
  if (family != "multinomial" && isTRUE(control@n.samples <= 0L)) {
    refuseZeroSamples("bart")
  }

  # multinomial: a K-forest softmax model over a factor response or an n x K
  # count matrix, validated and dispatched here rather than threaded through
  # the rest of this function - it bypasses the standard single-forest
  # packaging entirely. bart2Multinomial/bart2MultinomialCounts build their
  # sampler through dbarts()'s own family = "multinomial" dispatch. Every
  # refusal below names the limitation rather than silently reshaping
  # around it.
  if (family == "multinomial") {
    # a K-forest softmax has no amplitude-coupled slot for a forest() term to
    # declare; caught here since multinomial never reaches the shared
    # dbarts() ingestion (R/formulaTerms.R) that catches every other family.
    # One forest() with its predictors and nothing else is those predictors
    # written plainly, and is read so
    if (formulaHasForestTerm(formula)) {
      plainFormula <- loneForestFormula(formula)
      if (is.null(plainFormula)) {
        stop(
          "family = \"multinomial\" does not support a forest() formula term"
        )
      }
      formula <- plainFormula
      matchedCall$formula <- plainFormula
    }
    # the n x K category offset: a matrix enters the raw fits before the
    # softmax and is threaded to bart2Multinomial/bart2MultinomialCounts' own
    # offset argument, which installs it through $setCategoryOffset after
    # creation, never to the dbarts() call below (matchedCall$offset is
    # cleared so redirectCall does not forward it there, where it would be
    # read as a flat per-row offset). A flat vector stays refused - it points
    # exactly along the softmax's null direction (a common per-observation
    # shift) and is identically inert, exactly as the data object's own
    # flat offset is (refuseMultinomialFlatOffsets, refused separately, below).
    multinomialOffset <- NULL
    multinomialTestWeights <- NULL
    multinomialWeightsArgument <- NULL
    if (!missing(offset)) {
      if (is.data.frame(offset)) {
        offset <- as.matrix(offset)
      }
      if (!is.matrix(offset)) {
        refuseFlatOffsetOnMultinomial(offset)
      }
      if (!is.numeric(offset)) {
        stop("family = \"multinomial\" 'offset' must be a numeric n x K matrix")
      }
      # beside a data object it is ignored with the warning dbarts() gives
      # every argument written beside one, which the call still carries
      if (!inherits(formula, "dbartsData")) {
        multinomialOffset <- offset
        matchedCall$offset <- NULL
      }
    }
    # offset.test: the m x K category offset of the m fit-time test rows,
    # installed through $setCategoryTestOffset after creation and, like
    # 'offset', never forwarded to the dbarts() call. When omitted beside an
    # 'offset' it is asked for, as the other families ask for the test rows'
    # own where theirs is a vector (resolveMultinomialTestOffset). An explicit
    # NULL, held as FALSE, means no test offset, and one naming 'offset' is
    # read once the rows the na.action drops are known.
    multinomialOffsetTest <- NULL
    testOffsetWritten <- matchedCall$offset.test
    if (isDotsReference(testOffsetWritten)) {
      testOffsetWritten <- recoverForwardedArgument(
        testOffsetWritten,
        callingEnv
      )$expr
    }
    if (
      !is.null(multinomialOffset) &&
        "offset" %in% expressionDataNames(testOffsetWritten)
    ) {
      testOffsetCall <- matchedCall$offset.test
      multinomialOffsetTest <- function(offset) {
        readTestOffset(testOffsetCall, callingEnv, offset)
      }
      matchedCall$offset.test <- NULL
    } else if (
      !missing(offset.test) &&
        is.null(offset.test) &&
        !inherits(formula, "dbartsData")
    ) {
      multinomialOffsetTest <- FALSE
      matchedCall$offset.test <- NULL
    } else if (!missing(offset.test) && is.null(offset.test)) {
      # beside a data object: left in the call for dbarts()'s warning
    } else if (!missing(offset.test)) {
      refuseOffsetFunction(offset.test)
      if (!is.matrix(offset.test) && !is.data.frame(offset.test)) {
        refuseFlatOffsetOnMultinomial(offset.test, "offset.test")
      }
      offset.test <- as.matrix(offset.test)
      if (!is.numeric(offset.test)) {
        stop(
          "family = \"multinomial\" 'offset.test' must be a numeric m x K ",
          "matrix"
        )
      }
      if (!inherits(formula, "dbartsData")) {
        multinomialOffsetTest <- offset.test
        matchedCall$offset.test <- NULL
      }
    }
    # buildMultinomialForest fixes its own CGM tree prior and copies only
    # power/base/proposal-probability fields from the temporary sampler it
    # builds, so none of the following reach the K-forest engine: the
    # monotone direction constraints (only their proposal-probability rewrite
    # is copied) and a variance forest (the temporary sampler that would
    # resolve one is discarded). Split probabilities that are not equal, dart()
    # among them, are refused by their value where the temporary sampler
    # resolves them against the columns.
    forestArguments <- resolveForestArguments(
      matchedCall,
      callingEnv,
      c("monotone", "variance")
    )
    unsupported <- c(
      "'monotone'" = !is.null(forestArguments$monotone),
      "'variance'" = !statesConstantVariance(forestArguments$variance)
    )
    if (any(unsupported)) {
      stop(
        "family = \"multinomial\" does not support ",
        paste0(names(unsupported)[unsupported], collapse = ", ")
      )
    }
    checkFamilyUnsupportedArgs(
      "multinomial",
      samplerOnly,
      control,
      "there is no test surface to fall back on",
      allow.samplerOnly = TRUE
    )
    warnFamilyGatedArgs(argNames, "multinomial")
    if (control@n.samples <= 0L) {
      stop("family = \"multinomial\" requires a positive 'n.samples'")
    }
    # a pre-built data object holds the response, and the sampler is built
    # from the object itself by dbarts(), which refuses what it carries that a
    # softmax cannot use (a flat offset)
    dataObject <- inherits(formula, "dbartsData")
    # the rows 'subset' keeps, as positions among the rows handed over; NULL
    # without one, and beside a data object, which ignores it
    subsetRows <- NULL
    rowsTotal <- NULL
    if (dataObject) {
      y <- multinomialObjectResponse(formula)
    } else if (is.formula(formula)) {
      if (missing(data) || is.null(data)) {
        stop(
          "family = \"multinomial\" requires 'data' when 'formula' is a formula"
        )
      }
      matchedCall <- recoverForwardedSubset(
        matchedCall,
        data,
        environment(formula),
        callingEnv
      )
      if (!is.null(matchedCall$weights)) {
        matchedCall <- readWeightsOnce(
          matchedCall,
          data,
          environment(formula),
          callingEnv
        )
      }
      extracted <- extractMultinomialFormulaData(
        matchedCall,
        callingEnv,
        formula,
        data,
        na.action
      )
      y <- extracted$y
      # the model frame has read 'subset', so the rows are already cut
      subsetRows <- extracted$rows
      rowsTotal <- extracted$rows.total
      matchedCall$subset <- NULL
      # the weights are read from the data with the response, the sampler
      # being built from the predictors alone, and a test frame's from the
      # test rows, as the formula route of every other family reads them
      if (!is.null(matchedCall$weights)) {
        testRead <- formulaTestWeights(
          matchedCall,
          callingEnv,
          formula,
          formulaDataNames(data)
        )
        multinomialTestWeights <- testRead$weights
        multinomialWeightsArgument <- weightsArgumentFormula(
          writtenCall(matchedCall)$weights,
          environment(formula),
          formulaDataNames(data)
        )
        matchedCall$weights <- extracted$weights
      }
      # from here on, y drives the same factor-vs-count-matrix dispatch as the
      # matrix interface; the sampler it builds (bart2Multinomial/
      # bart2MultinomialCounts, below) is built from the term-labeled predictor
      # DATA FRAME, not the formula - dbartsData's own data-frame-as-x.train
      # branch codes it (makeModelMatrix, chosen by 'factors' exactly as it
      # would for any other family's formula fit), which is what threads
      # term.labels/factor.levels onto the sampler's predictors and makes
      # predict's data.frame newdata coding (validateXTest) work
      matchedCall$formula <- extracted$x
      matchedCall <- handOn(matchedCall, extracted["na.action"])
    } else {
      if (missing(data) || is.null(data)) {
        stop(
          "family = \"multinomial\" requires a factor response as the ",
          "second argument (the matrix-interface y.train)"
        )
      }
      y <- data
    }
    # a data frame of counts is its numeric matrix and a one-column character
    # matrix its labels, as dbarts() reads them
    y <- readMultinomialShape(y)
    # on the matrix interface 'subset' is an index, read once: the sampler
    # takes the positions, and the response and the offset are cut by them
    responseRows <- NULL
    if (!dataObject && !is.formula(formula) && !missing(subset)) {
      index <- subset
      if (!is.null(index)) {
        rowsTotal <- NROW(y)
        refuseOutOfRangeSubset(index, rowsTotal)
        subsetRows <- responseRows <- subsetPositions(index, rowsTotal)
        matchedCall <- handOn(matchedCall, list(subset = subsetRows))
      }
    }
    if (!is.null(subsetRows) && !is.null(multinomialOffset)) {
      if (nrow(multinomialOffset) != rowsTotal) {
        stop("'offset' must have the same number of rows as 'y' has elements")
      }
      multinomialOffset <- multinomialOffset[subsetRows, , drop = FALSE]
    }
    # the count-matrix response form: an n x K matrix of nonnegative
    # integer trial counts, beside the factor path
    # below. Any numeric matrix is treated as an attempted count response, so
    # a too-narrow one gets its own error rather than falling through to the
    # factor message.
    if (is.matrix(y) && is.numeric(y)) {
      if (ncol(y) < 2L) {
        stop(
          "family = \"multinomial\" count response matrix must have at ",
          "least 2 columns (K >= 2 categories)"
        )
      }
      # a row with any missing cell is a missing response, routed through
      # na.action downstream (as an ordinary response is) rather than
      # refused here; only the complete rows are checked for content
      validateCounts(y, multinomialCountsWhat, rows = responseRows)

      levels <- colnames(y)
      if (is.null(levels)) {
        levels <- as.character(seq_len(ncol(y)))
      }
      # read ahead of the run, so a test row whose trials are unknown is
      # refused before the fit
      countTrials <- countFitTrials(
        formula,
        matchedCall,
        callingEnv,
        ncol(y),
        multinomialCountsWhat
      )

      announcePendingAuto()
      result <- withFitCall(
        bart2MultinomialCounts(
          matchedCall,
          callingEnv,
          control,
          y,
          levels,
          sigest,
          combineChains,
          offset = multinomialOffset,
          offset.test = multinomialOffsetTest,
          keepSampler = keepSampler,
          samplerOnly = samplerOnly,
          warm.start = warm.start,
          n.grow.sweeps = n.grow.sweeps,
          callback = fitCallback,
          dataObject = dataObject,
          rows = responseRows
        ),
        suppliedCall
      )
      if (inherits(result, "bartMultinomial")) {
        result[names(countTrials)] <- countTrials
      }
      return(withFamilySpec(
        familySpec,
        family,
        withMultinomialTestWeights(
          result,
          multinomialTestWeights,
          multinomialWeightsArgument
        )
      ))
    }
    if (is.character(y)) {
      y <- factor(textOfKeptRows(y, responseRows))
    }
    if (!is.factor(y)) {
      stop(multinomialResponseMessage)
    }
    if (anyNA(levels(y))) {
      stop("family = \"multinomial\" response levels must not include NA")
    }
    if (nlevels(y) < 2L) {
      stop(multinomialOneLevelMessage)
    }

    announcePendingAuto()
    return(withFamilySpec(
      familySpec,
      family,
      withMultinomialTestWeights(
        withFitCall(
          bart2Multinomial(
            matchedCall,
            callingEnv,
            control,
            y,
            sigest,
            combineChains,
            offset = multinomialOffset,
            offset.test = multinomialOffsetTest,
            keepSampler = keepSampler,
            samplerOnly = samplerOnly,
            warm.start = warm.start,
            n.grow.sweeps = n.grow.sweeps,
            callback = fitCallback,
            dataObject = dataObject,
            rows = responseRows
          ),
          suppliedCall
        ),
        multinomialTestWeights,
        multinomialWeightsArgument
      )
    ))
  }

  # ordinal (cumulative probit): a single-forest fixed-scale latent model
  # whose n x K category probabilities and per-draw thresholds
  # are synthesized in R (the engine reports only the latent eta), dispatched
  # here rather than threaded through the standard single-forest path so its
  # K-widened fit object (class "bartOrdinal", never "bart") stays distinct.
  if (family == "ordinal") {
    checkFamilyUnsupportedArgs(
      "ordinal",
      samplerOnly,
      control,
      "the category probabilities are built from the training latent fits",
      allow.samplerOnly = TRUE
    )
    warnFamilyGatedArgs(argNames, "ordinal")
    announcePendingAuto()
    return(withFamilySpec(
      familySpec,
      family,
      withFitCall(
        bart2Ordinal(
          matchedCall,
          callingEnv,
          control,
          combineChains,
          keepSampler = keepSampler,
          samplerOnly = samplerOnly,
          warm.start = warm.start,
          n.grow.sweeps = n.grow.sweeps,
          callback = fitCallback
        ),
        suppliedCall
      )
    ))
  }

  # negative-binomial counts: a single-forest log-mean model whose mean counts
  # mu = exp(f + c + o) and per-draw shape r are packaged in R (the
  # engine reports the log mean and r per draw), dispatched here so its bartNegbin fit
  # object (never "bart") stays distinct. family = "nbinom" is always explicit -
  # a count response has no unambiguous class to auto-detect.
  if (family == "nbinom") {
    checkFamilyUnsupportedArgs(
      "nbinom",
      samplerOnly,
      control,
      "the mean counts are built from the training latent fits",
      allow.samplerOnly = TRUE
    )
    warnFamilyGatedArgs(argNames, "nbinom")
    return(withFamilySpec(
      familySpec,
      family,
      withFitCall(
        bart2Negbin(
          matchedCall,
          callingEnv,
          control,
          combineChains,
          keepSampler = keepSampler,
          samplerOnly = samplerOnly,
          warm.start = warm.start,
          n.grow.sweeps = n.grow.sweeps,
          callback = fitCallback
        ),
        suppliedCall
      )
    ))
  }

  # hurdle.lognormal: a semicontinuous two-part fit built from a
  # zero-part probit on 1{y > 0} (all n) and a gaussian
  # on log(y) restricted to the y > 0 subset, glued at report time. Dispatched
  # here - not inside dbarts(), which returns a single sampler and cannot
  # express the two-sampler composition - so its bartHurdle fit object stays
  # distinct. family is always explicit: a semicontinuous response has no
  # unambiguous auto class.
  if (family == "hurdle.lognormal") {
    # its draw spans the two parts' samplers, and a callback sees one's draw
    if (!is.null(fitCallback)) {
      stop(
        "family = \"hurdle.lognormal\" does not take a 'callback': the fit is ",
        "two models, and a callback sees the draws of one",
        call. = FALSE
      )
    }
    # the two-sampler composition has no amplitude-coupled slot for a forest()
    # term either; caught here for the same reason as the multinomial guard
    # above, and before the matrix-interface-only check below would otherwise
    # name neither the family's real reason nor the term
    if (formulaHasForestTerm(formula)) {
      stop(
        "family = \"hurdle.lognormal\" does not support a forest() formula ",
        "term"
      )
    }
    # the training fits are not needed where a test set is given, which only
    # the ingested data can say; bart2Hurdle refuses the rest
    trainingFitsDropped <- !control@keepTrainingFits
    control@keepTrainingFits <- TRUE
    checkFamilyUnsupportedArgs(
      "hurdle.lognormal",
      samplerOnly,
      control,
      "the combined mean is built from the two training fits"
    )
    control@keepTrainingFits <- !trainingFitsDropped
    warnFamilyGatedArgs(argNames, "hurdle.lognormal")
    # its zero part is a probit fit, whose precision is its latent's own, so
    # the refusal a component would raise would name a family the caller
    # never asked for
    if (!statesConstantVariance(variance)) {
      stop("family = \"hurdle.lognormal\" does not take a variance forest")
    }
    # its weights mark rows in and out of both parts; a precision would be
    # refused by the zero part in a probit's words
    if (identical(validateWeightsType(weights.type), "precision")) {
      stop(
        "weights.type = \"precision\" is not taken under family = ",
        "\"hurdle.lognormal\": its weights of 0 and 1 mark rows in and out ",
        "of both parts, and its zero part, a probit, has no residual scale; ",
        "leave weights.type NULL",
        call. = FALSE
      )
    }
    return(withFamilySpec(
      familySpec,
      family,
      withFitCall(
        bart2Hurdle(
          matchedCall,
          callingEnv,
          control,
          formula,
          data,
          seed,
          consolidated,
          residPrior,
          na.action,
          subset,
          weights,
          warm.start
        ),
        suppliedCall
      )
    ))
  }

  keepSampler <- keepSampler || control@keepTrees

  # a fit burns in without its trees and keeps them for the kept draws
  # (runWithBurnIn); a sampler returned unrun keeps what its control holds
  if (control@n.burn > 0L && !samplerOnly) {
    control@keepTrees <- FALSE
  }

  # k enters unevaluated: bart redirects its matched call, so the stored
  # symbol resolves in the caller's frame
  priors <- buildSamplerPriors(matchedCall, nodeK = matchedCall[["k"]])

  samplerCall <- buildHostSamplerCall(
    matchedCall,
    control,
    priors,
    sigest = sigest
  )

  # where no regression was defined the starting sigma is the sd of the
  # response, which the fit records for its summary
  sigestFallback <- FALSE
  sampler <- withCallingHandlers(
    eval(samplerCall, envir = callingEnv),
    dbartsSigmaFallback = function(condition) {
      sigestFallback <<- sigmaFallbackRecord(condition)
    }
  )
  # the hazard tokens remap to their underlying binary link before the model
  # object is built (R/dbarts.R), so sampler$model@family can no longer say
  # "hazard" - keep the caller's own explicit token for that case, and let
  # sampler$model@family resolve everything family = "auto" left open
  # otherwise (numeric/binary responses are not settled until dbarts() runs)
  gatedFamily <- if (
    family %in% c("hazard", "hazard.probit", "hazard.logistic")
  ) {
    family
  } else {
    sampler$model@family
  }
  warnFamilyGatedArgs(argNames, gatedFamily)
  if (isTRUE(samplerOnly)) {
    return(sampler)
  }
  refuseUnsplittableFit(sampler$data)
  # read ahead of the run, so a test frame's columns that are not counts are
  # refused before the fit
  binomialTrials <- if (
    identical(sampler$model@family, "logistic") &&
      NCOL(dataCounts(sampler$data)) == 2L
  ) {
    countFitTrials(formula, matchedCall, callingEnv, 2L, binomialCountsWhat)
  }

  control <- sampler$control

  burn <- withFitCall(
    {
      initializeForests(sampler, warm.start, n.grow.sweeps)
      runWithBurnIn(sampler, control, keepTrees, fitCallback)
    },
    suppliedCall
  )
  samples <- burn$samples
  burnInSigma <- burn$burnInSigma
  burnInK <- burn$burnInK

  result <- packageBartResults(
    sampler,
    samples,
    burnInSigma,
    burnInK,
    combineChains,
    keepSampler
  )
  # absent, not FALSE, where the estimate was a regression's or was given
  if (isTRUE(sigestFallback)) {
    result$sigest.fallback <- sigestFallback
  }
  result <- withCloseCalls(result, burn$closeCalls)
  # needed to extract ppd
  result <- withFitWeights(result, sampler)
  result$active <- fitActiveRows(sampler)
  result[names(binomialTrials)] <- binomialTrials

  result
}

# The specified family, stamped on a fit packaged away from dbarts() - the
# multinomial, ordinal, count and hurdle arcs, whose $family token already
# names it - where family() reads it; the packaged-in-dbarts() fits carry it
# off their model.
# A sampler (samplerOnly) passes through untouched.
withFamilySpec <- function(familySpec, family, result) {
  if (!is.list(result)) {
    return(result)
  }
  at <- match("family", names(result))
  spec <- list(family.spec = specifiedFamily(familySpec, family))
  structure(
    c(result[seq_len(at)], spec, result[-seq_len(at)]),
    class = class(result)
  )
}

# Formula ingestion for bart2's family = "multinomial" branch, above. y is
# pulled with model.response(modelFrame) - NO type coercion - so a factor
# LHS keeps its levels and a cbind(c1, ..., cK) ~ x LHS keeps its column
# names; dbartsData's own formula path cannot be reused for this because it
# calls model.response(modelFrame, "numeric"), which discards both. The
# right-hand side is returned as the term-labeled predictor DATA FRAME
# (model.frame -> terms, the data.R formula recipe short of the final
# makeModelMatrix call), not yet coded: the caller installs it as the
# matched call's 'formula', and the sampler build below
# (bart2Multinomial/bart2MultinomialCounts) reuses dbartsData's own
# data-frame-as-x.train branch to code it - the same makeModelMatrix
# call, choosing the categorical or indicators builder the same way via
# 'factors' - so it carries the same term.labels/factor.levels/drop
# attributes onto the sampler's predictors that let predict.bartMultinomial's
# validateXTest code a data.frame newdata.
# 'subset' is read by the model frame, as on every formula fit; 'rows' are
# the positions it keeps among the 'rows.total' handed over, both NULL without
# one. The rows an 'na.action' drops are dropped when the sampler is built. A
# caller's own function is called here, and the one returned in its place drops
# the rows it dropped.
extractMultinomialFormulaData <- function(
  matchedCall,
  callingEnv,
  formula,
  data,
  na.action = NULL
) {
  if (!is.data.frame(data) && !is.list(data) && !is.environment(data)) {
    stop(
      "for formula/data specification, 'data' must be a data frame, list, ",
      "or environment"
    )
  }

  modelFrameCall <- matchedCall
  modelFrameCall <- modelFrameCall[c(
    1L,
    match(
      c("formula", "data", "weights", "subset"),
      names(modelFrameCall),
      nomatch = 0L
    )
  )]
  modelFrameCall$drop.unused.levels <- FALSE
  modelFrameCall$na.action <- stats::na.pass
  modelFrameCall[[1L]] <- quote(stats::model.frame)

  # a data frame's sparse columns pass model.frame by, as on every formula
  # fit; the rows they hold a missing value at stand in for them there
  sparseColumns <- list()
  lifted <- liftSparseFormulaColumns(formula, data)
  if (!is.null(lifted)) {
    formula <- lifted$formula
    data <- lifted$data
    sparseColumns <- lifted$columns
    modelFrameCall$formula <- formula
    modelFrameCall <- handOn(
      modelFrameCall,
      c(list(data = data), sparseMissingColumn(sparseColumns, nrow(data)))
    )
  }

  rowCount <- new.env(parent = emptyenv())
  if (!is.null(modelFrameCall[["subset"]])) {
    modelFrameCall <- handOn(modelFrameCall, list(data = data))
    modelFrameCall <- readSubsetOnce(
      modelFrameCall,
      matchedCall$subset,
      data,
      environment(formula)
    )
    # the offset is cut by the source row of each frame row
    modelFrameCall <- addRowIndex(modelFrameCall, data, formula, rowCount)
  }

  modelFrame <- eval(modelFrameCall, callingEnv)
  if (NROW(modelFrame) == 0) {
    if (!is.null(modelFrameCall[["subset"]])) {
      stop("empty 'subset' specified")
    }
    stop("cannot construct model matrices from formula")
  }
  dropped <- dropRowIndex(modelFrame)
  modelFrame <- dropped$frame
  rows <- dropped$rows
  y <- model.response(modelFrame)
  if (is.null(y)) {
    stop("family = \"multinomial\" requires a response in 'formula'")
  }
  if (!onlyDropsRows(na.action)) {
    # what the function returned, a dropped row's response made missing, which
    # a known action then drops and records as the function did
    taken <- rowsTaken(na.action, modelFrame)
    refuseChangedSparseMissing(taken$changed, sparseColumns)
    response <- names(modelFrame)[attr(terms(modelFrame), "response")]
    columns <- union(response, taken$changed)
    modelFrame <- frameColumnsPut(
      modelFrame,
      stats::setNames(lapply(columns, taken$whole), columns)
    )
    y <- model.response(modelFrame)
    na.action <- settledNaAction(taken, y)
  }

  modelTerms <- terms(modelFrame)
  # an intercept or an offset() term is no predictor
  if (
    length(attr(modelTerms, "term.labels")) == 0L &&
      length(sparseColumns) == 0L
  ) {
    stop("predictors must be specified for regression tree analysis")
  }
  # an offset() term is a flat offset, refused as the 'offset' argument is
  if (!is.null(attr(modelTerms, "offset"))) {
    refuseFlatOffsetOnMultinomial(model.offset(modelFrame))
  }
  refuseInteractionTerms(modelTerms)

  # the predictor terms, with their predvars, ride to the coded design so
  # predict rebuilds a data-dependent basis from the training values
  x <- formulaPredictorFrame(modelFrame, modelTerms)
  for (name in names(sparseColumns)) {
    x[[name]] <- if (is.null(rows)) {
      sparseColumns[[name]]
    } else {
      subsetSparseColumn(sparseColumns[[name]], rows)
    }
  }
  attr(x, "dbartsTerms") <- predictorTerms(
    modelTerms,
    formulaDataNames(data),
    if (is.data.frame(data)) nrow(data) else NA_integer_
  )
  weights <- model.weights(modelFrame)
  list(
    y = y,
    x = x,
    weights = if (!is.null(weights)) as.double(weights),
    na.action = na.action,
    rows = rows,
    rows.total = if (!is.null(rows)) rowCount$total
  )
}

# The weights of a multinomial fit's test rows on the formula route, read
# from 'test' as the training weights were read from 'data': a list of the
# weights, NULL where there is no test frame or it does not hold them.
formulaTestWeights <- function(matchedCall, callingEnv, formula, dataNames) {
  test <- if (!is.null(matchedCall$test)) eval(matchedCall$test, callingEnv)
  if (!is.data.frame(test)) {
    return(list(weights = NULL))
  }
  # a column of the data that the expression names has to be in the test
  # frame: a variable of that name elsewhere is not the column
  weights <- writtenCall(matchedCall)$weights
  if (length(absentTestWeightColumns(weights, dataNames, test))) {
    return(list(weights = NULL))
  }
  frameCall <- as.call(list(
    quote(stats::model.frame),
    stats::reformulate("1", env = environment(formula)),
    data = test,
    weights = weights,
    na.action = stats::na.pass
  ))
  frame <- tryCatch(eval(frameCall, callingEnv), error = function(e) NULL)
  weights <- if (!is.null(frame)) frame[["(weights)"]]
  if (is.null(weights) || length(weights) != nrow(test)) {
    return(list(weights = NULL))
  }
  weights <- as.double(weights)
  refuseMissingTestWeights(weights)
  refuseFamilyWeightValues(weights, "multinomial", "'weights.test'")
  list(weights = weights)
}

# A packaged multinomial fit with its test rows' weights, which its test
# draws read as a training row's own, and the weights expression when it
# names columns of the data, which predict reads from newdata; a sampler
# passes through.
withMultinomialTestWeights <- function(result, weights, argument = NULL) {
  if (!is.null(weights) && inherits(result, "bartMultinomial")) {
    result$weights.test <- weights
  }
  if (!is.null(argument) && inherits(result, "bartMultinomial")) {
    result$weights.argument <- argument
  }
  result
}

# What a count fit's new rows read their trials from (dec-B638, dec-B741),
# for the packaged fit of a binomial or multinomial count response 'width'
# columns wide: the response expression as the formula wrote it, a one-sided
# formula in the formula's environment, and the trials a test frame gives,
# whatever its weights, which only hold rows out (dec-B690); a test row whose
# trials are unknown is refused (dec-B641). 'what' names the counts in a
# refusal. An empty list where the fit was not made from a formula.
countFitTrials <- function(formula, matchedCall, env, width, what) {
  if (!is.formula(formula) || length(formula) != 3L) {
    return(list())
  }
  response <- formula[-2L]
  response[[2L]] <- formula[[2L]]
  result <- list(trials.response = response)
  if (!is.null(matchedCall$test)) {
    test <- eval(matchedCall$test, env)
    trials <- countNewDataTrials(response, test, width, what, "test")
    if (!is.null(trials)) {
      # a test row whose trials are unknown is refused before the run
      # (dec-B641)
      if (anyNA(trials)) {
        stop(
          "'test': ",
          countTrialsMissingSubject(trials),
          " missing values; fill them, drop those rows from 'test', or fit ",
          "without them and give predict(fit, newdata, na.action = na.pass) ",
          "the rows to leave at NA draws",
          call. = FALSE
        )
      }
      result$trials.test <- as.double(trials)
    }
  }
  result
}

# Whether a formula carries an offset() term, for the fits that refuse an
# offset before any model frame is built.
formulaHasOffsetTerm <- function(formula) {
  is.formula(formula) &&
    !is.null(attr(terms(formula, allowDotAsName = TRUE), "offset"))
}

# family = "auto" peek for bart2: a 3+-level UNORDERED factor or character
# response selects multinomial (an ORDERED factor is ordinal, split out here
# and caught by detectAutoOrdinal instead - the disjoint is.ordered() key).
# Returns classifyResponse's descriptor for that case,
# NULL for anything that stays on the standard single-forest path (numeric,
# 2-level, logical, ordered, a count matrix, or a pre-built dbartsData). Type
# detection only - the multinomial branch re-extracts and validates the
# response, so this evaluates the formula LHS directly rather than building a
# model frame.
# A dbartsData carrying the n x K count response is a multinomial
# declaration, and the single-location packaging of the entry points below
# cannot read a K-location fit. The refusal is at the ENTRY, not at a family
# branch: family = "auto" resolves counts to multinomial during spec
# resolution, so a branch keyed on the token never sees it. bart() alone, with
# 'fitsMultinomial', fits it: explicitly, and under "auto" at three or more
# columns; two columns under "auto" go on to dbarts()'s refusal, which names
# both readings.
refuseCountsCarryingData <- function(
  formula,
  caller,
  family = NULL,
  fitsMultinomial = FALSE
) {
  counts <- if (inherits(formula, "dbartsData")) dataCounts(formula)
  if (
    fitsMultinomial && !is.null(counts) && family %in% c("multinomial", "auto")
  ) {
    return(invisible(NULL))
  }
  # two columns under a logistic family are a binomial's successes and
  # failures, one location per row
  if (identical(family, "logistic") && NCOL(counts) == 2L) {
    return(invisible(NULL))
  }
  # a binary family's words, as dbarts() gives them on the same object
  if (identical(family, "logistic") && !is.null(counts)) {
    stop(binomialCountColumnsMessage(ncol(counts), "the data carry"))
  }
  if (identical(family, "probit") && NCOL(counts) == 2L) {
    stop(probitBinomialMessage)
  }
  if (!is.null(counts)) {
    stop(
      caller,
      " cannot fit a data object of counts",
      if (is.character(family) && family != "auto") {
        paste0(" with family = \"", family, "\"")
      },
      "; use ",
      if (fitsMultinomial) {
        "family = \"multinomial\""
      } else {
        "dbarts(family = \"multinomial\")"
      },
      call. = FALSE
    )
  }
  invisible(NULL)
}

# The response a pre-built data object holds, as the matrix interface would
# have been given it: the count matrix, or the factor of a response written as
# labels (one the object was built from, or a sampler's data, which holds the
# labels as single-trial counts). A response of numbers or logicals names no
# category.
multinomialObjectResponse <- function(data) {
  counts <- dataCounts(data)
  if (!is.null(counts)) {
    if (!isTRUE(dataCountsAsFactor(data))) {
      return(counts)
    }
    return(factor(
      colnames(counts)[max.col(counts, ties.method = "first")],
      levels = colnames(counts)
    ))
  }
  if (!dataCarriesLabels(data)) {
    stop(multinomialResponseMessage)
  }
  factor(
    data@response.levels[dataResponse(data) + 1],
    levels = data@response.levels
  )
}

# A one-sided formula (~ x1 + x2) names no response. dbartsData() defaults a
# missing response to zeros, which is correct for a composed sampler whose
# response is set later, but a fitting entry point runs the chain and returns
# that all-zero fit as though it were a real answer, with no error or
# warning. Refuse it here, by name, before the formula reaches dbartsData().
refuseResponseFreeFormula <- function(formula, caller) {
  if (is.formula(formula) && length(formula) != 3L) {
    stop(caller, " requires a two-sided formula; 'formula' has no response")
  }
  invisible(NULL)
}

# With 'subset', the value the fit's rows are cut by, a response whose kind
# the rows left out could change (text, or a matrix that may hold counts) is
# cut before it is judged.
autoRawResponse <- function(
  formula,
  data,
  dataIsMissing,
  callingEnv,
  subset = NULL
) {
  response <- if (is.formula(formula)) {
    if (length(formula) != 3L || dataIsMissing || is.null(data)) {
      return(NULL)
    }
    tryCatch(
      eval(formula[[2L]], envir = data, enclos = callingEnv),
      error = function(e) NULL
    )
  } else if (inherits(formula, "dbartsData")) {
    return(NULL)
  } else if (dataIsMissing) {
    return(NULL)
  } else if (is.data.frame(data)) {
    # a frame that cannot be a response is refused where it is read
    tryCatch(readResponseFrame(data), error = function(e) NULL)
  } else {
    readResponseFrame(data)
  }
  if (is.null(subset) || !responseJudgedByRows(response)) {
    return(response)
  }
  rows <- keptRows(
    subset,
    NROW(response),
    if (is.formula(formula) && is.data.frame(data)) rownames(data)
  )
  if (is.null(rows)) {
    response
  } else if (is.matrix(response)) {
    response[rows, , drop = FALSE]
  } else {
    response[rows]
  }
}

# 'subset' for a family = "auto" judgment that takes its value: read here,
# once, and handed on in the returned call, so that one which draws its rows
# is judged and fitted on one draw. 'subset' is the value as the matrix
# interface reads it, forced only there. The returned 'subset' is NULL where
# the judgment needs none; 'unread' is TRUE for a formula's subset that cannot
# be read, which the fit is left to refuse.
readAutoSubset <- function(
  matchedCall,
  formula,
  data,
  dataIsMissing,
  callingEnv,
  subset
) {
  result <- list(call = matchedCall, subset = NULL, unread = FALSE)
  # what the caller wrote, which a call already handed on records
  written <- writtenCall(matchedCall)$subset
  if (
    is.null(written) ||
      inherits(formula, "dbartsData") ||
      !responseJudgedByRows(
        autoRawResponse(formula, data, dataIsMissing, callingEnv)
      )
  ) {
    return(result)
  }
  if (is.formula(formula)) {
    matchedCall <- recoverForwardedSubset(
      matchedCall,
      data,
      environment(formula),
      callingEnv
    )
    asWritten <- matchedCall$subset
    read <- readSubsetOnce(matchedCall, asWritten, data, environment(formula))
    if (identical(read$subset, asWritten)) {
      result$unread <- TRUE
      return(result)
    }
    value <- eval(read$subset)
    matchedCall <- read
  } else {
    value <- subset
  }
  result$call <- handOn(
    matchedCall,
    list(subset = value),
    list(subset = written)
  )
  result$subset <- value
  result
}

# Whether family = "auto" could judge the rows 'subset' keeps differently from
# all of them: text declares no categories, and a matrix is read by its values.
# A factor keeps its levels, and a Surv is a survival response on any rows.
responseJudgedByRows <- function(response) {
  (is.character(response) || is.matrix(response)) &&
    !inherits(response, "Surv")
}

detectAutoResponse <- function(
  formula,
  data,
  dataIsMissing,
  callingEnv,
  subset = NULL
) {
  response <- autoRawResponse(
    formula,
    data,
    dataIsMissing,
    callingEnv,
    subset
  )
  if (is.null(response)) {
    return(NULL)
  }
  classifyResponse(response)
}

# family = "auto" reads an n x K (K >= 3) numeric matrix of non-negative whole
# numbers as multinomial counts. A row with a missing cell is a missing
# response, routed through na.action as the explicit multinomial path does,
# so only the complete rows are checked. A pre-built dbartsData holds no raw
# response to read; it recorded the counts when it was built, checked then.
# Returns list(K) or NULL.
detectAutoCounts <- function(
  formula,
  data,
  dataIsMissing,
  callingEnv,
  subset = NULL
) {
  if (inherits(formula, "dbartsData")) {
    counts <- dataCounts(formula)
    return(if (!is.null(counts) && ncol(counts) >= 3L) list(K = ncol(counts)))
  }
  response <- autoRawResponse(
    formula,
    data,
    dataIsMissing,
    callingEnv,
    subset
  )
  if (isAutoCountMatrix(response)) list(K = ncol(response)) else NULL
}

# A 3+-level unordered factor or character response selects multinomial. A
# pre-built dbartsData recorded the response's type and level count when it
# was built, as it does for detectAutoOrdinal below; one that carries counts
# holds no labels and is detectAutoCounts'.
detectAutoMultinomial <- function(
  formula,
  data,
  dataIsMissing,
  callingEnv,
  subset = NULL
) {
  info <- if (inherits(formula, "dbartsData")) {
    if (is.null(dataCounts(formula))) {
      list(
        type = formula@response.type,
        n.levels = formula@response.n.levels
      )
    }
  } else {
    detectAutoResponse(formula, data, dataIsMissing, callingEnv, subset)
  }
  if (
    !is.null(info) &&
      info$type %in% c("factor", "character") &&
      !is.na(info$n.levels) &&
      info$n.levels >= 3L
  ) {
    info
  } else {
    NULL
  }
}

# The ordinal analog of detectAutoMultinomial: a 3+-level ORDERED factor
# response selects family = "ordinal". Only is.ordered() responses match,
# so ordinal and unordered multinomial never
# overlap; everything else stays on the standard path.
detectAutoOrdinal <- function(
  formula,
  data,
  dataIsMissing,
  callingEnv,
  subset = NULL
) {
  # a pre-built dbartsData holds no raw response to classify; it recorded the
  # response's type and level count when it was built
  info <- if (inherits(formula, "dbartsData")) {
    list(
      type = formula@response.type,
      n.levels = formula@response.n.levels
    )
  } else {
    detectAutoResponse(formula, data, dataIsMissing, callingEnv, subset)
  }
  if (
    !is.null(info) &&
      identical(info$type, "ordered factor") &&
      !is.na(info$n.levels) &&
      info$n.levels >= 3L
  ) {
    info
  } else {
    NULL
  }
}

# Matches a category offset's column names to the category levels: unnamed
# columns stay positional, and a permutation of the levels is always
# reordered by name. Other names are refused, except for levels synthesized
# from an unnamed count matrix, where names are ignored (positional).
# Accepts a data frame.
alignCategoryColumns <- function(
  offset,
  levels,
  argument,
  synthesized = FALSE
) {
  if (is.null(offset) || isFALSE(offset) || is.function(offset)) {
    return(offset)
  }
  if (is.data.frame(offset)) {
    offset <- as.matrix(offset)
  }
  nms <- colnames(offset)
  # the categories of an unnamed count matrix are its column positions, so
  # names on the offset say nothing there, a permutation of "1".."K" included
  if (is.null(nms) || identical(nms, levels) || synthesized) {
    return(offset)
  }
  if (
    length(nms) == length(levels) &&
      setequal(nms, levels) &&
      !anyDuplicated(nms)
  ) {
    return(offset[, levels, drop = FALSE])
  }
  stop(
    "the column names of '",
    argument,
    "' must be the category levels (",
    quotedLevelList(levels, comma = TRUE),
    "); rename them to the category levels or remove them with unname()"
  )
}

# The category offset of the fit-time test rows. An explicit 'offset.test' is
# taken as given (its shape is validated by the sampler's entrance), a function
# being one that names 'offset', read here with the training offset less the
# rows its na.action dropped, as the other families read it; an explicit FALSE
# means offset.test = NULL. Omitted beside a training offset, whose rows are
# the training rows, it is asked for.
resolveMultinomialTestOffset <- function(sampler, offset, offset.test) {
  x.test <- sampler$data@x.test
  if (isFALSE(offset.test)) {
    return(NULL)
  }
  if (!is.null(offset.test)) {
    if (is.null(x.test)) {
      stop("'offset.test' must be null when 'test' is null")
    }
    return(if (is.function(offset.test)) offset.test(offset) else offset.test)
  }
  if (!is.null(offset) && !is.null(x.test)) {
    refuseOffsetElsewhere(
      matrixOffsetArgument,
      "test",
      "give 'offset.test' for them",
      sameRows = sameTestRows
    )
  }
  NULL
}

# The multinomial (softmax) fit path, reached from bart2's family =
# "multinomial" branch after ingestion validation. y is the validated factor
# response; K = nlevels(y) follows from it. The sampler is built directly
# through dbarts()'s own family = "multinomial" dispatch, the same public
# construction path dbarts(x, y, family = "multinomial") reaches, so bart2's
# usual tree prior/leaf.prior/resid.prior/control machinery resolves
# n.trees, n.chains, the tree prior and k exactly as it would for any other
# family. No warm start and no two-phase burn-in/sample split: both are
# skipped, as a single run call needs neither. offset, when
# non-NULL, is the validated n x K category offset (bart2's own matrix-only
# surface, above); it is installed on the constructed sampler through
# $setCategoryOffset, before the run - never through the dbarts()
# call's own flat offset argument.
bart2Multinomial <- function(
  matchedCall,
  callingEnv,
  control,
  y,
  sigest,
  combineChains,
  offset = NULL,
  offset.test = NULL,
  keepSampler = FALSE,
  samplerOnly = FALSE,
  warm.start = NULL,
  n.grow.sweeps = 0L,
  callback = NULL,
  dataObject = FALSE,
  rows = NULL
) {
  K <- nlevels(y)
  if (!is.null(warm.start)) {
    refuseWarmStartAtForests(K, "'warm.start'")
  }

  priors <- buildSamplerPriors(matchedCall, nodeK = matchedCall[["k"]])

  # one bartcore_create, through the public multinomial dispatch: the factor
  # response IS the count-matrix declaration (dbarts()'s own
  # resolveMultinomialCounts one-hot expands it against the response y is
  # already validated to be)
  samplerCall <- buildHostSamplerCall(
    matchedCall,
    control,
    priors,
    family = "multinomial",
    sigest = sigest
  )
  # a data object is the sampler's own data and holds the response; one the
  # sampler's data was cut from is already cut to the rows it kept
  if (!dataObject) {
    samplerCall$data <- y
  }

  sampler <- eval(samplerCall, envir = callingEnv)
  # no store: the fresh sampler's state stays the promise read at first use;
  # the offset loses the rows the sampler's na.action dropped
  offset <- alignCategoryColumns(offset, levels(y), "offset")
  offset.test <- alignCategoryColumns(offset.test, levels(y), "offset.test")
  if (!is.null(offset)) {
    if (!is.null(sampler$data@na.action)) {
      offset <- offset[-unclass(sampler$data@na.action), , drop = FALSE]
    }
    sampler$setCategoryOffset(offset, updateState = FALSE)
  }
  testOffset <- resolveMultinomialTestOffset(sampler, offset, offset.test)
  if (!is.null(testOffset)) {
    sampler$setCategoryTestOffset(testOffset)
  }
  if (isTRUE(samplerOnly)) {
    return(sampler)
  }
  refuseUnsplittableFit(sampler$data)
  initializeForests(sampler, warm.start, n.grow.sweeps, fromPrior = FALSE)

  samples <- bartcoreSamplerRun(
    sampler,
    control@n.burn,
    control@n.samples,
    callback
  )

  # the sampler took 'rows' of y and dropped its na.action's rows from those;
  # cut y the same way before it is stored, so object$y and the fitted
  # channels agree
  if (!is.null(rows)) {
    y <- y[rows]
  }
  if (!dataObject && !is.null(sampler$data@na.action)) {
    y <- y[-unclass(sampler$data@na.action)]
  }

  result <- packageMultinomialResults(
    control,
    sampler,
    y,
    levels(y),
    K,
    samples,
    combineChains,
    predictorNames = colnames(dataPredictors(sampler$data)),
    data = sampler$data
  )
  # keepTrees retains the saved trees predict.bartMultinomial replays through
  # (the sampling sweeps wrote them regardless), and the sampler's coded design
  # (the sampler's predictors) codes newdata to the training columns.
  # keepSampler retains $fit on its own, independent of keepTrees, so a caller
  # can see the sampler without paying for the K forests' saved trees.
  if (control@keepTrees || keepSampler) {
    if (control@keepTrees) {
      sampler$storeState()
    }
    result$fit <- sampler
  }
  result
}

# The grouped-count analog of bart2Multinomial: y is the validated n x K
# count matrix (bart2's count-matrix branch above) and levels are the
# resolved category names (colnames(y), or the index fallback). Mirrors
# bart2Multinomial's direct construction exactly - same priors, same one
# bartcore_create through dbarts()'s own family = "multinomial" dispatch -
# with y itself, already an n x K matrix, as the response:
# resolveMultinomialCounts passes a matrix straight through. A one-hot y
# with every row sum 1 is therefore the same draw stream as bart2Multinomial
# on the equivalent factor (the single-trial reduction). offset, as for
# bart2Multinomial, is installed through $setCategoryOffset.
bart2MultinomialCounts <- function(
  matchedCall,
  callingEnv,
  control,
  y,
  levels,
  sigest,
  combineChains,
  offset = NULL,
  offset.test = NULL,
  keepSampler = FALSE,
  samplerOnly = FALSE,
  warm.start = NULL,
  n.grow.sweeps = 0L,
  callback = NULL,
  dataObject = FALSE,
  rows = NULL
) {
  K <- ncol(y)
  if (!is.null(warm.start)) {
    refuseWarmStartAtForests(K, "'warm.start'")
  }

  priors <- buildSamplerPriors(matchedCall, nodeK = matchedCall[["k"]])

  samplerCall <- buildHostSamplerCall(
    matchedCall,
    control,
    priors,
    family = "multinomial",
    sigest = sigest
  )
  # a data object is the sampler's own data and holds the response; one the
  # sampler's data was cut from is already cut to the rows it kept
  if (!dataObject) {
    samplerCall$data <- y
  }

  sampler <- eval(samplerCall, envir = callingEnv)
  # no store: the fresh sampler's state stays the promise read at first use;
  # the offset loses the rows the sampler's na.action dropped
  synthesized <- is.null(colnames(y))
  offset <- alignCategoryColumns(offset, levels, "offset", synthesized)
  offset.test <- alignCategoryColumns(
    offset.test,
    levels,
    "offset.test",
    synthesized
  )
  if (!is.null(offset)) {
    if (!is.null(sampler$data@na.action)) {
      offset <- offset[-unclass(sampler$data@na.action), , drop = FALSE]
    }
    sampler$setCategoryOffset(offset, updateState = FALSE)
  }
  testOffset <- resolveMultinomialTestOffset(sampler, offset, offset.test)
  if (!is.null(testOffset)) {
    sampler$setCategoryTestOffset(testOffset)
  }
  if (isTRUE(samplerOnly)) {
    return(sampler)
  }
  refuseUnsplittableFit(sampler$data)
  initializeForests(sampler, warm.start, n.grow.sweeps, fromPrior = FALSE)

  samples <- bartcoreSamplerRun(
    sampler,
    control@n.burn,
    control@n.samples,
    callback
  )

  # cut y as the sampler cut it, as for a factor response
  if (!is.null(rows)) {
    y <- y[rows, , drop = FALSE]
  }
  if (!dataObject && !is.null(sampler$data@na.action)) {
    y <- y[-unclass(sampler$data@na.action), , drop = FALSE]
  }

  result <- packageMultinomialResults(
    control,
    sampler,
    y,
    levels,
    K,
    samples,
    combineChains,
    predictorNames = colnames(dataPredictors(sampler$data)),
    data = sampler$data,
    levels.source = if (synthesized) "index" else "labels"
  )
  if (control@keepTrees || keepSampler) {
    if (control@keepTrees) {
      sampler$storeState()
    }
    result$fit <- sampler
  }
  result
}

# Reshapes one K-carrying channel (lead x K x n.samples (x n.chains): the run's
# train/test channel, predict's replay, and the per-category varcount channel
# all share this raw shape - lead is the observations for the fits, the
# predictors for varcount) into the package's draws-first convention:
# (n.chains x) n.samples x lead x K, combining the chain margin as bart2's other
# families do, with levels named on the trailing K margin so every K-shaped
# output threads them. leadNames, when supplied, names the lead margin (the
# predictor names varcount threads); the fits leave it NULL.
shapeMultinomialChannel <- function(
  raw,
  levels,
  n.chains,
  combineChains,
  leadNames = NULL
) {
  out <- if (n.chains == 1L) {
    combined <- aperm(raw, c(3L, 1L, 2L))
    # a one-chain fit's raw replay carries no chain axis of its own to
    # permute; combineChains = FALSE still keeps a length-1 one (dec-A79)
    if (combineChains) combined else addChainDimension(combined)
  } else if (combineChains) {
    a <- aperm(raw, c(3L, 4L, 1L, 2L))
    d <- dim(a)
    dim(a) <- c(d[1L] * d[2L], d[3L], d[4L])
    a
  } else {
    aperm(raw, c(4L, 3L, 1L, 2L))
  }
  numDims <- length(dim(out))
  dn <- rep(list(NULL), numDims)
  dn[[numDims]] <- levels
  # assigning NULL through [[<- would drop the slot, so guard the lead margin
  if (!is.null(leadNames)) {
    dn[[numDims - 1L]] <- leadNames
  }
  dimnames(out) <- dn
  out
}

# Re-derives a K-margined packaged channel's requested combineChains shape
# from however it is currently stored: forestFits' trailing n/forest pair
# (trailing = 2) or glue's trailing ragged margin (trailing = 1), generalizing
# combineOrUncombineChains (a single trailing margin) to what
# shapeMultinomialChannel widens. Used by extract(type = "forest") to serve
# either convention regardless of the fit's own packaged combineChains, the
# same on-demand reshape yhat.train already gets there. At one chain,
# combine = FALSE still folds out a length-1 chain margin (dec-A79): the
# array(..., c(d[1] %/% n.chains, n.chains, ...)) below already does that at
# n.chains = 1 - it is a reshape, not a split, since d[1] %/% 1 is d[1] - so
# no separate case is needed. Round-trips bitwise with
# shapeMultinomialChannel's own combine/uncombine forms.
reshapeChainedChannel <- function(x, n.chains, combine, trailing) {
  d <- dim(x)
  storedCombined <- length(d) == trailing + 1L
  if (storedCombined == combine) {
    return(x)
  }
  dn <- dimnames(x)
  trailIdx <- seq_len(trailing) + 2L
  if (combine) {
    a <- aperm(x, c(2L, 1L, trailIdx))
    dim(a) <- c(d[1L] * d[2L], d[trailIdx])
    if (!is.null(dn)) {
      dimnames(a) <- c(list(NULL), dn[trailIdx])
    }
  } else {
    a <- array(x, c(d[1L] %/% n.chains, n.chains, d[trailIdx - 1L]))
    a <- aperm(a, c(2L, 1L, trailIdx))
    if (!is.null(dn)) {
      dimnames(a) <- c(list(NULL, NULL), dn[trailIdx - 1L])
    }
  }
  a
}

# Reshapes one run result into a bart2(family = "multinomial") fit.
# samples$train is n.obs x K x n.samples (x n.chains); the K-carrying softmax
# probabilities are already the identified quantity the engine reports (the
# run's train channel is the identified deliverable), so no
# probabilityFromLatents-style transform applies here, unlike the binary
# families. Reshaped to the package's
# draws-first convention (n.chains x) n.samples x n.obs x K - matching
# combineChains as bart2's other families do - with the resolved category
# levels named on the trailing K margin so every K-shaped output threads them.
# levels is passed in rather than derived from y, since y is a factor for the
# label path but the count matrix itself for the count path (levels(y.train)
# vs. colnames(y.train)/index fallback; see bart2Multinomial/
# bart2MultinomialCounts).
#
# varcount is the per-sample per-category split-usage channel: each category
# forest's per-draw variable counts, reshaped like yhat.train to (n.chains x)
# n.samples x p x K with levels on the K margin and predictorNames on the p
# margin, one K-margin array like every other K-shaped output here.
packageMultinomialResults <- function(
  control,
  sampler,
  y,
  levels,
  K,
  samples,
  combineChains,
  predictorNames = NULL,
  data = NULL,
  levels.source = "labels"
) {
  n.chains <- control@n.chains
  trainNames <- if (!is.null(data)) dataRowNames(data, "train")
  testNames <- if (!is.null(data)) dataRowNames(data, "test")

  # both the train (n.obs x K x n.samples (x n.chains)) and the test channel
  # reshape identically to the package's draws-first convention with levels
  # named on the trailing K margin; the test channel (yhat.test) is the same
  # softmax blend on the held-out rows, present only when 'test' was supplied.
  # predict.bartMultinomial reshapes its replayed channel through the same map.
  shapeChannel <- function(raw, rowNames) {
    shapeMultinomialChannel(
      raw,
      levels,
      n.chains,
      combineChains,
      leadNames = rowNames
    )
  }

  result <- list(
    call = storedFitCall(control@call),
    family = "multinomial",
    levels = levels,
    levels.source = levels.source,
    K = K,
    n.chains = n.chains,
    n.trees = sampler$control@n.trees,
    y = y,
    yhat.train = shapeChannel(samples$train, trainNames),
    # the per-category varcount channel shares the fits' raw p x K x n.samples
    # shape, so the same reshape applies with predictor names on the p margin
    varcount = shapeMultinomialChannel(
      samples$varcount,
      levels,
      n.chains,
      combineChains,
      leadNames = predictorNames
    )
  )
  if (!is.null(samples$test)) {
    result$yhat.test <- shapeChannel(samples$test, testNames)
  }
  descriptors <- fitDescriptors(sampler)
  result$leaf.prior <- descriptors$leaf.prior
  result$fixed <- descriptors$fixed
  result$row.names.train <- trainNames
  result$row.names.test <- testNames
  # absent, not NULL, off a complete fit, as bart's own packager keeps it
  if (!is.null(data) && !is.null(data@na.action)) {
    result$na.action <- data@na.action
  }
  # the training category offset, for predict() with no newdata to replace
  if (!is.null(data) && !is.null(dataCategoryOffset(data))) {
    result$offset <- dataCategoryOffset(data)
  }
  # the compiled callback's values, in yhat.train's layout; absent without one
  result$callback <- convertSamplesFromDbartsToBart(
    samples$callback,
    control@n.chains,
    combineChains
  )
  result <- withCloseCalls(result, attr(samples, "close.calls"))
  result <- withFitWeights(result, sampler)
  # a fit kept without its call carries none, as a bart fit does
  result <- dropAbsentCall(result)
  class(result) <- "bartMultinomial"
  result
}

# The cumulative-probit category probabilities for one posterior draw: given
# the latent means eta (length n) and the K-1 finite thresholds gamma
# (gamma_1 < ... < gamma_{K-1}), returns the
# n x K matrix P(y = k) = Phi(gamma_k - eta) - Phi(gamma_{k-1} - eta), with
# gamma_0 = -Inf and gamma_K = +Inf supplying the boundary columns of 0 and 1.
# Shared by the fit-time reshape and predict.bartOrdinal's replay.
ordinalCategoryProbabilities <- function(eta, thresholds) {
  n <- length(eta)
  K <- length(thresholds) + 1L
  bounds <- matrix(0, n, K + 1L)
  bounds[, K + 1L] <- 1
  for (j in seq_len(K - 1L)) {
    bounds[, j + 1L] <- pnorm(thresholds[j] - eta)
  }
  bounds[, 2L:(K + 1L), drop = FALSE] - bounds[, 1L:K, drop = FALSE]
}

# The ordinal (cumulative probit) fit path, reached from bart2's family =
# "ordinal" branch. Unlike multinomial's K-forest
# engine, ordinal is a SINGLE forest whose kept samples report the latent
# eta = f(x) (like probit) and, in an ordinal-only run channel, the per-draw
# K-1 thresholds; the n x K category probabilities are synthesized here from the
# two. A single run(n.burn, n.samples) drives the whole chain (the threshold
# channel is aligned with each kept sweep's latent draw), so no per-sample
# state read is needed. dbarts(family = "ordinal") does the 1-based recoding,
# the fixed unit scale, and attaches K, so this reuses the standard bart2
# sampler-build machinery unchanged. The fit is class "bartOrdinal", never
# "bart", so the K-widened arrays never flow through a single-forest method.
bart2Ordinal <- function(
  matchedCall,
  callingEnv,
  control,
  combineChains,
  keepSampler = FALSE,
  samplerOnly = FALSE,
  warm.start = NULL,
  n.grow.sweeps = 0L,
  callback = NULL
) {
  priors <- buildSamplerPriors(matchedCall, nodeK = matchedCall[["k"]])

  samplerCall <- buildHostSamplerCall(
    matchedCall,
    control,
    priors,
    family = "ordinal"
  )

  sampler <- eval(samplerCall, envir = callingEnv)
  if (isTRUE(samplerOnly)) {
    return(sampler)
  }
  refuseUnsplittableFit(sampler$data)
  initializeForests(sampler, warm.start, n.grow.sweeps, fromPrior = FALSE)

  K <- sampler$model@n.categories
  levels <- sampler$data@response.levels
  n.chains <- control@n.chains
  n.obs <- length(dataResponse(sampler$data))
  n.test <- NROW(sampler$data@x.test)
  n.samples <- control@n.samples

  probsTrain <- array(0, c(n.obs, K, n.samples, n.chains))
  latentTrain <- array(0, c(n.obs, n.samples, n.chains))
  probsTest <- if (n.test > 0L) {
    array(0, c(n.test, K, n.samples, n.chains))
  } else {
    NULL
  }
  latentTest <- if (n.test > 0L) {
    array(0, c(n.test, n.samples, n.chains))
  } else {
    NULL
  }
  thresholdsRaw <- array(0, c(K - 1L, n.samples, n.chains))

  # one run drives the whole chain; the thresholds ride their own run channel
  # (r$thresholds, present because the ordinal family carries them), aligned with
  # each kept sweep's latent draw, so no per-sample state read is needed
  r <- bartcoreSamplerRun(sampler, control@n.burn, n.samples, callback)
  # the run's own k channel, present only when drawn; one run drives burn-in
  # and samples both, so there is no burn-in channel to keep
  kRaw <- r[["k"]]

  varWidth <- if (n.chains == 1L) {
    nrow(as.matrix(r$varcount))
  } else {
    dim(r$varcount)[1L]
  }
  varcountRaw <- array(0, c(varWidth, n.samples, n.chains))

  for (chain in seq_len(n.chains)) {
    for (s in seq_len(n.samples)) {
      gamma <- channelColumn(r$thresholds, s, chain, n.chains)
      thresholdsRaw[, s, chain] <- gamma
      etaTrain <- channelColumn(r$train, s, chain, n.chains)
      latentTrain[, s, chain] <- etaTrain
      probsTrain[,, s, chain] <-
        ordinalCategoryProbabilities(etaTrain, gamma)
      if (n.test > 0L) {
        etaTest <- channelColumn(r$test, s, chain, n.chains)
        latentTest[, s, chain] <- etaTest
        probsTest[,, s, chain] <- ordinalCategoryProbabilities(etaTest, gamma)
      }
      varcountRaw[, s, chain] <- channelColumn(r$varcount, s, chain, n.chains)
    }
  }

  # keep the full 3-D (K-1) x n.samples x n.chains thresholds for predict, which
  # pairs each replayed latent draw with its own thresholds
  thresholdsRawFull <- thresholdsRaw

  # drop the trailing singleton chain margin so the reshapers see the
  # n.chains == 1 layout their multinomial/gaussian siblings emit
  if (n.chains == 1L) {
    probsTrain <- array(probsTrain, dim(probsTrain)[1:3])
    latentTrain <- matrix(latentTrain, n.obs, n.samples)
    if (!is.null(probsTest)) {
      probsTest <- array(probsTest, dim(probsTest)[1:3])
      latentTest <- matrix(latentTest, n.test, n.samples)
    }
    thresholdsRaw <- matrix(thresholdsRaw, K - 1L, n.samples)
    varcountRaw <- matrix(varcountRaw, dim(varcountRaw)[1L], n.samples)
  }

  result <- packageOrdinalResults(
    control,
    sampler,
    levels,
    K,
    probsTrain,
    latentTrain,
    probsTest,
    latentTest,
    thresholdsRaw,
    varcountRaw,
    combineChains,
    kRaw
  )
  # the compiled callback's values, in yhat.train's layout; absent without one
  result$callback <- convertSamplesFromDbartsToBart(
    r$callback,
    n.chains,
    combineChains
  )
  # keepTrees retains the saved trees predict.bartOrdinal replays through (the
  # sweeps wrote them regardless), and the sampler codes newdata to the
  # training columns. thresholds.raw supplies predict's per-draw thresholds in
  # the raw (K-1) x n.samples x n.chains layout that pairs with the replayed
  # latent draws, so no re-run is needed.
  if (control@keepTrees) {
    result$thresholds.raw <- thresholdsRawFull
  }
  if (control@keepTrees || keepSampler) {
    if (control@keepTrees) {
      sampler$storeState()
    }
    result$fit <- sampler
  }
  result
}

# Assemble a bart2(family = "ordinal") fit from the synthesized channels.
# yhat.train/test are the n x K category probabilities in the multinomial
# draws-first convention (levels named on the
# K margin); thresholds is the per-draw K-1 vector, the ordinal analog of
# gaussian's sigma; y is rebuilt as the ordered factor of observed categories
# for residuals and reporting.
packageOrdinalResults <- function(
  control,
  sampler,
  levels,
  K,
  probsTrain,
  latentTrain,
  probsTest,
  latentTest,
  thresholdsRaw,
  varcountRaw,
  combineChains,
  kRaw = NULL
) {
  n.chains <- control@n.chains
  trainNames <- dataRowNames(sampler$data, "train")
  testNames <- dataRowNames(sampler$data, "test")

  varcount <- nameVarcount(
    varcountRaw,
    colnames(dataPredictors(sampler$data)),
    n.chains,
    combineChains
  )

  result <- list(
    call = storedFitCall(control@call),
    family = "ordinal",
    levels = levels,
    K = K,
    n.chains = n.chains,
    n.trees = sampler$control@n.trees,
    # the observed category as an ordered factor over the resolved levels, for
    # residuals() and printing (sampler$data@y holds 1-based codes)
    y = factor(
      levels[as.integer(dataResponse(sampler$data))],
      levels = levels,
      ordered = TRUE
    ),
    thresholds = convertSamplesFromDbartsToBart(
      thresholdsRaw,
      n.chains,
      combineChains
    ),
    yhat.train = shapeMultinomialChannel(
      probsTrain,
      levels,
      n.chains,
      combineChains,
      leadNames = trainNames
    ),
    # the latent eta = f(x) draws (type = "bart"/"link"), the single-column
    # probit-scale channel the K probabilities are formed from
    latent.train = nameObservationMargin(
      convertSamplesFromDbartsToBart(latentTrain, n.chains, combineChains),
      trainNames
    ),
    varcount = varcount
  )
  if (!is.null(probsTest)) {
    result$yhat.test <- shapeMultinomialChannel(
      probsTest,
      levels,
      n.chains,
      combineChains,
      leadNames = testNames
    )
    result$latent.test <- nameObservationMargin(
      convertSamplesFromDbartsToBart(latentTest, n.chains, combineChains),
      testNames
    )
  }
  if (!is.null(kRaw)) {
    result[["k"]] <- convertSamplesFromDbartsToBart(
      kRaw,
      n.chains,
      combineChains
    )
  }
  descriptors <- fitDescriptors(sampler)
  result$leaf.prior <- descriptors$leaf.prior
  result$fixed <- descriptors$fixed
  result$row.names.train <- trainNames
  result$row.names.test <- testNames
  # absent, not NULL, off a complete fit, as bart's own packager keeps it
  if (!is.null(sampler$data@na.action)) {
    result$na.action <- sampler$data@na.action
  }
  # the training offset, for predict() with no newdata to replace
  if (!is.null(dataOffset(sampler$data))) {
    result$offset <- dataOffset(sampler$data)
  }
  # the rows out, which the log-likelihood channel reads as bart's
  # single-forest packager records them
  result <- withFitWeights(result, sampler)
  result$active <- fitActiveRows(sampler)
  # a fit kept without its call carries none, as a bart fit does
  result <- dropAbsentCall(result)
  class(result) <- "bartOrdinal"
  result
}

# The negative-binomial mean counts for one posterior draw: the forest models
# the log mean eta = f(x) + c + o, so mu_i = exp(eta_i). Shared by the fit-time
# reshape and predict.bartNegbin's replay.
negbinMeanCounts <- function(eta) {
  exp(eta)
}

# One posterior-predictive count per (draw, observation) of a negative-binomial
# fit: y ~ NB(size = r, mean = mu) with mu the draw's mean count and r its
# shape. mu is a (chains x) draws x obs array; r is the draws-shaped
# shape, broadcast across the observation
# margin so each column shares its draw's r. Only this and predict's ppd touch
# the RNG, so type = "ev"/"bart" stay draw-neutral. 'trials', one per
# observation, are predict's: w new observations summed, one NB(size w r,
# mean w mu) draw, a 0 drawn at 1 and then set to 0, the sum of none.
negbinPpd <- function(mu, r, trials = NULL) {
  d <- dim(mu)
  size <- as.vector(array(r, d))
  mean <- as.vector(mu)
  none <- NULL
  if (!is.null(trials)) {
    w <- rep(
      rep_len(as.double(trials), d[length(d)]),
      each = prod(d[-length(d)])
    )
    none <- w == 0
    w[none] <- 1
    size <- size * w
    mean <- mean * w
  }
  draws <- rnbinom(length(mu), size = size, mu = mean)
  if (!is.null(none)) {
    draws[none] <- 0
  }
  array(draws, d, dimnames(mu))
}

# The negative-binomial count fit path, reached from bart2's family =
# "nbinom" branch. A SINGLE forest fits the log mean eta = f(x) + c + o under
# the Polya-Gamma augmentation; the mean counts mu = exp(eta), the per-draw
# shape r and the leaf-scale k are packaged here. The run is driven one
# kept sample at a time; r and k come from the run's own per-draw channels, so
# no state is serialized per sweep. dbarts(family = "nbinom") does the count
# validation, the fixed unit scale, and attaches the shape spec, so this
# reuses the standard bart2 sampler-build machinery. The fit is class
# "bartNegbin", never "bart".
bart2Negbin <- function(
  matchedCall,
  callingEnv,
  control,
  combineChains,
  keepSampler = FALSE,
  samplerOnly = FALSE,
  warm.start = NULL,
  n.grow.sweeps = 0L,
  callback = NULL
) {
  priors <- buildSamplerPriors(matchedCall, nodeK = matchedCall[["k"]])

  samplerCall <- buildHostSamplerCall(
    matchedCall,
    control,
    priors,
    family = "nbinom"
  )

  sampler <- eval(samplerCall, envir = callingEnv)
  if (isTRUE(samplerOnly)) {
    return(sampler)
  }
  refuseUnsplittableFit(sampler$data)
  initializeForests(sampler, warm.start, n.grow.sweeps, fromPrior = FALSE)

  n.chains <- control@n.chains
  n.obs <- length(dataResponse(sampler$data))
  n.test <- NROW(sampler$data@x.test)
  n.samples <- control@n.samples

  latentTrain <- array(0, c(n.obs, n.samples, n.chains))
  meanTrain <- array(0, c(n.obs, n.samples, n.chains))
  latentTest <- if (n.test > 0L) {
    array(0, c(n.test, n.samples, n.chains))
  } else {
    NULL
  }
  meanTest <- if (n.test > 0L) {
    array(0, c(n.test, n.samples, n.chains))
  } else {
    NULL
  }
  # r is a scalar per (sample, chain), so it rides a sigma-shaped matrix, as
  # does k when the leaf prior draws it
  shapeRaw <- matrix(0, n.samples, n.chains)
  kRaw <- NULL
  varcountRaw <- NULL
  # the compiled callback's values, a run's draw at a time
  callbackRaw <- if (!is.null(callback)) {
    array(NA_real_, c(callback$count, n.samples, n.chains))
  }
  # one run call per kept sample goes
  # through the quiet bartcoreRun, not $run, which would warn once per sample;
  # the per-call tallies are summed here and warned on once below
  bc <- list(ptr = sampler$getPointer())
  gpFallbackTally <- NULL
  slowCountTally <- NULL
  closeCalls <- 0
  # the engine reports a k that grew without bound once per sampler
  kDivergence <- NULL

  for (s in seq_len(n.samples)) {
    # the first kept sample absorbs the burn-in, so every run keeps one sample
    r <- bartcoreRun(
      bc,
      if (s == 1L) control@n.burn else 0L,
      1L,
      callback,
      s - 1L
    )
    tally <- attr(r, "gp.fallback")
    if (!is.null(tally)) {
      gpFallbackTally <- if (is.null(gpFallbackTally)) {
        tally
      } else {
        gpFallbackTally + tally
      }
    }
    slowCountTally <- mergeSlowCountTallies(
      slowCountTally,
      attr(r, "slow.count")
    )
    if (is.null(kDivergence)) {
      kDivergence <- attr(r, "k.diverged")
    }
    if (!is.null(attr(r, "close.calls"))) {
      closeCalls <- closeCalls + attr(r, "close.calls")
    }
    # sigma-shaped, so a single-sample run's channel is exactly this row
    shapeRaw[s, ] <- r$shape
    if (!is.null(callbackRaw)) {
      callbackRaw[, s, ] <- r$callback
    }
    if (!is.null(r[["k"]])) {
      if (is.null(kRaw)) {
        kRaw <- matrix(0, n.samples, n.chains)
      }
      kRaw[s, ] <- r[["k"]]
    }
    if (is.null(varcountRaw)) {
      varWidth <- if (n.chains == 1L) {
        nrow(as.matrix(r$varcount))
      } else {
        dim(r$varcount)[1L]
      }
      varcountRaw <- array(0, c(varWidth, n.samples, n.chains))
    }
    for (chain in seq_len(n.chains)) {
      etaTrain <- channelColumn(r$train, 1L, chain, n.chains)
      latentTrain[, s, chain] <- etaTrain
      meanTrain[, s, chain] <- negbinMeanCounts(etaTrain)
      if (n.test > 0L) {
        etaTest <- channelColumn(r$test, 1L, chain, n.chains)
        latentTest[, s, chain] <- etaTest
        meanTest[, s, chain] <- negbinMeanCounts(etaTest)
      }
      varcountRaw[, s, chain] <- channelColumn(r$varcount, 1L, chain, n.chains)
    }
  }
  if (!is.null(gpFallbackTally)) {
    warnOnGPFallback(structure(list(), "gp.fallback" = gpFallbackTally))
  }
  warnOnSlowCount(structure(list(), slow.count = slowCountTally))
  warnOnKDivergence(structure(list(), k.diverged = kDivergence))
  warnOnCloseCalls(structure(list(), close.calls = closeCalls))

  # drop the trailing singleton chain margin so the reshapers see the
  # n.chains == 1 layout their gaussian siblings emit (shapeRaw keeps its
  # matrix form, the sigma channel's shape)
  if (n.chains == 1L) {
    latentTrain <- matrix(latentTrain, n.obs, n.samples)
    meanTrain <- matrix(meanTrain, n.obs, n.samples)
    if (n.test > 0L) {
      latentTest <- matrix(latentTest, n.test, n.samples)
      meanTest <- matrix(meanTest, n.test, n.samples)
    }
    varcountRaw <- matrix(varcountRaw, dim(varcountRaw)[1L], n.samples)
  }

  result <- packageNegbinResults(
    control,
    sampler,
    latentTrain,
    meanTrain,
    latentTest,
    meanTest,
    shapeRaw,
    varcountRaw,
    combineChains,
    kRaw
  )
  result <- withCloseCalls(result, closeCalls)
  # the compiled callback's values, in yhat.train's layout; absent without one
  if (!is.null(callbackRaw)) {
    result$callback <- convertSamplesFromDbartsToBart(
      if (n.chains == 1L) matrix(callbackRaw, callback$count) else callbackRaw,
      n.chains,
      combineChains
    )
  }
  # keepTrees retains the saved trees predict.bartNegbin replays through (the
  # sweeps wrote them regardless), and shape.raw supplies predict's
  # per-draw r in the raw n.samples x n.chains layout that pairs with the
  # replayed draws.
  if (control@keepTrees && is.null(result[["fixed"]][["shape"]])) {
    result$shape.raw <- shapeRaw
  }
  if (control@keepTrees || keepSampler) {
    if (control@keepTrees) {
      sampler$storeState()
    }
    result$fit <- sampler
  }
  result
}

# Assemble a bart2(family = "nbinom") fit from the synthesized channels.
# yhat.train/test are the mean counts mu = exp(eta), the reported deliverable;
# latent.train/test are the log-mean eta draws (type = "bart"/"link");
# shape is the per-draw r, the count analog of gaussian's sigma; k is the drawn
# leaf scale, absent when fixed; y is the observed counts.
packageNegbinResults <- function(
  control,
  sampler,
  latentTrain,
  meanTrain,
  latentTest,
  meanTest,
  shapeRaw,
  varcountRaw,
  combineChains,
  kRaw = NULL
) {
  n.chains <- control@n.chains
  trainNames <- dataRowNames(sampler$data, "train")
  testNames <- dataRowNames(sampler$data, "test")

  varcount <- nameVarcount(
    varcountRaw,
    colnames(dataPredictors(sampler$data)),
    n.chains,
    combineChains
  )

  result <- list(
    call = storedFitCall(control@call),
    family = "nbinom",
    n.chains = n.chains,
    n.trees = sampler$control@n.trees,
    y = dataResponse(sampler$data),
    # the per-draw shape r, the sigma-shaped count analog
    shape = convertSamplesFromDbartsToBart(
      if (n.chains == 1L) shapeRaw[, 1L] else shapeRaw,
      n.chains,
      combineChains
    ),
    # the mean counts mu = exp(eta) (type = "ev"/"response")
    yhat.train = nameObservationMargin(
      convertSamplesFromDbartsToBart(meanTrain, n.chains, combineChains),
      trainNames
    ),
    # the log-mean eta = f(x) + c + o draws (type = "bart"/"link")
    latent.train = nameObservationMargin(
      convertSamplesFromDbartsToBart(latentTrain, n.chains, combineChains),
      trainNames
    ),
    varcount = varcount
  )
  if (!is.null(meanTest)) {
    result$yhat.test <- nameObservationMargin(
      convertSamplesFromDbartsToBart(meanTest, n.chains, combineChains),
      testNames
    )
    result$latent.test <- nameObservationMargin(
      convertSamplesFromDbartsToBart(latentTest, n.chains, combineChains),
      testNames
    )
  }
  if (!is.null(kRaw)) {
    result[["k"]] <- convertSamplesFromDbartsToBart(
      if (n.chains == 1L) kRaw[, 1L] else kRaw,
      n.chains,
      combineChains
    )
  }
  descriptors <- fitDescriptors(sampler)
  result$leaf.prior <- descriptors$leaf.prior
  result$fixed <- descriptors$fixed
  # a held shape lives only in fit$fixed, as a held k does (dec-B376)
  if (!is.null(descriptors$fixed[["shape"]])) {
    result$shape <- NULL
  }
  result$row.names.train <- trainNames
  result$row.names.test <- testNames
  # absent, not NULL, off a complete fit, as bart's own packager keeps it
  if (!is.null(sampler$data@na.action)) {
    result$na.action <- sampler$data@na.action
  }
  # the training offset, for predict() with no newdata to replace
  if (!is.null(dataOffset(sampler$data))) {
    result$offset <- dataOffset(sampler$data)
  }
  # the rows out, which the log-likelihood channel reads as bart's
  # single-forest packager records them
  result <- withFitWeights(result, sampler)
  result$active <- fitActiveRows(sampler)
  # a fit kept without its call carries none, as a bart fit does
  result <- dropAbsentCall(result)
  class(result) <- "bartNegbin"
  result
}

# Splits a hurdle response into its two ingested parts: the zero-part
# indicator z = 1{y > 0} over all n, and the subset mask {i : y_i > 0} with
# the positive part's working response log(y[S]). y must be finite and
# non-negative (the nbinom non-negative-count precedent, extended to a
# continuous response) and carry at least one exact zero and one positive
# value - the two parts a hurdle needs in order to fit either part at all.
splitHurdleResponse <- function(y) {
  y <- as.double(y)
  if (anyNA(y) || any(!is.finite(y)) || any(y < 0)) {
    stop(
      "family = \"hurdle.lognormal\" requires a non-negative, finite ",
      "numeric response"
    )
  }
  positive <- y > 0
  if (!any(positive)) {
    stop(
      "family = \"hurdle.lognormal\" requires at least one positive response ",
      "value for the positive-part fit"
    )
  }
  if (all(positive)) {
    stop(
      "family = \"hurdle.lognormal\" requires at least one exact zero; a ",
      "response with no zeros is an ordinary continuous fit"
    )
  }
  list(
    z = as.double(positive),
    positive = positive,
    logPositive = log(y[positive])
  )
}

# A column complete on the positive rows but NA anywhere else is NA only on
# the zero rows (the two row sets are exhaustive): the positive part trains
# on the positive rows alone, so it never sees that column's missing values,
# yet its OWN 'test' call - forced to the full design so the combine covers
# the zero rows too - evaluates it at every row. A column NA on both row
# sets stays constructible: the positive part saw the missing value in
# training and has a route for it.
refuseHurdlePositiveMissingness <- function(x, positive) {
  if (inherits(x, "dbartsMixedMatrix")) {
    x <- as.matrix(x)
  }
  numColumns <- NCOL(x)
  offending <- integer(0L)
  for (j in seq_len(numColumns)) {
    column <- x[, j]
    if (anyNA(column[positive])) {
      next
    }
    if (!anyNA(column[!positive])) {
      next
    }
    offending <- c(offending, j)
  }
  if (length(offending) == 0L) {
    return(invisible(NULL))
  }
  predictorNames <- colnames(x)
  labels <- if (is.null(predictorNames)) {
    paste0("column ", offending)
  } else {
    paste0("'", predictorNames[offending], "'")
  }
  shown <- labels[seq_len(min(5L, length(labels)))]
  stop(
    "family = \"hurdle.lognormal\": ",
    toString(shown),
    if (length(labels) > 5L) {
      paste0(" and ", length(labels) - 5L, " more column(s)")
    },
    if (length(labels) == 1L) " has" else " have",
    " missing values only on rows where y is zero, so the positive part, ",
    "which is fit to the positive rows, cannot learn where to send them. ",
    "If the values are missing because y is zero, the column follows from ",
    "the outcome and should not be a predictor; otherwise drop those rows ",
    "(na.action = na.omit) or impute them"
  )
}

# A hurdle fit's weights mark rows in (1) and out (0) of both parts: its zero
# part is a probit fit, which takes no other value, and 0 and 1 read the same as
# counts of identical rows or as precisions.
refuseHurdleWeights <- function(weights) {
  if (is.null(weights) || all(weights %in% c(0, 1))) {
    return(invisible(NULL))
  }
  stop(
    "family = \"hurdle.lognormal\" takes weights of 0 and 1 only: a 0 holds a ",
    "row out of both parts and a 1 keeps it. For whole-number counts, repeat ",
    "each row its weight's number of times",
    call. = FALSE
  )
}

# Whether an na.action drops a row it finds incomplete (na.omit and
# na.exclude), as against refusing it or passing it on.
dropsIncompleteRows <- function(na.action) {
  action <- tryCatch(match.fun(na.action), error = function(e) NULL)
  identical(action, stats::na.omit) || identical(action, stats::na.exclude)
}

# The matrix interface's response and per-row channels with a row whose channel
# is missing marked missing in the response and given a stand-in value in the
# channel: the na.action step that follows drops it as it drops a missing
# response, and records it.
foldIncompleteRows <- function(y, channels) {
  y <- as.double(y)
  for (name in names(channels)) {
    channel <- channels[[name]]
    if (is.numeric(channel) && length(channel) == length(y) && anyNA(channel)) {
      y[is.na(channel)] <- NA_real_
      channel[is.na(channel)] <- 1
      channels[[name]] <- channel
    }
  }
  list(y = y, channels = channels)
}

# The arguments that hold rows or settle them, which the hurdle's one data
# object has read: a part's call carries the data object in their place.
hurdleIngestedArguments <- c(
  "data",
  "test",
  "subset",
  "weights",
  "offset",
  "offset.test",
  "na.action",
  "factors"
)

# The one data object a hurdle fit's parts are cut from, made as dbarts() makes
# its own: the predictors and response, or a formula, or a data object taken
# whole, with the arguments that hold rows read once and handed on as values,
# and beside it, `zero`, the zero part's own offset, NULL where it has none.
ingestHurdleData <- function(
  matchedCall,
  callingEnv,
  formula,
  data,
  dataGiven,
  na.action,
  subset = NULL,
  weights = NULL
) {
  dataCall <- redirectCall(
    matchedCall,
    quoteInNamespace(dbartsData),
    callFormals = formals(dbarts::bart)
  )
  # the cut settings ride the control, and reach the parts through it
  dataCall[c("n.cuts", "useQuantiles")] <- NULL
  dataCall$keep.data <- FALSE
  handed <- list(formula = formula)
  dataObject <- inherits(formula, "dbartsData")
  matrixRoute <- !is.formula(formula) && !dataObject
  kept <- if (matrixRoute && !is.null(subset)) {
    keptRows(subset[[1L]], NROW(data))
  }
  if (
    dataGiven &&
      is.numeric(data) &&
      any(is.infinite(if (is.null(kept)) data else data[kept]))
  ) {
    stop(
      "family = \"hurdle.lognormal\" requires a non-negative, finite ",
      "numeric response"
    )
  }
  if (dataGiven && "data" %in% names(dataCall)) {
    handed["data"] <- list(data)
  }

  # an offset written as list(zero = , positive = ) states each part's: the
  # positive element rides the data object, the zero element is read beside it
  # (a data object has one offset slot and ignores what is written beside it)
  offsets <- if (dataObject) {
    NULL
  } else {
    readHurdleOffsets(matchedCall, callingEnv)
  }
  zeroSpec <- NULL
  foldedZero <- NULL
  for (argument in c("offset", "offset.test")) {
    reading <- offsets[[argument]]
    if (is.null(reading) || !reading$list) {
      next
    }
    zeroSpec[[argument]] <- reading$elements["zero"]
    positive <- reading$elements["positive"]
    # a test element left out takes its part's default, as the argument left
    # out does
    if (argument == "offset.test" && !"positive" %in% reading$given) {
      dataCall$offset.test <- NULL
      next
    }
    # an element handed over as values is the argument as a vector is, and is
    # recorded as one
    dataCall[argument] <- list(positive[[1L]])
  }
  # offset.test = offset is each part's own, and none where the list has none
  if (
    isTRUE(offsets$offset$list) &&
      is.null(offsets$offset$elements$positive) &&
      identical(offsets$offset.test$expr, quote(offset))
  ) {
    dataCall["offset.test"] <- list(NULL)
  }
  hasZeroOffset <- !is.null(zeroSpec[["offset"]]) &&
    !is.null(zeroSpec[["offset"]][[1L]])
  hasZeroTest <- !is.null(zeroSpec[["offset.test"]]) &&
    !is.null(zeroSpec[["offset.test"]][[1L]])

  # with the matrix interface the subset is an index and the weights a vector,
  # each read here once; a formula's are expressions over its data, which the
  # data object reads once
  if (matrixRoute) {
    if (!is.null(subset)) {
      handed["subset"] <- subset
    }
    if (!is.null(weights)) {
      handed["weights"] <- weights
    }
    # a missing weight or offset marks its row incomplete, and na.omit and
    # na.exclude drop it from both parts (the matrix interface of the other
    # families refuses it under every na.action)
    if (dataGiven && dropsIncompleteRows(na.action)) {
      channels <- list()
      if (!is.null(weights)) {
        channels$weights <- weights[[1L]]
      }
      for (argument in c("offset", "offset.test")) {
        reading <- offsets[[argument]]
        if (is.null(reading) || argument == "offset.test") {
          next
        }
        if (reading$list) {
          positive <- reading$elements["positive"][[1L]]
          if (!is.null(positive)) {
            if (!reading$values) {
              dataCall <- handOnOffset(dataCall, positive, callingEnv)
            }
            channels$offset <- evaluateHurdleOffset(
              dataCall$offset,
              reading$values,
              callingEnv
            )
          }
        } else {
          dataCall <- handOnOffset(dataCall, reading$expr, callingEnv)
          channels$offset <- evaluateHurdleOffset(
            dataCall$offset,
            FALSE,
            callingEnv
          )
        }
      }
      if (hasZeroOffset) {
        if (!offsets$offset$values) {
          zeroSpec$offset[[1L]] <- handOnOffset(
            call("list"),
            zeroSpec$offset[[1L]],
            callingEnv
          )$offset
        }
        channels$zero <- evaluateHurdleOffset(
          zeroSpec$offset[[1L]],
          offsets$offset$values,
          callingEnv
        )
      }
      folded <- foldIncompleteRows(data, channels)
      handed["data"] <- list(folded$y)
      if (!is.null(weights)) {
        handed["weights"] <- list(folded$channels$weights)
      }
      if (!is.null(channels$offset) && anyNA(channels$offset)) {
        handed["offset"] <- list(folded$channels$offset)
      }
      if (!is.null(channels$zero) && anyNA(channels$zero)) {
        foldedZero <- folded$channels$zero
      }
    }
  }
  if (hasZeroOffset || hasZeroTest) {
    # read once here, and handed to the data object and to the reading of the
    # zero element beside it
    if (!is.null(dataCall[["test"]])) {
      handed["test"] <- list(eval(dataCall[["test"]], callingEnv))
    }
    if (
      is.formula(formula) &&
        !is.null(dataCall[["subset"]]) &&
        is.null(handed[["subset"]])
    ) {
      value <- tryCatch(
        eval(dataCall[["subset"]], data, environment(formula)),
        error = function(e) NULL
      )
      if (!is.null(value)) {
        handed["subset"] <- list(value)
      }
    }
  }
  handed$formula <- markFitDoor(handed$formula)
  ingested <- withCallingHandlers(
    eval(handOn(dataCall, handed), callingEnv),
    # an offset written as a list is refused in its part's words
    dbartsOffsetRowsError = function(e) {
      if (isTRUE(offsets$offset$list) && identical(e$rows, "test")) {
        refuseOffsetElsewhere(
          e$argument,
          "test",
          "give offset.test = list(zero = , positive = ) for them",
          sameRows = sameTestRows,
          subject = "the positive part's 'offset'"
        )
      }
    }
  )
  if (!hasZeroOffset && !hasZeroTest) {
    return(list(data = ingested, zero = NULL))
  }

  zero <- list(offset = NULL, offset.test = NULL, record = NULL)
  if (hasZeroOffset) {
    zeroCall <- dataCall[names(dataCall) %in% c("", "subset", "na.action")]
    zeroCall$formula <- NULL
    zeroCall$keep.data <- FALSE
    zeroHanded <- list(
      formula = if (matrixRoute) {
        formula
      } else {
        structure(
          stats::reformulate(
            "1",
            response = formula[[2L]],
            env = environment(formula)
          ),
          readsRowsOnly = TRUE
        )
      }
    )
    if ("data" %in% names(handed)) {
      zeroHanded["data"] <- handed["data"]
    } else if ("data" %in% names(dataCall)) {
      zeroCall$data <- dataCall$data
    }
    if ("subset" %in% names(handed)) {
      zeroHanded["subset"] <- handed["subset"]
    }
    zeroElement <- zeroSpec$offset[[1L]]
    if (!is.null(foldedZero)) {
      zeroHanded["offset"] <- list(foldedZero)
    } else {
      zeroCall$offset <- zeroElement
    }
    zeroData <- eval(handOn(zeroCall, zeroHanded), callingEnv)
    merged <- mergeZeroOffsetRows(ingested, zeroData)
    ingested <- merged$ingested
    zero$offset <- merged$offset
    zero$record <- dataWritten(zeroData, "offset")
  }
  zero$offset.test <- zeroTestOffset(
    zero,
    zeroSpec,
    offsets,
    handed[["test"]],
    ingested,
    callingEnv
  )
  list(data = ingested, zero = zero)
}

# `call` with the offset `expr` handed on: evaluated in `env` at the first
# reading.
handOnOffset <- function(call, expr, env) {
  call["offset"] <- list(expr)
  if (is.call(expr) && !isHandedOn(expr)) {
    call <- handOnReading(call, "offset", function() eval(expr, env))
  }
  call
}

# How an offset (or offset.test) argument is written: a plain expression or
# vector, or list(zero = , positive = ) naming each part's, either left out. A
# list written in the call has its elements as expressions, each recorded as its
# own; one handed over in a variable has them as values.
readHurdleOffsets <- function(matchedCall, callingEnv) {
  # an argument given as NULL, or as a name bound to it
  none <- list(list = FALSE, expr = NULL, values = FALSE, none = TRUE)
  read <- function(argument) {
    expr <- matchedCall[[argument]]
    if (is.null(expr)) {
      if (!argument %in% names(matchedCall)) {
        return(NULL)
      }
      return(none)
    }
    # offset.test = offset is the argument, through a wrapper's dots too
    if (
      argument == "offset.test" &&
        !is.null(matchedCall$offset) &&
        identical(
          recoverForwardedArgument(expr, callingEnv)$expr,
          quote(offset)
        )
    ) {
      return(list(list = FALSE, expr = quote(offset), values = FALSE))
    }
    values <- FALSE
    elements <- NULL
    if (is.call(expr) && identical(expr[[1L]], as.name("list"))) {
      elements <- as.list(expr)[-1L]
    } else if (is.list(expr) && !is.data.frame(expr)) {
      elements <- expr
      values <- TRUE
    } else if (is.symbol(expr)) {
      value <- tryCatch(eval(expr, callingEnv), error = function(e) FALSE)
      if (is.null(value)) {
        return(none)
      }
      if (is.list(value) && !is.data.frame(value)) {
        elements <- value
        values <- TRUE
      }
    }
    if (is.null(elements)) {
      return(list(list = FALSE, expr = expr, values = FALSE))
    }
    labels <- names(elements)
    if (
      length(elements) > 0L &&
        (is.null(labels) ||
          anyNA(labels) ||
          any(!labels %in% c("zero", "positive")) ||
          anyDuplicated(labels))
    ) {
      stop(
        "family = \"hurdle.lognormal\": '",
        argument,
        "' written as a list is named 'zero' and 'positive' (either may be ",
        "left out)",
        call. = FALSE
      )
    }
    result <- list(zero = NULL, positive = NULL)
    result[labels] <- elements
    list(list = TRUE, elements = result, values = values, given = labels)
  }
  list(offset = read("offset"), offset.test = read("offset.test"))
}

# The numbers an offset element states at the training rows, for the
# incomplete-row check; NULL where it cannot be read there.
evaluateHurdleOffset <- function(element, values, callingEnv) {
  value <- if (values) {
    element
  } else {
    tryCatch(eval(element, callingEnv), error = function(e) NULL)
  }
  if (is.numeric(value)) as.double(value) else NULL
}

# The rows the zero element's reading and the main reading both keep, and the
# zero element's offset there. The two read one set of rows under one subset, so
# each records what its na.action dropped by position in that set; a row either
# dropped is gone from both parts.
mergeZeroOffsetRows <- function(ingested, zeroData) {
  omitMain <- ingested@na.action
  omitZero <- zeroData@na.action
  total <- length(dataResponse(ingested)) + length(omitMain)
  keptMain <- setdiff(seq_len(total), as.integer(unclass(omitMain)))
  keptZero <- setdiff(seq_len(total), as.integer(unclass(omitZero)))
  keep <- intersect(keptMain, keptZero)
  offset <- dataOffset(zeroData)[match(keep, keptZero)]
  if (length(keep) < length(keptMain)) {
    index <- match(keep, keptMain)
    extra <- setdiff(keptMain, keep)
    extraNames <- dataRowNames(ingested, "train")[match(extra, keptMain)]
    dataResponse(ingested) <- dataResponse(ingested)[index]
    dataPredictors(ingested) <- selectDesignRows(
      dataPredictors(ingested),
      index
    )
    if (!is.null(dataWeights(ingested))) {
      dataWeights(ingested) <- dataWeights(ingested)[index]
    }
    if (!is.null(dataOffset(ingested))) {
      dataOffset(ingested) <- dataOffset(ingested)[index]
    }
    rowNames <- dataRowNames(ingested, "train")
    if (!is.null(rowNames)) {
      ingested <- setDataRowNames(ingested, "train", rowNames[index])
    }
    positions <- c(as.integer(unclass(omitMain)), extra)
    labels <- c(names(omitMain), extraNames)
    order <- order(positions)
    ingested@na.action <- structure(
      positions[order],
      names = if (length(labels) == length(positions)) labels[order],
      class = class(if (is.null(omitMain)) omitZero else omitMain)
    )
  }
  list(ingested = ingested, offset = offset)
}

# The zero part's offset at the test rows: the zero element of 'offset.test' if
# one is written, else the zero element of 'offset' read at the test rows, as an
# offset is for the part it enters (evaluated on the test rows, or refused
# asking for offset.test). offset.test = offset is the zero element as it is,
# and offset.test = NULL none.
zeroTestOffset <- function(
  zero,
  zeroSpec,
  offsets,
  test,
  ingested,
  callingEnv
) {
  testRows <- NROW(ingested@x.test)
  if (testRows == 0L) {
    return(NULL)
  }
  stated <- zeroSpec[["offset.test"]]
  # an element written as NULL is no test offset; one left out, the default
  if ("zero" %in% offsets$offset.test$given && is.null(stated[[1L]])) {
    return(NULL)
  }
  if (!is.null(stated) && !is.null(stated[[1L]])) {
    value <- if (offsets$offset.test$values) {
      stated[[1L]]
    } else {
      data <- if (is.data.frame(test) || is.list(test)) test else NULL
      evaluated <- evaluateOffsetExpression(stated[[1L]], data, callingEnv)
      if (inherits(evaluated, "error")) {
        stop(
          "'offset.test' cannot be evaluated: ",
          conditionMessage(evaluated),
          call. = FALSE
        )
      }
      evaluated
    }
  } else if (is.null(zero$offset) || isTRUE(offsets$offset.test$none)) {
    return(NULL)
  } else if (identical(offsets$offset.test$expr, quote(offset))) {
    value <- zero$offset
  } else {
    value <- evaluateOffsetArgument(zero$record, test)
    if (isFALSE(value)) {
      refuseOffsetElsewhere(
        zero$record,
        "test",
        "give offset.test = list(zero = , positive = ) for them",
        sameRows = sameTestRows,
        subject = "the zero part's 'offset'"
      )
    }
  }
  if (!is.numeric(value) || !(length(value) %in% c(1L, testRows))) {
    stop(
      "the zero part's 'offset.test' must be one number or one per test row (",
      testRows,
      ")",
      call. = FALSE
    )
  }
  if (anyNA(value)) {
    stop("'offset.test' contains missing values", call. = FALSE)
  }
  rep_len(as.double(value), testRows)
}

# The rows of a coded design, with the attributes its container carries (the
# terms, factor levels and variable types a formula fit's predict reads).
selectDesignRows <- function(x, rows) {
  if (inherits(x, "dbartsMixedMatrix")) {
    return(x[rows, , drop = FALSE])
  }
  selected <- x[rows, , drop = FALSE]
  for (name in setdiff(names(attributes(x)), c("dim", "dimnames"))) {
    attr(selected, name) <- attr(x, name)
  }
  selected
}

# A design as the matrix of codes the sampler's test channel reads.
designCodes <- function(x) {
  if (inherits(x, "dbartsMixedMatrix")) {
    return(as.matrix(x))
  }
  attributes(x) <- attributes(x)[intersect(
    names(attributes(x)),
    c("dim", "dimnames")
  )]
  x
}

# The positive part's test rows: the n training rows, which hold the zero rows
# it never trained on, then the test rows. Where the training fits are dropped
# only the test rows are kept.
stackedTestDesign <- function(ingested, trainingFits) {
  test <- ingested@x.test
  if (!trainingFits) {
    return(test)
  }
  training <- designCodes(dataPredictors(ingested))
  if (is.null(test)) training else rbind(training, test)
}

# The names of those rows, aligned with them.
stackedTestNames <- function(trainNames, testNames, n, m, trainingFits) {
  if (!trainingFits) {
    return(testNames)
  }
  if (m == 0L || (is.null(trainNames) && is.null(testNames))) {
    return(trainNames)
  }
  if (is.null(trainNames)) {
    trainNames <- as.character(seq_len(n))
  }
  if (is.null(testNames)) {
    testNames <- as.character(n + seq_len(m))
  }
  c(trainNames, testNames)
}

# The two parts' data objects, cut from the hurdle's. The zero part keeps every
# row and fits 1{y > 0}. The positive part keeps the positive rows and fits log
# y, and its test rows are the n rows of the design, the zero rows among them,
# which it never trained on. `zeroOffset` is the zero part's own offset, as
# ingestHurdleData returns it.
hurdlePartData <- function(
  ingested,
  split,
  zeroOffset = NULL,
  trainingFits = TRUE
) {
  rowNames <- dataRowNames(ingested, "train")
  zero <- ingested
  dataResponse(zero) <- split$z
  zero@na.action <- NULL
  # a plain offset enters the positive part: the zero part's terms, record and
  # offset leave it out, so nothing re-evaluates it on the probit latent
  zeroTerms <- predictorAttr(zero, "terms")
  if (!is.null(zeroTerms)) {
    zeroPredictors <- dataPredictors(zero)
    attr(zeroPredictors, "terms") <- dropOffsetTerms(zeroTerms)
    dataPredictors(zero) <- zeroPredictors
  }
  dataOffset(zero) <- zeroOffset$offset
  zero@offset.test <- zeroOffset$offset.test
  dataWritten(zero, "offset") <- zeroOffset$record
  positive <- ingested
  dataResponse(positive) <- split$logPositive
  dataPredictors(positive) <- selectDesignRows(
    dataPredictors(ingested),
    split$positive
  )
  positive@x.test <- stackedTestDesign(ingested, trainingFits)
  # the per-row inputs follow the rows, and the test rows are the n rows
  if (!is.null(dataActive(ingested))) {
    dataActive(positive) <- dataActive(ingested)[split$positive]
  }
  if (!is.null(dataWeights(ingested))) {
    dataWeights(positive) <- dataWeights(ingested)[split$positive]
  }
  if (!is.null(ingested@weights.test)) {
    positive@weights.test <- c(
      if (trainingFits) dataWeights(ingested),
      ingested@weights.test
    )
  }
  if (!is.null(dataOffset(ingested)) || !is.null(ingested@offset.test)) {
    training <- if (is.null(dataOffset(ingested))) {
      rep(0, NROW(dataPredictors(ingested)))
    } else {
      dataOffset(ingested)
    }
    test <- if (is.null(ingested@offset.test)) {
      rep(0, NROW(ingested@x.test))
    } else {
      ingested@offset.test
    }
    dataOffset(positive) <- training[split$positive]
    positive@offset.test <- if (trainingFits) c(training, test) else test
  }
  positive@na.action <- NULL
  positive <- setDataRowNames(
    positive,
    "train",
    if (!is.null(rowNames)) rowNames[split$positive]
  )
  testNames <- dataRowNames(ingested, "test")
  positive <- setDataRowNames(
    positive,
    "test",
    stackedTestNames(
      rowNames,
      testNames,
      NROW(dataPredictors(ingested)),
      NROW(ingested@x.test),
      trainingFits
    )
  )
  list(zero = zero, positive = positive)
}

# The arguments of `names` that are code, evaluated in `vocabulary` over
# `callingEnv` and handed on with what was written.
handOnVocabularyArguments <- function(
  matchedCall,
  names,
  vocabulary,
  callingEnv
) {
  isCode <- function(name) {
    expr <- matchedCall[[name]]
    is.call(expr) || isDotsReference(expr)
  }
  names <- Filter(isCode, names)
  values <- lapply(names, function(name) {
    evalInVocabulary(matchedCall[[name]], vocabulary, callingEnv)
  })
  names(values) <- names
  handOn(matchedCall, values, as.list(writtenCall(matchedCall)))
}

# A hurdle part's stored call with 'warm.start' the user's own expression,
# from the hurdle's matched call: a bartHurdle donor's part named by `$`, any
# other donor as written. A part that keeps no call, or a fit without a
# donor, is returned as built.
withDonorExpression <- function(part, matchedCall, warm.start, partName) {
  expression <- writtenCall(matchedCall)[["warm.start"]]
  if (is.null(warm.start) || !is.call(part[["call"]]) || is.null(expression)) {
    return(part)
  }
  if (inherits(warm.start, "bartHurdle")) {
    expression <- if (is.language(expression)) {
      call("$", expression, as.name(partName))
    } else {
      warm.start[[partName]]
    }
  }
  part$call["warm.start"] <- list(expression)
  part
}

# The hurdle.lognormal fit path, reached from the front door's family =
# "hurdle.lognormal" branch. Composed R-side from two ordinary single-forest
# fits - never a coupled engine model - so this simply calls the front door
# twice, once per component, at two independently derived seeds (a shared seed
# would correlate the two chains and bias the combined credible interval).
# The positive fit's 'test' is forced to the FULL training x so its
# in-sample fitted()/extract() carries E[y | y > 0, x] at the zero rows it
# never trained on. family is always explicit. The predictors and response, a
# formula or a data object are read once into one data object (ingestHurdleData),
# from which the two parts' data are cut by rows.
bart2Hurdle <- function(
  matchedCall,
  callingEnv,
  control,
  formula,
  data,
  seed,
  consolidated = list(),
  residPrior = NULL,
  na.action = dbarts::na.keepPredictors,
  subset,
  weights,
  warm.start = NULL
) {
  if (inherits(formula, "dgCMatrix")) {
    stop(
      "family = \"hurdle.lognormal\" does not take a sparse design matrix; ",
      "give a dense matrix or a data frame"
    )
  }
  if (
    !is.formula(formula) && !inherits(formula, "dbartsData") && missing(data)
  ) {
    stop(
      "family = \"hurdle.lognormal\" needs a response - ",
      "bart(x, y, family = \"hurdle.lognormal\")"
    )
  }

  # the prior arguments are read once, and both halves are handed what each
  # came to
  matchedCall <- handOnVocabularyArguments(
    matchedCall,
    c("k", "leaf.prior"),
    dbartsPriors,
    callingEnv
  )
  # one leaf prior reaches both halves, whose scales differ (the probit latent
  # and log y), so a named sd states neither; it would also fix the zero
  # part's drawn default k. Checked before either half is built.
  if (!is.null(matchedCall[["leaf.prior"]])) {
    hurdleLeafPrior <- evalInVocabulary(
      matchedCall[["leaf.prior"]],
      dbartsPriors,
      callingEnv
    )
    if (
      is(hurdleLeafPrior, "dbartsLeafPrior") &&
        !is.null(hurdleLeafPrior@prior.sd)
    ) {
      stop(
        "a hurdle fit passes one leaf prior to a probit zero part and a ",
        "log-scale positive part, so one 'sd' cannot state both; name 'k', ",
        "or fit the two parts separately"
      )
    }
  }

  # the arguments that hold rows are evaluated once, into one data object
  # that the na.action has settled, as a gaussian fit's are; the two parts
  # are then cut from it by rows, so both see the same rows, columns and
  # coding. A data object is taken whole, and an argument beside it is
  # ignored with the warning dbartsData gives. Its precision warning is held
  # until the response has passed the hurdle's own checks, which name the
  # problem with a constant response themselves
  ingestion <- holdingResponsePrecision(ingestHurdleData(
    matchedCall,
    callingEnv,
    formula,
    data,
    !missing(data),
    na.action,
    if (!missing(subset)) list(subset),
    if (!missing(weights)) list(weights)
  ))
  ingested <- ingestion$value$data
  omitted <- ingested@na.action

  # the combined mean is read from the training fits unless a test set gives
  # rows to read it at
  if (!control@keepTrainingFits && is.null(ingested@x.test)) {
    stop(
      "family = \"hurdle.lognormal\" requires keepTrainingFits = TRUE (the ",
      "default) unless a test set is given: the combined mean is built from ",
      "the two training fits"
    )
  }

  refuseHurdleWeights(dataWeights(ingested))
  refuseHurdleWeights(ingested@weights.test)
  split <- splitHurdleResponse(dataResponse(ingested))
  if (!is.null(ingestion$held)) {
    warning(ingestion$held)
  }
  refuseHurdlePositiveMissingness(dataPredictors(ingested), split$positive)
  parts <- hurdlePartData(
    ingested,
    split,
    ingestion$value$zero,
    control@keepTrainingFits
  )

  matchedCall <- handOnVocabularyArguments(
    matchedCall,
    "split.probs",
    splitProbsVocabulary(ncol(dataPredictors(ingested))),
    callingEnv
  )
  forestNames <- intersect(
    setdiff(names(FOREST_ARGUMENT_VOCABULARIES), "forests"),
    names(matchedCall)
  )
  matchedCall <- handOn(
    matchedCall,
    resolveForestArguments(matchedCall, callingEnv, forestNames),
    as.list(writtenCall(matchedCall))
  )

  # independent per-component seeds derived deterministically from the
  # user's seed (the per-chain seed derivation); politely
  # restore the caller's RNG stream afterward
  # an unseeded fit forwards NULL, the spelling of no seed
  seeds <- if (!is.na(seed)) {
    as.list(withFixedSeed(seed, sample.int(.Machine$integer.max, 2L)))
  } else {
    list(NULL, NULL)
  }

  # redirectCall forwards every bart2 formal the caller supplied, including
  # names this outer site already diagnosed against "hurdle.lognormal";
  # strip them before either component call runs, since each component
  # would otherwise re-diagnose them against its own forced family
  # (sigest/sigdf/sigquant/resid.prior a false "probit" diagnostic on the
  # zero call, since they are genuinely live on the positive half).
  # power/base/split.probs/leaf.prior are NOT stripped from either list: they
  # are live on both components, so they flow to both exactly as k does.
  # The family-only settings ride the family object, which each
  # component call replaces with its own, so nothing is left to strip.
  gatedOnZeroOnly <- c("sigest", "sigdf", "sigquant", "resid.prior")

  # the retired shorthands were cleared from the matched call before anything
  # was forwarded; each component takes them back under the spelling the
  # caller wrote, so both halves are the fit the old spelling asked for
  restoreConsolidated <- function(componentCall) {
    restored <- intersect(names(consolidated), consolidatedPriorScalars)
    componentCall[restored] <- consolidated[restored]
    componentCall
  }

  zeroCall <- restoreConsolidated(redirectCall(
    matchedCall,
    dbarts::bart,
    callFormals = formals(dbarts::bart)
  ))
  zeroCall[gatedOnZeroOnly] <- NULL
  zeroCall[hurdleIngestedArguments] <- NULL
  zeroCall$formula <- parts$zero
  zeroCall$family <- "probit"
  # both parts read the 0/1 weights as membership, the hurdle's one reading
  zeroCall$weights.type <- "frequency"
  zeroCall["seed"] <- list(seeds[[1L]])
  zeroCall$keepTrees <- control@keepTrees
  # a hurdle donor gives each part its own part, and any other donor seeds
  # both; each part is built reading its donor by name, from an environment
  # that binds it once, and its stored call then names the user's own
  # expression, with the part appended for a hurdle donor
  donors <- if (inherits(warm.start, "bartHurdle")) {
    warm.start[c("zero", "positive")]
  } else {
    list(zero = warm.start, positive = warm.start)
  }
  partEnvironment <- function(donor) {
    if (is.null(donor)) {
      return(callingEnv)
    }
    env <- new.env(parent = callingEnv)
    env$warm.start <- donor
    env
  }
  if (!is.null(warm.start)) {
    zeroCall$warm.start <- quote(warm.start)
  }
  zero <- withDonorExpression(
    eval(zeroCall, partEnvironment(donors$zero)),
    matchedCall,
    warm.start,
    "zero"
  )

  positiveCall <- restoreConsolidated(redirectCall(
    matchedCall,
    dbarts::bart,
    callFormals = formals(dbarts::bart)
  ))
  positiveCall[hurdleIngestedArguments] <- NULL
  positiveCall$formula <- parts$positive
  # the residual prior is live on this half alone, and it has one home, so it
  # reaches the component on the family object rather than through a retired
  # spelling restored beside it - which the component would refuse as a
  # residual prior written twice
  positiveCall[c("resid.prior", "sigdf", "sigquant")] <- NULL
  positiveCall$family <- if (is.null(residPrior)) {
    "gaussian"
  } else {
    gaussian(sigma = residPrior)
  }
  positiveCall$weights.type <- "frequency"
  positiveCall["seed"] <- list(seeds[[2L]])
  positiveCall$keepTrees <- control@keepTrees
  # the thread-budget warning is once per session, and the zero component
  # already raised it and the not-used warning for the same arguments
  if (!is.null(warm.start)) {
    positiveCall$warm.start <- quote(warm.start)
  }
  positive <- withDonorExpression(
    withCallingHandlers(
      eval(positiveCall, partEnvironment(donors$positive)),
      warning = function(w) {
        if (
          isExcessThreadsWarning(w) ||
            inherits(w, "dbartsControlNotUsedWarning")
        ) {
          invokeRestart("muffleWarning")
        }
      }
    ),
    matchedCall,
    warm.start,
    "positive"
  )

  result <- list(
    call = storedFitCall(control@call),
    family = "hurdle.lognormal",
    # both components come from the same matchedCall, so they share n.chains
    n.chains = zero$n.chains,
    # the original non-negative response over all n, so residuals() can take
    # y - E[y | x] on the natural scale (neither component stores it: the
    # zero fit keeps the 1{y > 0} indicator, the positive fit log(y[S]))
    y = as.double(dataResponse(ingested)),
    zero = zero,
    positive = positive
  )
  # the weights a predictive draw and the log-likelihood read: a 0 row is out of
  # both parts
  result$weights <- dataWeights(ingested)
  # the positive part's offset at every training row, which its own sampler,
  # holding the positive rows alone, does not keep
  result$offset <- dataOffset(ingested)
  result$weights.test <- ingested@weights.test
  result$row.names.train <- zero[["row.names.train"]]
  result$row.names.test <- zero[["row.names.test"]]
  # the rows this hurdle fit as a whole dropped were dropped above, before
  # either component saw them; the positive component's own na.action is
  # over its y > 0 subset alone, a different domain that residuals()/fitted()
  # padding here must not use
  if (!is.null(omitted)) {
    result$na.action <- omitted
  }
  # a fit kept without its call carries none, as a bart fit does
  result <- dropAbsentCall(result)
  class(result) <- "bartHurdle"
  result
}

# sample = "test" reads the test subjects' draws a fit stored; a fit that
# carries none, because no test set rode the call or because keepFits = FALSE
# dropped the channel, is refused naming both
refuseWithoutTestSubjects <- function(object) {
  if (!is.null(object[["yhat.test"]])) {
    return(invisible(NULL))
  }
  # newdata replays the trees, which a fit kept without them lacks
  instead <- if (is.null(object[["fit"]])) {
    paste0(
      "refit with a test set, or with ",
      bartKeepTreesArgument(object),
      " = TRUE to give the subjects as 'newdata'"
    )
  } else {
    "give the subjects as 'newdata' instead"
  }
  stop(
    "survivalProbabilities(sample = \"test\") reads the test subjects' stored ",
    "draws, and this fit has none: either no test set rode the fit call (",
    instead,
    "), or the fit was run with 'keepFits' == FALSE (set automatically when ",
    "'callback' is supplied, unless overridden), which drops the channel ",
    "even when a test set exists",
    call. = FALSE
  )
}

# S(t | x) draws from an AFT linear predictor and its residual scale, in the
# uncombined convention (chains x samples x observations) where the scale
# draws align with the fit draws unambiguously - the loglik channel's
# approach. The caller supplies the linear predictor and combines the chain
# margin at the end.
#
# 'sigma' is one scalar per draw for a homoscedastic fit and one value per draw
# AND observation for a heteroscedastic one, laid out as the linear predictor
# is; the first recycles across the observation margin, the second pairs with
# it element for element, and both are the same as.vector() enumeration.
survivalProbabilitiesFromDraws <- function(
  linearPredictor,
  sigma,
  times,
  n.chains,
  combineChains
) {
  if (is.null(dim(sigma))) {
    sigma <- uncombineChains(as.vector(sigma), n.chains)
  }

  lpDims <- dim(linearPredictor)
  drawDims <- lpDims[-length(lpDims)]
  numObservations <- lpDims[length(lpDims)]
  numTimes <- length(times)
  numDraws <- prod(drawDims)
  if (!length(sigma) %in% c(numDraws, numDraws * numObservations)) {
    stop("the fit's draw count does not match its residual scale draws")
  }

  result <- array(0, c(drawDims, numTimes, numObservations))
  # in column-major order the draw margins vary fastest, so a scalar-per-draw
  # scale recycles across observations exactly as pointwiseLogLikelihood's does
  scale <- as.vector(sigma)
  if (length(drawDims) == 1L) {
    for (j in seq_len(numTimes)) {
      result[, j, ] <- pnorm(
        (log(times[j]) - linearPredictor) / scale,
        lower.tail = FALSE
      )
    }
  } else {
    for (j in seq_len(numTimes)) {
      result[,, j, ] <- pnorm(
        (log(times[j]) - as.vector(linearPredictor)) / scale,
        lower.tail = FALSE
      )
    }
  }

  if (combineChains && length(drawDims) > 1L) {
    # merge the chain and sample margins as combineChains() does, samples
    # varying fastest within each chain
    result <- aperm(result, c(2L, 1L, 3L, 4L))
    dim(result) <- c(prod(drawDims), numTimes, numObservations)
  }
  nameObservationMargin(result, dimnames(linearPredictor)[[length(lpDims)]])
}

# The survival probabilities of the fit's own subjects, computed for every
# subject, with the subjects na.action did not keep (trainingRowsAnswered) cut
# or set to NA on the last margin, as padPredictedRows does for newdata's.
answerSurvivalSubjects <- function(result, rows) {
  if (is.null(rows)) {
    return(result)
  }
  d <- dim(result)
  rows$names <- dimnames(result)[[length(d)]]
  indices <- rep(list(quote(expr = )), length(d))
  indices[[length(d)]] <- which(rows$keep)
  padPredictedRows(
    do.call(`[`, c(list(result), indices, list(drop = FALSE))),
    rows
  )
}

# Survival-probability draws from a discrete-time hazard fit. The fit is an
# ordinary binary fit on the person-period-expanded rows, so the
# per-(subject, period) hazards are
# h(k | x) = g(f(x, k) + o) through the fit's link (probit/logistic), with o
# the subject's offset at every period - the fit's own on its training rows,
# and on 'newdata' the fit's offset argument and offset() terms evaluated
# there plus the 'offset' given for them - and
# S(t | x) = prod_{k : periods[k] <= t} (1 - h(k | x)). A subject that rode
# 'test' at fit time (dbarts()'s own hazard test acceptance, person-period-
# expanded on the SAME training grid) has its hazards already stored, read
# straight off the packaged fit, no trees and no re-expansion, when asked for
# by sample = "test". The training subjects and every OTHER 'newdata' still
# ALWAYS re-expand and predict - the training design is
# ragged (subject i has only its at-risk rows), so a stored per-subject fit
# cannot supply hazards past its own event/censoring period - and therefore
# requires keepTrees, where aft's training path never does. Requested `times`
# are horizons (default: the grid periods); S cumulates (1 - h) through each.
# Returns draws per the package's three-tier convention, the shape aft's
# method uses (draws x times x observations, a chain margin under
# combineChains = FALSE).
hazardSurvivalProbabilities <- function(
  object,
  times,
  newdata,
  offset,
  combineChains,
  na.action = na.keepPredictors,
  sample = "train",
  bases = NULL
) {
  periods <- object$periods
  K <- length(periods)
  if (is.null(times)) {
    times <- periods
  }
  times <- as.double(times)
  if (length(times) == 0L || any(!is.finite(times)) || any(times <= 0)) {
    stop("'times' must be finite and positive")
  }

  rows <- NULL
  # the fit's own subjects whose offset has a missing value, answered by
  # na.action (trainingRowsAnswered); NULL where none is
  subjects <- NULL
  usesStoredTest <- identical(sample, "test")
  if (usesStoredTest) {
    refuseWithoutTestSubjects(object)
    if (!is.null(bases)) {
      # a fit with test rows has one forest, which takes none
      refuseBasesWithoutBlend(object)
    }
    # extract() on the packaged fit: its sample = "test" arm reads
    # object$yhat.test directly and applies the same probability transform
    # predict(type = "ev") does
    haz <- extract(object, type = "ev", sample = "test", combineChains = FALSE)
    n <- dim(haz)[length(dim(haz))] %/% K
    if (!is.null(offset)) {
      # an offset given with no newdata replaces each subject's own at every
      # period (dec-B340), off the stored latent draws and so with no trees:
      # the subject's own comes off, the new one goes on, then the link
      if (!length(offset) %in% c(1L, n)) {
        stop(
          "'offset' must be one number or one per test subject (",
          n,
          ")",
          call. = FALSE
        )
      }
      subjects <- trainingRowsAnswered(n, na.action, offset, NULL)
      offset <- fillMissingChannel(offset, 0)
      latent <- extract(
        object,
        type = "bart",
        sample = "test",
        combineChains = FALSE
      )
      old <- object[["offset.test"]]
      shift <- rep(rep_len(as.double(offset), n), times = K) -
        if (is.null(old)) 0 else rep_len(old, n * K)
      haz <- probabilityFromLatents(shiftObservations(latent, shift), object)
    }
    # the test rows are period-major, so the first n are the subjects, whose
    # make.unique names are their own
    subjectNames <- object[["row.names.test"]][seq_len(n)]
  } else {
    # a sampler kept without its trees holds only its current ones, one draw
    if (is.null(object[["fit"]]) || !object$fit$control@keepTrees) {
      stop(
        "survivalProbabilities on a discrete-time hazard fit requires the ",
        "trees; refit with keepTrees = TRUE",
        if (is.null(newdata) && !is.null(object[["yhat.test"]])) {
          paste0(
            ", or, for the test subjects the fit stored, which need none, ",
            "give sample = \"test\""
          )
        }
      )
    }
    periodCol <- ncol(dataPredictors(object$fit$data))
    if (is.null(newdata)) {
      # reconstruct the per-subject covariates from the coded expanded
      # design: every subject is at risk in period 1, so the period-1 rows
      # are the subjects in order, their covariate columns the (coded)
      # per-subject x
      # (a container stays columnar; the period column is overwritten)
      fitX <- dataPredictors(object$fit$data)
      firstPeriod <- as.vector(fitX[, periodCol]) == 1L
      subject <- hazardRowSubset(fitX, which(firstPeriod))
      n <- nrow(subject)
      # a subject's period-1 row carries its own name under make.unique
      subjectNames <- object[["row.names.train"]][firstPeriod]
      bigX <- hazardRowSubset(subject, rep(seq_len(n), times = K))
      # a several-forest fit's bases are per subject, its own the ones its
      # period-1 rows carry
      subjectBases <- hazardSubjectBases(
        object,
        bases,
        NULL,
        n,
        which(firstPeriod)
      )
      # each subject's own offset, the one its period-1 row carries, at every
      # period
      trainOffset <- dataOffset(object$fit$data)
      bigOffset <- if (length(trainOffset) > 1L) {
        rep(trainOffset[firstPeriod], times = K)
      } else {
        trainOffset
      }
      # an offset given with no newdata replaces each subject's own at every
      # period (dec-B340); the hazards of a subject past its event period are
      # not stored, so this arm replays the trees as it always has
      if (!is.null(offset)) {
        if (!length(offset) %in% c(1L, n)) {
          stop(
            "'offset' must be one number or one per training subject (",
            n,
            ")",
            call. = FALSE
          )
        }
        subjects <- trainingRowsAnswered(n, na.action, offset, NULL)
        offset <- fillMissingChannel(offset, 0)
        bigOffset <- rep(rep_len(as.double(offset), n), times = K)
      }
      periodValues <- as.double(rep(seq_len(K), each = n))
      if (inherits(bigX, "dbartsMixedMatrix")) {
        bigX$dense[[bigX$map[periodCol]]] <- periodValues
      } else {
        bigX[, periodCol] <- periodValues
      }
    } else if (is.data.frame(newdata)) {
      offset <- predictTermOffset(
        object$fit$data,
        newdata,
        offset,
        "survivalProbabilities"
      )
      n <- nrow(newdata)
      subjectNames <- rownames(newdata)
      bigX <- newdata[rep(seq_len(n), times = K), , drop = FALSE]
      bigX[["period"]] <- rep(seq_len(K), each = n)
    } else {
      offset <- predictTermOffset(
        object$fit$data,
        newdata,
        offset,
        "survivalProbabilities"
      )
      subjectNames <- observationRowNames(newdata)
      newdata <- as.matrix(newdata)
      n <- nrow(newdata)
      bigX <- appendHazardPeriodColumn(
        newdata[rep(seq_len(n), times = K), , drop = FALSE],
        rep(seq_len(K), each = n)
      )
    }

    if (is.null(newdata)) {
      # hazards through the correct link (type = "ev" keys on $family, the
      # binary token); predict codes bigX to the training columns and
      # replays the trees
      # read through the coded rows directly: bigX is the coded design, on
      # which a formula's offset() term cannot be evaluated, so the fit's
      # stored offset is replayed instead
      haz <- hazardHazards(
        object,
        validateXTest(bigX, fitX, refuseMissing = FALSE),
        bigOffset,
        subjectBases,
        n,
        K
      )
    } else {
      subjectBases <- hazardSubjectBases(object, bases, newdata, n)
      rows <- hazardPredictRows(
        object,
        bigX,
        n,
        K,
        subjectNames,
        na.action,
        offset
      )
      offset <- subsetPredictInput(offset, rows, "offset")
      subjectBases <- subsetPredictBases(
        subjectBases,
        rows,
        lapply(fitForestBases(object), cutBasisRows, rows = 1L)
      )
      n <- rows$numPredicted
      haz <- hazardHazards(
        object,
        rows$x,
        # per subject, period-major as the rows are
        if (length(offset) > 1L) rep(offset, times = K) else offset,
        subjectBases,
        n,
        K
      )
    }
  }
  drawDims <- dim(haz)[-length(dim(haz))]
  D <- prod(drawDims)
  numTimes <- length(times)

  # split the (n * K) obs margin into (n fast, K slow) - the period-major order
  # bigX was built in - and cumulate (1 - h) across the period margin
  surv <- 1 - haz
  dim(surv) <- c(D, n, K)
  if (K >= 2L) {
    for (k in 2:K) {
      surv[,, k] <- surv[,, k - 1L] * surv[,, k]
    }
  }
  out <- array(0, c(D, numTimes, n))
  for (j in seq_len(numTimes)) {
    m <- sum(periods <= times[j])
    out[, j, ] <- if (m == 0L) 1 else surv[,, m]
  }

  dim(out) <- c(drawDims, numTimes, n)
  if (combineChains && length(drawDims) > 1L) {
    # merge the chain and sample margins as combineChains() does, samples
    # fastest within each chain (aft's survivalProbabilitiesFromDraws move)
    out <- aperm(out, c(2L, 1L, 3L, 4L))
    dim(out) <- c(D, numTimes, n)
  }
  if (is.null(rows)) {
    return(answerSurvivalSubjects(
      nameObservationMargin(out, subjectNames),
      subjects
    ))
  }
  padPredictedRows(nameObservationMargin(out, rows$keptNames), rows)
}

# The per-(subject, period) hazard draws at n subjects' coded person-period
# rows (period-major), uncombined with the chain margin a one-chain fit keeps.
# A single-forest fit replays its trees at the rows; a several-forest fit has
# no combined test surface in the engine, so the forests replay separately and
# recombine with the fit's glue at the bases of the subjects, repeated over
# their periods as the offset is (predictBlend, which predict runs).
hazardHazards <- function(object, x, offset, subjectBases, n, K) {
  n.threads <- object$fit$control@n.threads
  if (!fitIsCoupled(object)) {
    haz <- codedRowDraws(object, x, "ev", n.threads, NULL, offset)
    return(if (fitNChains(object) == 1L) addChainDimension(haz) else haz)
  }
  expand <- rep(seq_len(n), times = K)
  predictBlend(
    object,
    x,
    offset,
    NULL,
    "ev",
    FALSE,
    NULL,
    unname(lapply(subjectBases, cutBasisRows, rows = expand)),
    n.threads
  )
}

# The bases of the subjects a hazard fit with several forests is asked for, one
# value per subject: 'bases' as given, or a forest() term's formula read at the
# subjects ('newdata'), or at no newdata the ones the fit's period-1 rows carry
# ('trainingRows'). NULL where the fit has one forest, which takes none.
hazardSubjectBases <- function(
  object,
  bases,
  newdata,
  n,
  trainingRows = NULL
) {
  if (!is.null(bases)) {
    refuseBasesWithoutBlend(object)
  }
  if (!fitIsCoupled(object)) {
    return(NULL)
  }
  if (!is.null(trainingRows) && is.null(bases)) {
    return(lapply(
      fitForestBases(object),
      function(entry) cutBasisRows(storedBasisBlock(entry), trainingRows)
    ))
  }
  resolveForestBases(
    object,
    bases,
    newdata,
    n,
    rows = if (is.null(newdata)) "the training subjects" else "'newdata'",
    where = if (is.null(newdata)) {
      "the training subjects"
    } else {
      "the new subjects"
    },
    training = is.null(newdata)
  )
}

# The rows of a discrete-time hazard 'newdata' to predict, resolved under
# 'na.action' at the subject level, before expansion: the n subjects are the
# first n rows of the period-major expanded design, and each subject keeps or
# loses all K of its rows; a missing per-subject offset marks its subject
# incomplete, as preparePredictRows's channels do. When no subject survives,
# the first training subject stands in, at every period, as
# preparePredictRows's placeholder does.
hazardPredictRows <- function(
  object,
  bigX,
  n,
  K,
  subjectNames,
  na.action,
  offset = NULL
) {
  x.train <- dataPredictors(object$fit$data)
  coded <- validateXTest(bigX, x.train, refuseMissing = FALSE)
  extra <- list()
  incomplete <- predictChannelIncomplete(offset, n, "offset")
  if (!is.null(incomplete)) {
    extra$offset <- incomplete
  }
  resolved <- resolvePredictRows(
    resolvePredictNaAction(na.action),
    coded[seq_len(n), , drop = FALSE],
    x.train,
    extra,
    dataMissingSeen(object$fit$data)
  )
  if (is.null(resolved)) {
    return(list(x = coded, numPredicted = n, keptNames = subjectNames))
  }
  rows <- keptRowsRecord(resolved, subjectNames)
  rows$numPredicted <- sum(rows$keep)
  if (rows$placeholder) {
    # training rows are subject-major, so row 1 is the first subject's first
    # period
    first <- as.matrix(x.train[rep(1L, K), , drop = FALSE])
    first[, ncol(first)] <- seq_len(K)
    rows$x <- suppressTestMatchWarnings(validateXTest(
      first,
      x.train,
      refuseMissing = FALSE
    ))
    rows$numPredicted <- 1L
  } else {
    rows$x <- coded[rep(rows$keep, times = K), , drop = FALSE]
  }
  rows
}

# Survival-probability draws from an AFT fit. Under the log-normal model
# log T = f(x) + s(x) eps, S(t | x) =
# 1 - Phi((log t - f(x)) / s(x)), evaluated at every posterior draw of f
# and of the residual scale - the scalar sigma homoscedastically, the variance
# surface s(x) under a variance forest, where the scale is per draw AND per
# observation. Returns draws per the package's three-tier convention
# (extract = draws, fitted = mean, ci.level = interval): users take means
# and quantiles over the draw margin themselves. newdata predicts out of
# sample (requires a fit kept with keepTrees); NULL uses the training fits.
#
# A discrete-time hazard fit carries the $periods marker (never $family, which
# reads the binary link token); it takes the hazard branch above instead.
survivalProbabilities.bart <- function(
  object,
  times,
  newdata = NULL,
  offset = NULL,
  combineChains = TRUE,
  na.action = dbarts::na.keepPredictors,
  sample = c("train", "test"),
  bases = NULL,
  ...
) {
  combineChains <- checkCombineChains(combineChains)
  refuseUnusedGenericArgs(
    list(...),
    "survivalProbabilities",
    "bart",
    foreignArgsFor(
      survivalProbabilitiesForeignReasons,
      names(formals(survivalProbabilities.bart))
    )
  )
  refuseNonNumericOffset(offset)
  sampleGiven <- !missing(sample)
  sample <- validateSample(
    sample,
    eval(formals(survivalProbabilities.bart)$sample)
  )
  # no newdata is always the training subjects; the test subjects a fit
  # stored are asked for by sample = "test", which is no newdata's to name.
  # Either value named beside newdata is refused: sample picks among the fit's
  # own subjects, and newdata gives other ones
  if (!is.null(newdata) && sampleGiven) {
    stop(
      "'sample' picks the fit's own subjects, the training ones or with ",
      "sample = \"test\" the stored test ones, and 'newdata' gives other ",
      "subjects; give one or the other",
      call. = FALSE
    )
  }
  # with no newdata an offset replaces the fit's own at the subjects asked
  # for, read off the stored draws (dec-B340)
  if (fitIsHazard(object)) {
    return(hazardSurvivalProbabilities(
      object,
      if (missing(times)) NULL else times,
      newdata,
      offset,
      combineChains,
      na.action,
      sample,
      bases
    ))
  }
  if (!identical(fitEngineFamily(object), "aft")) {
    stop("survivalProbabilities requires an aft (survival) fit")
  }
  times <- as.double(times)
  if (length(times) == 0L || any(!is.finite(times)) || any(times <= 0)) {
    stop("'times' must be finite and positive")
  }
  # an aft fit has one forest, which takes no bases
  if (!is.null(bases)) {
    refuseBasesWithoutBlend(object)
  }

  n.chains <- if (!is.null(object[["fit"]])) {
    object$fit$control@n.chains
  } else {
    object$n.chains
  }

  # a missing value in an offset given for the fit's own subjects is its
  # subject's na.action to answer, as it is at newdata and as predict answers
  # the training rows' (dec-B482): the subject is computed at a stand-in and
  # cut or set to NA after
  subjects <- NULL
  if (sample == "test") {
    refuseWithoutTestSubjects(object)
  }
  if (is.null(newdata) && !is.null(offset)) {
    numSubjects <- if (sample == "test") {
      dim(object$yhat.test)[length(dim(object$yhat.test))]
    } else {
      numTrainingRows(object)
    }
    subjects <- trainingRowsAnswered(numSubjects, na.action, offset, NULL)
    if (!is.null(subjects)) {
      offset <- fillMissingChannel(offset, 0)
    }
  }
  linearPredictor <- if (sample == "test") {
    extract(
      if (is.null(offset)) {
        object
      } else {
        withTestOffset(object, offset, complete = FALSE)
      },
      type = "bart",
      sample = "test",
      combineChains = FALSE
    )
  } else if (is.null(newdata)) {
    extract(
      if (is.null(offset)) {
        object
      } else {
        withTrainingOffset(object, offset, complete = FALSE)
      },
      type = "bart",
      sample = "train",
      combineChains = FALSE
    )
  } else {
    # without them predict gives the current trees' one evaluation, which has
    # no draws to pair with the scale's
    if (!is.null(object[["fit"]]) && !object$fit$control@keepTrees) {
      refuseWithoutTrees("survivalProbabilities at 'newdata'")
    }
    # predict forms the offset at 'newdata'; asked here first only so that a
    # fit offset it cannot evaluate there is refused in this function's name
    if (is.null(offset) && !is.null(object[["fit"]])) {
      predictTermOffset(object$fit$data, newdata, NULL, "survivalProbabilities")
    }
    predict(
      object,
      newdata,
      type = "bart",
      offset = offset,
      combineChains = FALSE,
      na.action = na.action
    )
  }

  # The scale the normal tail divides by. A homoscedastic fit's is the stored
  # per-draw sigma at any rows; a heteroscedastic fit's is the surface, which
  # the training rows read off s.train and 'newdata' off the replay predict
  # parks on its result.
  # A heteroscedastic fit carries no sigma at all, so one whose s.train
  # keepFits dropped has no scale at its training rows either.
  heteroscedastic <- fitIsHeteroscedastic(object) ||
    !is.null(object[["s.train"]])
  scale <- if (!heteroscedastic) {
    if (is.null(object[["sigma"]])) {
      # a held sigma is stored in fit$fixed alone (dec-B376)
      dims <- dim(linearPredictor)
      rep(object[["fixed"]][["sigma"]], prod(dims[-length(dims)]))
    } else {
      object[["sigma"]]
    }
  } else if (is.null(newdata)) {
    stored <- if (sample == "test") "s.test" else "s.train"
    if (is.null(object[[stored]])) {
      stop(
        "survival probabilities need this heteroscedastic fit's '",
        stored,
        "' draws, which 'keepFits = FALSE' dropped (automatically, when a ",
        "'callback' was supplied, unless overridden); refit with ",
        "'keepFits = TRUE'"
      )
    }
    heteroscedasticScale(object[[stored]], n.chains)
  } else {
    heteroscedasticScale(attr(linearPredictor, "s"), n.chains)
  }

  answerSurvivalSubjects(
    survivalProbabilitiesFromDraws(
      linearPredictor,
      scale,
      times,
      n.chains,
      combineChains
    ),
    subjects
  )
}

# The BayesTree-style door is a strict compatibility mode: 0.9-34's argument
# list, 0.9-34's defaults, no families beyond the numeric/binary pair the
# response itself declares. A factor response of three or more levels was
# fit as its integer level codes there, which is a model no one asks for on
# purpose, so it is refused here naming both remedies - the modern door's
# multinomial fit (an ordered factor is ordinal instead), or the explicit
# coding that reproduces the old numbers.
refuseLegacyFactorResponse <- function(ordered = FALSE) {
  stop(
    "'bartBT' does not fit a factor response with three or more levels; ",
    "dbarts 0.9-x fit its integer level codes as numbers. Use ",
    if (ordered) {
      "bart(x, y, family = \"ordinal\") for an ordinal fit"
    } else {
      "bart(x, y, family = \"multinomial\") for a multinomial fit"
    },
    ", or pass as.integer(y) - 1L to keep the old numeric behavior",
    call. = FALSE
  )
}

# BayesTree's tree-move mixture, which 0.9-34 resolved proposalprobs = NULL
# to. 1.0-0's shipped default gives swap's share to birth/death; this door
# keeps the old one.
bayesTreeProposalProbs <- c(
  birth_death = 0.5,
  swap = 0.1,
  change = 0.4,
  birth = 0.5
)

bartBT <- function(
  x.train,
  y.train,
  x.test = matrix(0.0, 0L, 0L),
  sigest = NA_real_,
  sigdf = 3.0,
  sigquant = 0.90,
  k = 2.0,
  power = 2.0,
  base = 0.95,
  splitprobs = 1 / numvars,
  binaryOffset = 0.0,
  weights = NULL,
  ntree = 200L,
  ndpost = 1000L,
  nskip = 100L,
  printevery = 100L,
  keepevery = 1L,
  keeptrainfits = TRUE,
  usequants = FALSE,
  numcut = 100L,
  printcutoffs = 0L,
  verbose = TRUE,
  nchain = 1L,
  nthread = 1L,
  combinechains = TRUE,
  keeptrees = FALSE,
  keepcall = TRUE,
  sampleronly = FALSE,
  seed = NULL,
  proposalprobs = NULL,
  keepsampler = keeptrees
) {
  if (!missing(x.train)) {
    refuseObjectSavedBy09x(x.train)
  }
  # a NULL where the default is not NULL is refused by name
  refuseNullArguments(ntree, numcut, usequants, power, base)
  # 'k' is read in the prior vocabulary, so it is judged without forcing it:
  # evaluated once there, and the value goes on in place of the call
  kRead <- evaluateWrittenNull(match.call(), "k", parent.frame())
  if (length(kRead$null) > 0L) {
    refuseNullArgument(NULL, "k")
  }
  kCall <- withEvaluated(match.call(), kRead)
  # a count-matrix data object declares the multinomial model, which this
  # frozen BayesTree shim reports none of: its packaging is one location per
  # observation, so a K-location fit would be reshaped and returned without a
  # word. The dbartsData passthrough is the only route one can arrive by
  refuseCountsCarryingData(x.train, "bartBT()")
  refuseResponseFreeFormula(x.train, "bartBT()")
  refuseForestTerm(x.train, "bartBT")
  sigest <- forwardedSigest(sigest, "bartBT")

  # coerce eagerly, naming the argument as the caller typed it - dbartsControl
  # re-coerces its own (already-integer) inputs and would otherwise blame its
  # internal slot names (n.burn/n.trees/...) for a bad ntree/nskip/... value
  ntree <- coerceOrError(ntree, "integer")
  nskip <- coerceOrError(nskip, "integer")
  nchain <- coerceOrError(nchain, "integer")
  nthread <- coerceOrError(nthread, "integer")
  if (length(nthread) == 1L && is.na(nthread)) {
    stop(
      "'nthread' must be a positive integer, not NA; leave it out to take ",
      "the default",
      call. = FALSE
    )
  }
  keepevery <- coerceOrError(keepevery, "integer")
  printevery <- coerceOrError(printevery, "integer")
  printcutoffs <- coerceOrError(printcutoffs, "integer")
  numcut <- coerceOrError(numcut, "integer")
  ndpost <- coerceOrError(ndpost, "integer")
  seed <- resolveSeedArg(seed, "bartBT")
  # named as this door's own, ahead of what dbarts() would say of them
  verbose <- checkFlag(verbose, "verbose")
  keeptrainfits <- checkFlag(keeptrainfits, "keeptrainfits")
  usequants <- checkFlag(usequants, "usequants")
  combinechains <- checkFlag(combinechains, "combinechains")
  keeptrees <- checkFlag(keeptrees, "keeptrees")
  keepcall <- checkFlag(keepcall, "keepcall")
  sampleronly <- checkFlag(sampleronly, "sampleronly")
  keepsampler <- checkFlag(keepsampler, "keepsampler")
  if (!is.numeric(binaryOffset)) {
    stop("'binaryOffset' must be numeric", call. = FALSE)
  }
  if (
    !inherits(x.train, "dbartsData") &&
      length(binaryOffset) > 1L &&
      NROW(x.test) > 0L
  ) {
    stop(
      "'binaryOffset' has no values for the rows of 'x.test', and bartBT has ",
      "no argument for them; use bart(), with 'offset' for the training rows ",
      "and 'offset.test' for the test rows",
      call. = FALSE
    )
  }
  matrixRoute <- !is.formula(x.train) && !inherits(x.train, "dbartsData")
  if (
    matrixRoute &&
      !missing(y.train) &&
      length(binaryOffset) %not_in% c(1L, NROW(y.train))
  ) {
    stop(
      "'binaryOffset' must be one value or one per row of 'y.train'",
      call. = FALSE
    )
  }
  if (
    matrixRoute &&
      !is.null(dim(x.train)) &&
      !is.null(dim(x.test)) &&
      !is.data.frame(x.test) &&
      NROW(x.test) > 0L &&
      NCOL(x.test) != NCOL(x.train)
  ) {
    # a data frame is read by name, as predict reads one, and is refused
    # further on when a column is missing
    stop("'x.test' must have as many columns as 'x.train'", call. = FALSE)
  }

  # named ahead of dbartsControl(), whose own validity would otherwise
  # blame n.thin/n.burn - its slot names, not the formals these came in as
  if (isTRUE(keepevery <= 0L)) {
    stop("'keepevery' must be a positive integer")
  }
  if (isTRUE(nskip < 0L)) {
    stop("'nskip' must be a non-negative integer")
  }

  # the matrix interface names the response directly; a formula response
  # reaches the same refusal through the backstop below, after dbarts() has
  # resolved it
  if (
    !is.formula(x.train) &&
      !missing(y.train) &&
      is.factor(y.train) &&
      nlevels(y.train) >= 3L
  ) {
    refuseLegacyFactorResponse(is.ordered(y.train))
  }
  # a matrix response is per-category counts or a (time, status) pair, which
  # bart() fits; this door takes a single column
  if (
    !is.formula(x.train) &&
      !missing(y.train) &&
      is.matrix(y.train) &&
      ncol(y.train) > 1L &&
      !inherits(y.train, "Surv")
  ) {
    restateMatrixResponseError(list(y = y.train), "bartBT()", "auto")
  }

  # NULL, or a vector naming none of the three BayesTree moves, is BayesTree's
  # mixture, as in 0.9-34; anything else, and a positive perturb or
  # rule_gibbs share, resolves as dbartsControl() resolves it
  structuralNames <- c("birth_death", "swap", "change")
  if (
    !any(structuralNames %in% names(proposalprobs)) &&
      !any(proposalprobs[zeroDefaultProposalNames] > 0, na.rm = TRUE)
  ) {
    proposalprobs <- c(
      bayesTreeProposalProbs[structuralNames],
      proposalprobs
    )
  }

  control <- dbartsControl(
    keepTrainingFits = as.logical(keeptrainfits),
    keepTrees = FALSE,
    n.burn = nskip,
    n.chains = nchain,
    n.threads = nthread,
    n.thin = keepevery,
    printEvery = printevery,
    printCutoffs = printcutoffs,
    seed = if (is.na(seed)) NULL else seed,
    proposal.probs = proposalprobs
  )
  # The control built here always names a tree count and the call handed to
  # dbarts() always a power, a base and a leaf prior, so what this function's
  # own caller stated of them is recorded on the control under the names
  # written here, for the sampler specification to read and take off.
  attr(control, plainStatedAttr) <- plainForestStated(
    NULL,
    names(match.call()),
    list(
      n.trees = "ntree",
      power = "power",
      base = "base",
      leaf.prior = "k",
      n.cuts = "numcut",
      useQuantiles = "usequants"
    ),
    remedy = FALSE
  )
  matchedCall <- if (keepcall) match.call() else call("NULL")
  control@call <- expandForwardedCall(matchedCall, parent.frame())
  control@n.burn <- control@n.burn %/% control@n.thin
  # printEvery counts post-thinning samples and must stay positive: thinning
  # heavier than it would otherwise drive it to 0, which the sampler refuses
  control@printEvery <- max(1L, control@printEvery %/% control@n.thin)
  # control@keepTrees is still FALSE here regardless of 'keeptrees' (set
  # below, once burn-in is known); read the user's own argument, as the
  # modern door does through its differently-sequenced control construction.
  # A fit burns in without its trees and keeps them for the kept draws
  # (runWithBurnIn); a sampler returned unrun keeps them from the start.
  keepsampler <- keepsampler || keeptrees
  if (keeptrees && (sampleronly || control@n.burn == 0L)) {
    control@keepTrees <- TRUE
  }
  # a zero (or thinned-to-zero) sample count would otherwise fault deeper, in
  # the empty-array reshape (dim(X) has no positive length); mirrors the
  # modern door's same-shaped guard on control@n.samples
  if (isTRUE(ndpost <= 0L)) {
    stop("'ndpost' must be a positive integer")
  }
  ndpost <- ndpost %/% control@n.thin
  if (isTRUE(ndpost <= 0L)) {
    stop(
      "'ndpost' must leave at least one draw after thinning by 'keepevery'",
      call. = FALSE
    )
  }

  priors <- buildSamplerPriors(
    matchedCall,
    nodeK = if (!is.null(kCall[["k"]])) kCall[["k"]] else k
  )
  leaf.prior <- priors$leaf.prior
  # 0.9-34's sigdf/sigquant name the residual prior, which rides the family
  # object now; this door resolves no family of its own (a numeric or binary
  # response is settled inside dbarts()), so the prior is stamped onto the
  # "auto" family rather than pinning a response type here
  family <- withResidPrior(
    newValidated("dbartsFamily", token = "auto"),
    chisq(sigdf, sigquant)
  )

  # the frozen BayesTree-compatibility shim keeps dummy expansion. Every
  # setting 0.9-34 had no name for is left at dbarts()'s own default rather
  # than forwarded: this door adds no capability, so a numeric or binary
  # response is all it can be given.
  args <- list(
    formula = x.train,
    data = y.train,
    test = x.test,
    weights = weights,
    offset = binaryOffset,
    verbose = as.logical(verbose),
    n.samples = as.integer(ndpost),
    power = power,
    base = base,
    leaf.prior = leaf.prior,
    family = family,
    control = control,
    n.trees = ntree,
    n.cuts = numcut,
    useQuantiles = as.logical(usequants),
    # dbarts() takes NULL for an estimate BayesTree spells NA
    sigest = sigest,
    factors = "indicators",
    na.action = stats::na.omit
  )
  # the split probabilities only where the caller gave them, as the call
  # wrote them (they may name numvars, which only dbarts() resolves) and read
  # from the argument itself so that keepcall = FALSE keeps them: the default,
  # 1 / numvars, is equal probabilities, which dbarts() takes as none
  if (!missing(splitprobs)) {
    args$split.probs <- match.call()[["splitprobs"]]
  }
  # 0.9-34's row rule, unchanged: a row with a missing value anywhere is
  # dropped rather than modeled. The modern door's na.action default keeps
  # missing predictors; this door adds no capability.
  # dbarts() warns about a thread budget above the chain count in the modern
  # door's n.threads/n.chains; this door's caller typed nthread/nchain, so the
  # warning is re-issued under those names, same numbers
  # this door has no 'family' formal, so the "auto" resolution dbarts()
  # announces for the modern door is muted here. Its verbose lines go to
  # standard output, so the starting sigma's are printed there in place of
  # the messages; a starting sigma that is the sd of the response is recorded
  # on the fit, as the modern door records it
  sigestFallback <- FALSE
  sampler <- tryCatch(
    withCallingHandlers(
      do.call(dbarts::dbarts, args, envir = parent.frame(1L)),
      dbartsAutoFamilyMessage = function(m) invokeRestart("muffleMessage"),
      dbartsStartingSigmaMessage = function(m) {
        cat(conditionMessage(m))
        invokeRestart("muffleMessage")
      },
      dbartsSigmaFallback = function(condition) {
        sigestFallback <<- sigmaFallbackRecord(condition)
      },
      warning = function(w) {
        if (!isExcessThreadsWarning(w)) {
          return()
        }
        # dbarts() warns once per session, so this re-issue is too
        warning(
          sprintf(
            paste0(
              "nthread (%d) exceeds nchain (%d); tree sampling uses at ",
              "most one thread per chain, so the extra threads serve only ",
              "test-set fitting above %d rows and predict. Set nthread to ",
              "at most nchain to avoid this warning, which is shown once ",
              "per session."
            ),
            control@n.threads,
            control@n.chains,
            control@testFitParallelCutoff
          ),
          call. = FALSE
        )
        invokeRestart("muffleWarning")
      }
    ),
    dbartsMatrixResponseRestated = function(e) {
      restateMatrixResponseError(e, "bartBT()", "auto")
    },
    error = function(e) {
      msg <- conditionMessage(e)
      # the formula path's categorical response is refused inside dbarts(),
      # whose message names the modern door's family tokens; this door has no
      # 'family' formal, so its own two-remedy message stands in
      if (grepl("response is multinomial; fit it with", msg, fixed = TRUE)) {
        refuseLegacyFactorResponse()
      }
      # this door spells the cut count 'numcut'
      if (
        startsWith(msg, "'n.cuts' has ") ||
          startsWith(msg, "cannot assign 'n.cuts'")
      ) {
        stop(sub("'n.cuts'", "'numcut'", msg, fixed = TRUE), call. = FALSE)
      }
      stop(e)
    }
  )

  # formula-response backstop for the pre-check above: dbarts() resolved an
  # ordered-factor response to ordinal, which this door does not package
  if (identical(sampler$model@family, "ordinal")) {
    refuseLegacyFactorResponse(ordered = TRUE)
  }

  if (sampleronly) {
    return(sampler)
  }
  refuseUnsplittableFit(sampler$data)

  control <- sampler$control

  burn <- withFitCall(
    runWithBurnIn(sampler, control, keeptrees),
    sys.call()
  )
  samples <- burn$samples
  burnInSigma <- burn$burnInSigma
  burnInK <- burn$burnInK

  result <- packageBartResults(
    sampler,
    samples,
    burnInSigma,
    burnInK,
    combinechains,
    keepsampler
  )
  if (isTRUE(sigestFallback)) {
    result$sigest.fallback <- sigestFallback
  }
  result <- withCloseCalls(result, burn$closeCalls)
  # needed to extract ppd; mirrors the modern door's packageBartResults
  result <- withFitWeights(result, sampler)
  result$active <- fitActiveRows(sampler)

  result
}

# A fit's close calls, the Polya-Gamma draws rounding left undecided, summed
# over its runs and chains: absent where there were none.
withCloseCalls <- function(result, closeCalls) {
  if (!is.null(closeCalls) && closeCalls > 0) {
    result$close.calls <- closeCalls
  }
  result
}

makeind <- function(x, all = TRUE) {
  checkFlag(all, "all")
  makeModelMatrixFromDataFrame(x, TRUE)
}
