#!/usr/bin/env Rscript

# The fixed-truth study of logistic BART's collapsed k-rescaling step: fits,
# per-fit scoring, the identity smoke and the equal-time timing. The data come
# from kfix-study-data.R. Each fit is what a bartCause user runs,
# bartc(y, z, x, args.rsp = list(family = "logistic", n.samples = S),
# n.threads = 1, seed = s): 10 chains, 500 burn-in, a probit BART propensity
# entered as a covariate. Two libraries from one dbarts commit: "move" (as
# built) and "shipped" (the engine's toggle off, k-move-pricing-shipped.patch,
# built as k-move-pricing-install.sh does). One R process sees one library;
# every output records its libId (stamp and shared-object md5).
#
# Equal running time: the arm without the step runs ceil(1000 r) - 500 draws a
# chain of the outcome model after the same 500 burn-in, r the cell's median
# ratio of the outcome fit's seconds per sweep, step over no step (timing).
# Both arms are scored on all their draws ("full") and the shipped arm also on
# each chain's first 500 draws ("prefix", the default length).
#
# Every fit is checked as it lands (checkFit, checkPair): the library's stamp
# is the arm, the draws a chain are the arm's (500 with the step, the cell's
# shippedDraws of out/timing/ratios.rds without), the prefix is present only
# without the step at 500 draws, k's layout is the package's own, the data
# match the truths table, an independent rescoring matches the stored
# readings, and the propensity scores of the two arms are equal. A failing
# check writes out/<run>/FAILED-<build> and stops its process; the other arm's
# process stops at its next fit. A fit bartc could not run, or whose draws are
# not finite, is stored and counted at the look, not stopped on. Before any
# fit, scoringSelfTest runs the scorer on a case with known answers.
#
# ENVIRONMENT. KFIX_ROOT (default ~/kfix-study): data/ (DBARTS_BIS_DATA),
# out/, and out/truths-1-200.rds (the truths action's table, which the checks
# read). KFIX_HARNESS_DIR, where these scripts are when sourced; beside them,
# kfix-harness.md5 names the harness commit ("commit <sha>") and the md5 of
# each sourced file ("<md5>  <file>"), required outside the smoke and
# recorded in every output. KFIX_SMOKE=1 writes under out/smoke/ and may set
# KFIX_FIXED_R, and with it KFIX_SMOKE_DRAWS (burn-in and draws a chain of
# both models, for seconds-long fits); main output goes under out/main/ and
# refuses both.
#
# Usage (each action one process; build is move or shipped):
#   Rscript kfix-study.R truths <reps>
#   Rscript kfix-study.R fit <build> <set> <reps> [regimes]
#   Rscript kfix-study.R main <build> <reps>
#   Rscript kfix-study.R look <reps>
#   Rscript kfix-study.R timing <build> <set> <repetition> [reps]
#   Rscript kfix-study.R timing-summary
#   Rscript kfix-study.R smoke-check <reps>
# <reps> is an R expression (1:3); [regimes] a comma list of CS, RM, CM.
# main runs every set and regime of each replication in turn, replication by
# replication; the two arms run as two processes side by side.

scriptDir <- local({
  env <- Sys.getenv("KFIX_HARNESS_DIR")
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (nzchar(env)) {
    env
  } else if (length(f)) {
    dirname(normalizePath(f[1L]))
  } else {
    getwd()
  }
})
kfixRoot <- path.expand(Sys.getenv("KFIX_ROOT", "~/kfix-study"))
Sys.setenv(DBARTS_BIS_DATA = file.path(kfixRoot, "data"))
harnessDir <- function() scriptDir
source(file.path(scriptDir, "binary-study-common.R"))
source(file.path(scriptDir, "kfix-study-data.R"))
importFunctions(
  file.path(scriptDir, "binary-interval-study.R"),
  "npciSurfaces"
)
importFunctions(
  file.path(scriptDir, "binary-k-mixing-need.R"),
  c("mostDistinct", "quartiles", "subgroupsOf")
)

kfixSmoke <- nzchar(Sys.getenv("KFIX_SMOKE"))
kfixFixedR <- suppressWarnings(as.numeric(Sys.getenv("KFIX_FIXED_R")))
if (is.finite(kfixFixedR) && !kfixSmoke) {
  stop("KFIX_FIXED_R is refused outside the smoke (KFIX_SMOKE=1)")
}
kfixSmokeDraws <- suppressWarnings(as.integer(Sys.getenv("KFIX_SMOKE_DRAWS")))
if (!is.na(kfixSmokeDraws) && !(kfixSmoke && is.finite(kfixFixedR))) {
  stop("KFIX_SMOKE_DRAWS needs KFIX_SMOKE=1 and KFIX_FIXED_R")
}
outDir <- function(...) {
  file.path(kfixRoot, "out", if (kfixSmoke) "smoke" else "main", ...)
}
mcmc <- list(chains = 10L, burn = 500L, draws = 500L)
if (!is.na(kfixSmokeDraws)) {
  mcmc$burn <- kfixSmokeDraws
  mcmc$draws <- kfixSmokeDraws
}
cellFile <- function(set, regime) paste(set, regime, sep = "_")
repTag <- function(r) sprintf("r%03d", as.integer(r))

loadLibraries <- function(build) {
  suppressPackageStartupMessages({
    library(dbarts)
    library(bartCause)
  })
  id <- libId()
  if (!identical(unname(id[["stamped"]]), build)) {
    stop("library stamped ", id[["stamped"]], ", asked for ", build)
  }
  invisible(id)
}

libId <- local({
  id <- NULL
  function() {
    if (is.null(id)) {
      pkg <- find.package("dbarts")
      info <- read.dcf(file.path(pkg, "kmp-build.dcf"))[1L, ]
      so <- Sys.glob(file.path(pkg, "libs", "dbarts.*"))
      id <<- c(
        stamped = unname(info[["Build"]]),
        commit = unname(info[["Commit"]]),
        patch = unname(info[["Patch"]]),
        so = unname(tools::md5sum(so[1L])),
        mode = dbarts:::buildInfo()$mode,
        bartCause = as.character(utils::packageVersion("bartCause")),
        fixedR = if (is.finite(kfixFixedR)) kfixFixedR else ""
      )
    }
    id
  }
})

# The harness commit and the md5 of every file sourced, checked against
# kfix-harness.md5 beside the scripts.
harnessFiles <- c(
  "kfix-study.R",
  "kfix-study-data.R",
  "binary-study-common.R",
  "binary-interval-study.R",
  "binary-k-mixing-need.R"
)
harnessId <- local({
  id <- NULL
  function() {
    if (!is.null(id)) {
      return(id)
    }
    md5 <- tools::md5sum(file.path(scriptDir, harnessFiles))
    names(md5) <- harnessFiles
    manifest <- file.path(scriptDir, "kfix-harness.md5")
    commit <- ""
    if (file.exists(manifest)) {
      lines <- readLines(manifest)
      commit <- sub("^commit ", "", grep("^commit ", lines, value = TRUE))
      if (length(commit) != 1L || !grepl("^[0-9a-f]{40}$", commit)) {
        stop("kfix-harness.md5 names no commit")
      }
      listed <- strsplit(grep("^[0-9a-f]{32}  ", lines, value = TRUE), "  ")
      want <- setNames(
        vapply(listed, `[`, "", 1L),
        vapply(listed, `[`, "", 2L)
      )
      bad <- harnessFiles[
        is.na(want[harnessFiles]) | want[harnessFiles] != md5
      ]
      if (length(bad)) {
        stop("not the files of commit ", commit, ": ", toString(bad))
      }
    } else if (!kfixSmoke) {
      stop("no kfix-harness.md5 beside the scripts")
    }
    id <<- c(commit = commit, md5)
    id
  }
})

stampLoad <- function() {
  if (file.exists("/proc/loadavg")) readLines("/proc/loadavg") else NA
}

digestOf <- function(x) {
  path <- tempfile()
  on.exit(unlink(path))
  con <- file(path, "wb")
  serialize(unname(x), con, version = 3L)
  close(con)
  unname(tools::md5sum(path))
}

## ---------------------------------------------------------- equal time

timingFile <- function() file.path(kfixRoot, "out", "timing", "ratios.rds")

ratioFor <- function(cell) {
  if (is.finite(kfixFixedR)) {
    return(kfixFixedR)
  }
  tab <- readRDS(timingFile())
  r <- tab$r[tab$cell == cell]
  if (length(r) != 1L || !is.finite(r)) {
    stop("no measured r for ", cell)
  }
  r
}

drawsFor <- function(cell, build) {
  if (build == "move") {
    return(mcmc$draws)
  }
  unit <- mcmc$burn + mcmc$draws
  max(mcmc$draws, as.integer(ceiling(unit * ratioFor(cell))) - mcmc$burn)
}

# What checkFit expects an arm to have run, read apart from drawsFor: the
# table's shippedDraws in the main run.
expectedDraws <- function(cell, build) {
  if (identical(build, "shipped") && !is.finite(kfixFixedR)) {
    tab <- readRDS(timingFile())
    return(tab$shippedDraws[tab$cell == cell])
  }
  switch(
    build,
    move = mcmc$draws,
    shipped = max(
      mcmc$draws,
      as.integer(ceiling((mcmc$burn + mcmc$draws) * kfixFixedR)) - mcmc$burn
    )
  )
}

## --------------------------------------------------------------- fits

# Entry and exit times of every dbarts::bart call, so the propensity and
# outcome fits inside one bartc call are timed apart.
kfixClock <- new.env()
traceBart <- function() {
  assign("starts", numeric(), kfixClock)
  assign("ends", numeric(), kfixClock)
  suppressMessages(trace(
    "bart",
    where = asNamespace("dbarts"),
    print = FALSE,
    tracer = quote(assign(
      "starts",
      c(get("starts", kfixClock), proc.time()[["elapsed"]]),
      kfixClock
    )),
    exit = quote(assign(
      "ends",
      c(get("ends", kfixClock), proc.time()[["elapsed"]]),
      kfixClock
    ))
  ))
  invisible(NULL)
}

runBartc <- function(d, draws, seed) {
  assign("starts", numeric(), kfixClock)
  assign("ends", numeric(), kfixClock)
  warns <- character()
  argsRsp <- list(family = "logistic", n.samples = draws)
  argsTrt <- list()
  if (!is.na(kfixSmokeDraws)) {
    argsRsp$n.burn <- mcmc$burn
    argsTrt <- list(n.burn = mcmc$burn, n.samples = mcmc$draws)
  }
  t0 <- proc.time()[["elapsed"]]
  fit <- tryCatch(
    withCallingHandlers(
      bartc(
        d$y,
        d$z,
        d$x,
        args.rsp = argsRsp,
        args.trt = argsTrt,
        n.threads = 1L,
        seed = seed,
        verbose = FALSE
      ),
      warning = function(w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) e
  )
  seconds <- proc.time()[["elapsed"]] - t0
  phases <- get("ends", kfixClock) - get("starts", kfixClock)
  list(fit = fit, seconds = seconds, phases = phases, warnings = warns)
}

# Scalar summaries of a vector of draws against its truth.
scalarScore <- function(v, truth) {
  q <- stats::quantile(v, c(0.025, 0.05, 0.95, 0.975), names = FALSE)
  m <- mean(v)
  s <- stats::sd(v)
  c(
    truth = truth,
    mean = m,
    sd = s,
    lo95 = q[1L],
    lo90 = q[2L],
    hi90 = q[3L],
    hi95 = q[4L],
    cover90 = q[2L] <= truth && truth <= q[3L],
    cover95 = q[1L] <= truth && truth <= q[4L],
    coverNormal95 = abs(truth - m) <= stats::qnorm(0.975) * s,
    finite = all(is.finite(v))
  )
}

rhatOf <- function(v, chains) {
  posterior::rhat(matrix(v, ncol = chains))
}

# One reading of a fit: draws arrays chains x draws x n for p0 and p1, the
# draw indices kept per chain, the fit's k as draws x chains.
scoreReading <- function(P0, P1, keep, kMat, d) {
  chains <- dim(P0)[1L]
  flat <- function(A) {
    matrix(aperm(A[, keep, , drop = FALSE], c(2L, 1L, 3L)), ncol = dim(A)[3L])
  }
  M0 <- flat(P0)
  M1 <- flat(P1)
  ite <- M1 - M0
  tau <- d$p1 - d$p0
  s <- summarizeDraws(ite, bandLevels = 0.9)
  i90 <- interval(s, 0.9)
  i95 <- interval(s, 0.95)
  unitScore <- function(mask) {
    if (!any(mask)) {
      return(NULL)
    }
    t <- tau[mask]
    c(
      cover90 = mean(i90$lo[mask] <= t & t <= i90$hi[mask]),
      cover95 = mean(i95$lo[mask] <= t & t <= i95$hi[mask]),
      width90 = mean(i90$hi[mask] - i90$lo[mask]),
      width95 = mean(i95$hi[mask] - i95$lo[mask]),
      rmse = sqrt(mean((s$mean[mask] - t)^2)),
      bias = mean(s$mean[mask] - t)
    )
  }
  all <- rep(TRUE, length(tau))
  units <- list(all = unitScore(all))
  if (!is.null(d$noComparison)) {
    units$noComparison <- unitScore(d$noComparison)
    units$comparison <- unitScore(!d$noComparison)
  }
  band <- s$bands[["0.9"]]
  excludes <- ifelse(i95$lo > 0, 1L, ifelse(i95$hi < 0, -1L, 0L))
  estimands <- list(
    cate = rowMeans(ite),
    catt = rowMeans(ite[, d$z == 1L, drop = FALSE]),
    catc = rowMeans(ite[, d$z == 0L, drop = FALSE])
  )
  truths <- c(
    cate = mean(tau),
    catt = mean(tau[d$z == 1L]),
    catc = mean(tau[d$z == 0L])
  )
  for (g in names(d$subgroups)) {
    estimands[[paste0("sub.", g)]] <- rowMeans(ite[,
      d$subgroups[[g]],
      drop = FALSE
    ])
    truths[[paste0("sub.", g)]] <- mean(tau[d$subgroups[[g]]])
  }
  # ratios of the sample's mean probabilities, formed per draw
  m0 <- rowMeans(M0)
  m1 <- rowMeans(M1)
  estimands$logRR <- log(m1) - log(m0)
  estimands$logOR <- qlogis(m1) - qlogis(m0)
  truths[["logRR"]] <- log(mean(d$p1)) - log(mean(d$p0))
  truths[["logOR"]] <- qlogis(mean(d$p1)) - qlogis(mean(d$p0))
  scalars <- do.call(
    rbind,
    lapply(names(estimands), function(e) {
      scalarScore(estimands[[e]], truths[[e]])
    })
  )
  rownames(scalars) <- names(estimands)
  k <- kMat[keep, , drop = FALSE]
  list(
    draws = length(keep),
    units = units,
    band90 = all(band$lo <= tau & tau <= band$hi),
    bandCollapsed = band$collapsed,
    wrongSign95 = mean(
      (excludes == 1L & tau < 0) | (excludes == -1L & tau > 0)
    ),
    scalars = scalars,
    unit = list(
      mean = s$mean,
      lo90 = i90$lo,
      hi90 = i90$hi,
      lo95 = i95$lo,
      hi95 = i95$hi,
      excludes95 = excludes
    ),
    k = c(
      median = stats::median(k),
      q10 = stats::quantile(k, 0.1, names = FALSE),
      rhat = posterior::rhat(k),
      essBulk = posterior::ess_bulk(k),
      essTail = posterior::ess_tail(k)
    ),
    cateRhat = rhatOf(estimands$cate, chains),
    finite = all(is.finite(ite)) && all(is.finite(k))
  )
}

fitFile <- function(build, set, regime, r) {
  outDir("fits", build, cellFile(set, regime), paste0(repTag(r), ".rds"))
}

## ------------------------------------------------------------- checks

# The scorer on a case with known answers: two chains of 40 draws, four
# units whose effect draws are the same 80 values shifted, the truths placed
# inside the 90 percent interval (units 1 and 4), between its lower edge and
# the 95 percent interval's (unit 2) and below both (unit 3).
scoringSelfTest <- function() {
  base <- seq(-1, 1, length.out = 80L)
  q <- stats::quantile(base, c(0.025, 0.05), names = FALSE)
  offset <- c(0, mean(q), q[1L] - 0.1, 0.2)
  shift <- c(0.10, 0.20, 0.15, 0.25)
  P0 <- array(0.3, c(2L, 40L, 4L))
  P1 <- P0
  for (j in 1:4) {
    P1[,, j] <- 0.3 + shift[j] + 0.1 * matrix(base, 2L, 40L, byrow = TRUE)
  }
  p0 <- c(0.3, 0.2, 0.4, 0.3)
  tau <- shift + 0.1 * offset
  d <- list(
    p0 = p0,
    p1 = p0 + tau,
    z = c(1L, 1L, 0L, 0L),
    noComparison = c(FALSE, TRUE, TRUE, FALSE),
    subgroups = list(a = c(TRUE, FALSE, TRUE, FALSE))
  )
  kMat <- matrix(seq_len(80L) / 10, 40L, 2L)
  s <- scoreReading(P0, P1, seq_len(40L), kMat, d)
  ite <- matrix(P1 - P0, 80L)
  want <- list(
    cover90 = 0.5,
    cover95 = 0.75,
    noComparison = 0,
    comparison = 1,
    truths = c(
      cate = mean(tau),
      catt = mean(tau[1:2]),
      catc = mean(tau[3:4]),
      sub.a = mean(tau[c(1L, 3L)]),
      logRR = log(mean(d$p1) / mean(d$p0)),
      logOR = log(mean(d$p1) / (1 - mean(d$p1))) -
        log(mean(d$p0) / (1 - mean(d$p0)))
    ),
    means = c(
      cate = mean(ite),
      catt = mean(ite[, 1:2]),
      catc = mean(ite[, 3:4])
    )
  )
  # a scalar whose truth sits between the 2.5 and 5 percent quantiles
  sc <- scalarScore(base, mean(q))
  fails <- c(
    if (!isTRUE(all.equal(s$units$all[["cover90"]], want$cover90))) {
      "unit cover90"
    },
    if (!isTRUE(all.equal(s$units$all[["cover95"]], want$cover95))) {
      "unit cover95"
    },
    if (
      !isTRUE(all.equal(
        s$units$noComparison[["cover90"]],
        want$noComparison
      )) ||
        !isTRUE(all.equal(s$units$comparison[["cover90"]], want$comparison))
    ) {
      "comparison masks"
    },
    if (
      !isTRUE(all.equal(
        s$scalars[names(want$truths), "truth"],
        want$truths,
        tolerance = 1e-12
      ))
    ) {
      "scalar truths"
    },
    if (
      !isTRUE(all.equal(
        s$scalars[names(want$means), "mean"],
        want$means,
        tolerance = 1e-12
      ))
    ) {
      "scalar means"
    },
    if (sc[["cover90"]] != 0 || sc[["cover95"]] != 1) "scalar cover90"
  )
  if (length(fails)) {
    stop("scoring self-test failed: ", toString(fails))
  }
  invisible(TRUE)
}

# One stored reading rescored apart from scoreReading: draws taken in the
# array's own order (draw-major), unit intervals recomputed on every 25th
# unit, unit measures from the stored unit intervals and the truths, the
# estimands from the probabilities, k through the package's uncombineChains.
auditReading <- function(rd, fit, P0, P1, keep, d, label) {
  f <- character()
  need <- function(ok, what) {
    if (!isTRUE(ok)) f <<- c(f, paste(label, what))
  }
  near <- function(a, b) isTRUE(all.equal(a, b, tolerance = 1e-10))
  n <- dim(P0)[3L]
  M0 <- matrix(P0[, keep, , drop = FALSE], ncol = n)
  M1 <- matrix(P1[, keep, , drop = FALSE], ncol = n)
  D <- M1 - M0
  tau <- d$p1 - d$p0
  need(rd$draws == length(keep), "draw count")
  probe <- seq(1L, n, by = 25L)
  qs <- apply(D[, probe, drop = FALSE], 2L, function(v) {
    stats::quantile(v, c(0.025, 0.05, 0.95, 0.975), names = FALSE)
  })
  need(
    near(
      qs,
      rbind(rd$unit$lo95, rd$unit$lo90, rd$unit$hi90, rd$unit$hi95)[, probe]
    ),
    "unit intervals"
  )
  need(near(colMeans(D), rd$unit$mean), "unit means")
  unitOf <- function(mask) {
    t <- tau[mask]
    u <- rd$unit
    c(
      cover90 = mean(u$lo90[mask] <= t & t <= u$hi90[mask]),
      cover95 = mean(u$lo95[mask] <= t & t <= u$hi95[mask]),
      width90 = mean(u$hi90[mask] - u$lo90[mask]),
      width95 = mean(u$hi95[mask] - u$lo95[mask]),
      rmse = sqrt(mean((u$mean[mask] - t)^2)),
      bias = mean(u$mean[mask] - t)
    )
  }
  need(near(unitOf(rep(TRUE, n)), rd$units$all), "unit measures")
  if (!is.null(d$noComparison)) {
    need(
      near(unitOf(d$noComparison), rd$units$noComparison),
      "no-comparison units"
    )
    need(near(unitOf(!d$noComparison), rd$units$comparison), "comparison units")
  }
  wrong <- (rd$unit$lo95 > 0 & tau < 0) | (rd$unit$hi95 < 0 & tau > 0)
  need(near(mean(wrong), rd$wrongSign95), "wrong-sign share")
  sets <- c(
    list(
      cate = rep(TRUE, n),
      catt = d$z == 1L,
      catc = d$z == 0L
    ),
    stats::setNames(d$subgroups, paste0("sub.", names(d$subgroups)))
  )
  draws <- lapply(sets, function(s) rowMeans(D[, s, drop = FALSE]))
  truth <- vapply(sets, function(s) mean(d$p1[s] - d$p0[s]), 0)
  a1 <- rowMeans(M1)
  a0 <- rowMeans(M0)
  draws$logRR <- log(a1 / a0)
  draws$logOR <- log(a1 / (1 - a1)) - log(a0 / (1 - a0))
  truth[["logRR"]] <- log(mean(d$p1) / mean(d$p0))
  truth[["logOR"]] <- log(mean(d$p1) / (1 - mean(d$p1))) -
    log(mean(d$p0) / (1 - mean(d$p0)))
  need(identical(rownames(rd$scalars), names(draws)), "estimand set")
  if (identical(rownames(rd$scalars), names(draws))) {
    mine <- t(vapply(
      names(draws),
      function(e) {
        v <- draws[[e]]
        q <- stats::quantile(v, c(0.025, 0.05, 0.95, 0.975), names = FALSE)
        c(
          truth = truth[[e]],
          mean = mean(v),
          lo95 = q[1L],
          lo90 = q[2L],
          hi90 = q[3L],
          hi95 = q[4L],
          cover90 = q[2L] <= truth[[e]] && truth[[e]] <= q[3L],
          cover95 = q[1L] <= truth[[e]] && truth[[e]] <= q[4L]
        )
      },
      numeric(8L)
    ))
    need(near(mine, rd$scalars[, colnames(mine)]), "scalar readings")
  }
  kc <- t(dbarts:::uncombineChains(fit$fit.rsp$k, mcmc$chains))[
    keep,
    ,
    drop = FALSE
  ]
  need(
    near(
      c(stats::median(kc), posterior::rhat(kc)),
      unname(rd$k[c("median", "rhat")])
    ),
    "k summaries"
  )
  cateByChain <- t(matrix(draws$cate, nrow = mcmc$chains))
  need(near(posterior::rhat(cateByChain), rd$cateRhat), "CATE R-hat")
  f
}

truthsTable <- local({
  tab <- NULL
  function() {
    if (is.null(tab)) {
      tab <<- readRDS(file.path(kfixRoot, "out", "truths-1-200.rds"))
    }
    tab
  }
})

# Every check of one fit before it is stored; the failures, none if it
# passes.
checkFit <- function(out, fit, P0, P1, kMat, d) {
  f <- character()
  need <- function(ok, what) {
    if (!isTRUE(ok)) f <<- c(f, what)
  }
  need(identical(unname(out$libId[["stamped"]]), out$build), "library stamp")
  need(identical(unname(out$libId[["mode"]]), "shipped"), "library mode")
  need(nzchar(out$harness[["commit"]]) || kfixSmoke, "harness commit")
  tr <- truthsTable()
  tr <- tr[tr$cell == out$cell & tr$rep == out$rep, ]
  need(nrow(tr) == 1L, "no row in the truths table")
  if (nrow(tr) == 1L) {
    # the table may come from another architecture, whose sums differ in the
    # last digits (3e-12 on ACIC between x86_64 and arm64)
    need(
      tr$n == out$n &&
        tr$treated == out$treated &&
        tr$events == out$events &&
        abs(tr$inBoth - out$inBoth) < 1e-12 &&
        abs(tr$cate - mean(d$p1 - d$p0)) < 1e-9,
      "data differ from the truths table"
    )
  }
  if (!is.null(out$error)) {
    return(f)
  }
  need(
    out$drawsPerChain == expectedDraws(out$cell, out$build),
    "draws a chain"
  )
  need(
    identical(dim(P0), c(mcmc$chains, out$drawsPerChain, out$n)) &&
      identical(dim(P1), dim(P0)) &&
      length(fit$fit.rsp$k) == mcmc$chains * out$drawsPerChain,
    "draw arrays' shape"
  )
  need(out$full$draws == out$drawsPerChain, "full reading's draws")
  need(
    identical(kMat, t(dbarts:::uncombineChains(fit$fit.rsp$k, mcmc$chains))),
    "k layout"
  )
  if (identical(out$build, "shipped")) {
    need(
      !is.null(out$prefix) && out$prefix$draws == mcmc$draws,
      "prefix missing or not 500 draws"
    )
  } else {
    need(is.null(out$prefix), "prefix in the arm with the step")
  }
  if (!out$full$finite) {
    return(f)
  }
  f <- c(
    f,
    auditReading(out$full, fit, P0, P1, seq_len(dim(P0)[2L]), d, "full:")
  )
  if (!is.null(out$prefix)) {
    f <- c(
      f,
      auditReading(out$prefix, fit, P0, P1, seq_len(mcmc$draws), d, "prefix:")
    )
  }
  f
}

# The two arms of one cell and replication, once both are stored.
checkPair <- function(out) {
  other <- fitFile(
    setdiff(c("move", "shipped"), out$build),
    out$set,
    out$regime,
    out$rep
  )
  if (!file.exists(other) || !is.null(out$error)) {
    return(character())
  }
  o <- readRDS(other)
  if (!is.null(o$error)) {
    return(character())
  }
  c(
    if (
      !identical(o$psDigest, out$psDigest) || !identical(o$pScore, out$pScore)
    ) {
      "propensity scores differ across the arms"
    },
    if (identical(o$rspDigest, out$rspDigest)) {
      "outcome draws equal across the arms"
    },
    if (!identical(o$harness, out$harness)) "harness differs across the arms"
  )
}

failStop <- function(build, what, failures) {
  msg <- paste0(
    "KFIX CHECK FAILED (",
    build,
    ", ",
    what,
    "): ",
    paste(failures, collapse = "; ")
  )
  dir.create(outDir(), recursive = TRUE, showWarnings = FALSE)
  writeLines(msg, outDir(paste0("FAILED-", build)))
  message(msg)
  stop(msg, call. = FALSE)
}

stopIfFailed <- function() {
  marks <- Sys.glob(outDir("FAILED-*"))
  if (length(marks)) {
    msg <- paste(unlist(lapply(marks, readLines)), collapse = "\n")
    message("KFIX STOPPED: ", msg)
    stop("a check failed: ", msg, call. = FALSE)
  }
}

runFits <- function(build, set, reps, regimes = names(kfixRegimes)) {
  for (r in reps) {
    base <- NULL
    for (regime in regimes) {
      path <- fitFile(build, set, regime, r)
      if (file.exists(path)) {
        next
      }
      stopIfFailed()
      if (is.null(base)) {
        base <- kfixBase(set, r)
      }
      d <- kfixCellData(set, regime, r, base)
      cell <- paste(set, regime, sep = ":")
      draws <- drawsFor(cell, build)
      started <- as.numeric(Sys.time())
      run <- runBartc(d, draws, seedOf("kfix-fit", set, regime, r))
      out <- list(
        cell = cell,
        set = set,
        regime = regime,
        rep = as.integer(r),
        build = build,
        libId = libId(),
        harness = harnessId(),
        load = stampLoad(),
        n = length(d$y),
        treated = sum(d$z),
        events = sum(d$y),
        inBoth = d$inBoth,
        lowE = d$lowE,
        z = d$z,
        y = d$y,
        p0 = d$p0,
        p1 = d$p1,
        drawsPerChain = draws,
        started = started,
        seconds = run$seconds,
        phases = run$phases,
        warnings = run$warnings
      )
      fit <- run$fit
      P0 <- P1 <- kMat <- NULL
      if (inherits(fit, "error")) {
        out$error <- conditionMessage(fit)
      } else {
        P0 <- extract(fit, "mu.0", combineChains = FALSE)
        P1 <- extract(fit, "mu.1", combineChains = FALSE)
        kMat <- matrix(fit$fit.rsp$k, ncol = mcmc$chains)
        out$trtFamily <- format(fit$fit.trt$family)
        out$rspFamily <- format(fit$fit.rsp$family)
        out$pScore <- fit$p.score
        out$psDigest <- digestOf(fit$fit.trt$yhat.train)
        out$rspDigest <- digestOf(fit$fit.rsp$yhat.train)
        sm <- summary(fit, target = "cate")$estimates
        out$summaryCate <- unlist(sm[
          1L,
          c("estimate", "sd", "ci.lower", "ci.upper")
        ])
        out$full <- scoreReading(P0, P1, seq_len(dim(P0)[2L]), kMat, d)
        if (dim(P0)[2L] > mcmc$draws) {
          out$prefix <- scoreReading(P0, P1, seq_len(mcmc$draws), kMat, d)
        }
      }
      failures <- checkFit(out, fit, P0, P1, kMat, d)
      if (length(failures)) {
        out$failures <- failures
        saveAtomic(out, sub("[.]rds$", ".failed.rds", path))
        failStop(build, paste(cell, repTag(r)), failures)
      }
      saveAtomic(out, path)
      failures <- checkPair(out)
      if (length(failures)) {
        failStop(build, paste(cell, repTag(r), "pair"), failures)
      }
      cat(sprintf(
        "%s %s %s: %d draws, %.1f s (%s), k median %.2f%s\n",
        build,
        cell,
        repTag(r),
        draws,
        run$seconds,
        paste(sprintf("%.1f", run$phases), collapse = " + "),
        if (is.null(out$full)) NA else out$full$k[["median"]],
        if (is.null(out$error)) "" else paste(" ERROR", out$error)
      ))
    }
  }
}

# A fitting process's start: its library, the harness against its manifest,
# the scorer's self-test, the phase clock.
startFits <- function(build) {
  loadLibraries(build)
  harnessId()
  scoringSelfTest()
  if (!kfixSmoke && !file.exists(timingFile())) {
    stop("no ", timingFile())
  }
  traceBart()
  invisible(NULL)
}

# The main run of one arm: each replication's sets and regimes in turn.
runMain <- function(build, reps) {
  if (kfixSmoke) {
    stop("main is the main run; the smoke uses fit")
  }
  startFits(build)
  for (r in reps) {
    for (set in kfixSets) {
      runFits(build, set, r)
    }
  }
}

## --------------------------------------------------------------- look

# The fault-only look (design 6.3) over replications reps: per cell, the
# pairs stored, failed and non-finite fits, warnings, the achieved time
# ratio of the outcome fits (median over pairs, a fault past 2 percent), k
# per arm (the ACIC premise table), the paired sds against 1.5 times the
# design's spreads, and the fits that ran over the host's 02:00 backup. No
# coverage or error difference is printed.
runLook <- function(reps) {
  failedFiles <- list.files(
    outDir("fits"),
    "[.]failed[.]rds$",
    recursive = TRUE
  )
  rows <- list()
  for (cell in kfixCells) {
    parts <- strsplit(cell, ":")[[1L]]
    get <- function(build) {
      lapply(reps, function(r) {
        p <- fitFile(build, parts[1L], parts[2L], r)
        if (file.exists(p)) readRDS(p) else NULL
      })
    }
    m <- get("move")
    s <- get("shipped")
    both <- !vapply(m, is.null, NA) & !vapply(s, is.null, NA)
    m <- m[both]
    s <- s[both]
    ok <- function(o) is.null(o$error) && isTRUE(o$full$finite)
    good <- vapply(m, ok, NA) & vapply(s, ok, NA)
    outRatio <- vapply(
      seq_along(m),
      function(i) m[[i]]$phases[2L] / s[[i]]$phases[2L],
      0
    )
    kOf <- function(L) vapply(L[good], function(o) o$full$k[["median"]], 0)
    pick <- function(L, f) vapply(L[good], f, 0)
    iteDiff <- pick(m, function(o) o$full$units$all[["cover90"]]) -
      pick(s, function(o) o$full$units$all[["cover90"]])
    cateDiff <- pick(m, function(o) o$full$scalars["cate", "cover90"]) -
      pick(s, function(o) o$full$scalars["cate", "cover90"])
    km <- kOf(m)
    ks <- kOf(s)
    q3 <- function(v) {
      paste(
        sprintf("%.2f", stats::quantile(v, c(0.5, 0.1, 0.9), names = FALSE)),
        collapse = " "
      )
    }
    backup <- function(o) {
      if (is.null(o$started)) {
        return(FALSE)
      }
      t0 <- as.POSIXct(o$started, origin = "1970-01-01")
      hm <- as.numeric(format(t0, "%H", tz = "America/New_York")) +
        as.numeric(format(t0, "%M", tz = "America/New_York")) / 60
      hm >= 1.75 && hm < 3
    }
    rows[[length(rows) + 1L]] <- data.frame(
      cell = cell,
      pairs = sum(both),
      failed = sum(!vapply(c(m, s), function(o) is.null(o$error), NA)),
      nonFinite = sum(
        !vapply(
          c(m, s),
          function(o) {
            !is.null(o$error) || isTRUE(o$full$finite)
          },
          NA
        )
      ),
      warnings = sum(vapply(c(m, s), function(o) length(o$warnings), 0L)),
      timeRatio = stats::median(outRatio, na.rm = TRUE),
      timeFault = abs(stats::median(outRatio, na.rm = TRUE) - 1) > 0.02,
      kMove = q3(km),
      kShipped = q3(ks),
      kUnder1 = sprintf(
        "%d/%d %d/%d",
        sum(km < 1),
        length(km),
        sum(ks < 1),
        length(ks)
      ),
      sdIte = stats::sd(iteDiff),
      sdIteOver = stats::sd(iteDiff) > 1.5 * 0.034,
      sdCate = stats::sd(cateDiff),
      sdCateOver = stats::sd(cateDiff) > 1.5 * 0.165,
      nearBackup = sum(vapply(c(m, s), backup, NA))
    )
  }
  tab <- do.call(rbind, rows)
  saveAtomic(
    list(table = tab, failedFiles = failedFiles, reps = range(reps)),
    outDir(sprintf("look-%d.rds", max(reps)))
  )
  options(width = 250)
  print(tab, row.names = FALSE, digits = 3)
  cat(
    "failed-check files:",
    length(failedFiles),
    " FAILED markers:",
    length(Sys.glob(outDir("FAILED-*"))),
    "\n"
  )
  invisible(tab)
}

## ------------------------------------------------------------- timing

# The outcome fit alone, at a fixed propensity score (the replication's own,
# from its main fit): seconds of the default length less the fastest of three
# one-sweep fits.
timeOutcome <- function(d, ps, burn, draws, seed) {
  system.time(bartc(
    d$y,
    d$z,
    d$x,
    method.trt = ps,
    args.rsp = list(family = "logistic", n.burn = burn, n.samples = draws),
    n.threads = 1L,
    seed = seed,
    verbose = FALSE
  ))[["elapsed"]]
}

timingPath <- function(set, regime, r, build, t) {
  file.path(
    kfixRoot,
    "out",
    "timing",
    cellFile(set, regime),
    sprintf("%s-%s-t%d.rds", repTag(r), build, as.integer(t))
  )
}

runTiming <- function(build, set, t, reps = 1:3) {
  loadLibraries(build)
  for (r in reps) {
    base <- kfixBase(set, r)
    for (regime in names(kfixRegimes)) {
      d <- kfixCellData(set, regime, r, base)
      src <- Sys.glob(file.path(
        kfixRoot,
        "out",
        "*",
        "fits",
        "*",
        cellFile(set, regime),
        paste0(repTag(r), ".rds")
      ))
      if (!length(src)) {
        stop("no stored fit for the propensity score")
      }
      ps <- readRDS(src[1L])$pScore
      seed <- seedOf("kfix-timing", set, regime, r)
      one <- min(vapply(1:3, function(i) timeOutcome(d, ps, 0L, 1L, seed), 0))
      full <- timeOutcome(d, ps, mcmc$burn, mcmc$draws, seed)
      out <- list(
        cell = paste(set, regime, sep = ":"),
        rep = as.integer(r),
        round = as.integer(t),
        build = build,
        full = full,
        oneSweep = one,
        load = stampLoad(),
        libId = libId()
      )
      saveAtomic(out, timingPath(set, regime, r, build, t))
      cat(sprintf(
        "timing %s %s %s t%d: full %.2f s, one sweep %.2f s, load %s\n",
        build,
        out$cell,
        repTag(r),
        as.integer(t),
        full,
        one,
        out$load
      ))
    }
  }
}

summarizeTiming <- function() {
  files <- list.files(
    file.path(kfixRoot, "out", "timing"),
    "-t[0-9]+[.]rds$",
    recursive = TRUE,
    full.names = TRUE
  )
  d <- do.call(
    rbind,
    lapply(files, function(f) {
      p <- readRDS(f)
      data.frame(
        cell = p$cell,
        rep = p$rep,
        round = p$round,
        build = p$build,
        remainder = p$full - p$oneSweep,
        full = p$full,
        load1 = as.numeric(strsplit(p$load, " ")[[1L]][1L])
      )
    })
  )
  w <- reshape(
    d,
    idvar = c("cell", "rep", "round"),
    timevar = "build",
    direction = "wide"
  )
  w$ratio <- w$remainder.move / w$remainder.shipped
  tab <- do.call(
    rbind,
    lapply(split(w, w$cell), function(g) {
      r <- stats::median(g$ratio)
      data.frame(
        cell = g$cell[1L],
        pairs = sum(is.finite(g$ratio)),
        r = r,
        rMin = min(g$ratio),
        rMax = max(g$ratio),
        secMove = stats::median(g$remainder.move),
        secShipped = stats::median(g$remainder.shipped),
        shippedDraws = max(
          mcmc$draws,
          as.integer(ceiling((mcmc$burn + mcmc$draws) * r)) - mcmc$burn
        ),
        maxLoad = max(c(g$load1.move, g$load1.shipped))
      )
    })
  )
  tab <- tab[match(kfixCells, tab$cell), ]
  tab <- tab[!is.na(tab$cell), ]
  rownames(tab) <- NULL
  saveAtomic(tab, timingFile())
  print(tab, row.names = FALSE, digits = 4)
  invisible(tab)
}

## -------------------------------------------------------------- smoke

smokeCheck <- function(reps) {
  rows <- list()
  for (cell in kfixCells) {
    parts <- strsplit(cell, ":")[[1L]]
    for (r in reps) {
      m <- readRDS(fitFile("move", parts[1L], parts[2L], r))
      s <- readRDS(fitFile("shipped", parts[1L], parts[2L], r))
      fin <- function(o) {
        is.null(o$error) &&
          o$full$finite &&
          all(as.logical(o$full$scalars[, "finite"])) &&
          (is.null(o$prefix) || o$prefix$finite)
      }
      rows[[length(rows) + 1L]] <- data.frame(
        cell = cell,
        rep = r,
        inBoth = m$inBoth,
        events = m$events,
        psSame = identical(m$psDigest, s$psDigest) &&
          identical(m$pScore, s$pScore),
        rspDiffer = !identical(m$rspDigest, s$rspDigest),
        finite = fin(m) && fin(s),
        trt = paste(m$trtFamily, s$trtFamily),
        rsp = paste(m$rspFamily, s$rspFamily),
        drawsShipped = s$drawsPerChain,
        kMove = m$full$k[["median"]],
        kShipped = s$full$k[["median"]],
        secMove = m$seconds,
        secShipped = s$seconds,
        outMove = m$phases[2L],
        outShipped = s$phases[2L],
        warnings = length(m$warnings) + length(s$warnings),
        summaryMatches = isTRUE(all.equal(
          unname(m$summaryCate[c("estimate", "sd")]),
          unname(m$full$scalars["cate", c("mean", "sd")])
        ))
      )
    }
  }
  tab <- do.call(rbind, rows)
  saveAtomic(tab, outDir("smoke-check.rds"))
  options(width = 250)
  print(tab, row.names = FALSE, digits = 3)
  cat(
    "fits:",
    nrow(tab) * 2L,
    " propensity identical:",
    sum(tab$psSame),
    "of",
    nrow(tab),
    " outcome differing:",
    sum(tab$rspDiffer),
    " finite:",
    sum(tab$finite),
    "\n"
  )
  invisible(tab)
}

## --------------------------------------------------------------- main

kfixMain <- function(args) {
  what <- args[1L]
  if (what == "truths") {
    tab <- kfixTruths(eval(parse(text = args[2L])))
    saveAtomic(tab, file.path(kfixRoot, "out", "truths.rds"))
    q <- function(v) {
      paste(sprintf("%.2f", quantile(v, c(0.5, 0.1, 0.9))), collapse = " ")
    }
    print(aggregate(inBoth ~ cell, tab, q))
  } else if (what == "fit") {
    regimes <- if (length(args) >= 5L) {
      strsplit(args[5L], ",")[[1L]]
    } else {
      names(kfixRegimes)
    }
    startFits(args[2L])
    runFits(args[2L], args[3L], eval(parse(text = args[4L])), regimes)
  } else if (what == "main") {
    runMain(args[2L], eval(parse(text = args[3L])))
  } else if (what == "look") {
    runLook(eval(parse(text = args[2L])))
  } else if (what == "timing") {
    reps <- if (length(args) >= 5L) eval(parse(text = args[5L])) else 1:3
    runTiming(args[2L], args[3L], as.integer(args[4L]), reps)
  } else if (what == "timing-summary") {
    summarizeTiming()
  } else if (what == "smoke-check") {
    smokeCheck(eval(parse(text = args[2L])))
  } else {
    stop("unknown action ", what)
  }
}

if (!interactive() && sys.nframe() == 0L) {
  kfixMain(commandArgs(TRUE))
}
