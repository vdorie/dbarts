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
# ENVIRONMENT. KFIX_ROOT (default ~/kfix-study): data/ (DBARTS_BIS_DATA) and
# out/. KFIX_HARNESS_DIR, where these scripts are when sourced. KFIX_SMOKE=1 writes under out/smoke/ and may set KFIX_FIXED_R; main
# output goes under out/main/ and refuses a fixed r.
#
# Usage (each action one process; build is move or shipped):
#   Rscript kfix-study.R truths <reps>
#   Rscript kfix-study.R fit <build> <set> <reps> [regimes]
#   Rscript kfix-study.R timing <build> <set> <repetition> [reps]
#   Rscript kfix-study.R timing-summary
#   Rscript kfix-study.R smoke-check <reps>
# <reps> is an R expression (1:3); [regimes] a comma list of CS, RM, CM.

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
outDir <- function(...) {
  file.path(kfixRoot, "out", if (kfixSmoke) "smoke" else "main", ...)
}
mcmc <- list(chains = 10L, burn = 500L, draws = 500L)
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
  t0 <- proc.time()[["elapsed"]]
  fit <- tryCatch(
    withCallingHandlers(
      bartc(
        d$y,
        d$z,
        d$x,
        args.rsp = list(family = "logistic", n.samples = draws),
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

runFits <- function(build, set, reps, regimes = names(kfixRegimes)) {
  loadLibraries(build)
  traceBart()
  for (r in reps) {
    base <- NULL
    for (regime in regimes) {
      path <- fitFile(build, set, regime, r)
      if (file.exists(path)) {
        next
      }
      if (is.null(base)) {
        base <- kfixBase(set, r)
      }
      d <- kfixCellData(set, regime, r, base)
      cell <- paste(set, regime, sep = ":")
      draws <- drawsFor(cell, build)
      run <- runBartc(d, draws, seedOf("kfix-fit", set, regime, r))
      out <- list(
        cell = cell,
        set = set,
        regime = regime,
        rep = as.integer(r),
        build = build,
        libId = libId(),
        load = stampLoad(),
        n = length(d$y),
        treated = sum(d$z),
        events = sum(d$y),
        inBoth = d$inBoth,
        lowE = d$lowE,
        drawsPerChain = draws,
        seconds = run$seconds,
        phases = run$phases,
        warnings = run$warnings
      )
      fit <- run$fit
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
      saveAtomic(out, path)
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
    runFits(args[2L], args[3L], eval(parse(text = args[4L])), regimes)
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
