#!/usr/bin/env Rscript

# The reading of the kfix study's stored main fits: every reading of the
# design's sections 4 and 5 and of kfix-study-preregistration.md, per cell and
# pooled over the 12 cells with equal weight a cell, each fit counted once.
# Reads only the stored outputs of kfix-study.R's main action; needs base R
# and lme4, not dbarts.
#
# Arms: "move" (the step on, 500 draws a chain), "shipped" (the step off, all
# its draws) and "prefix" (the step off, each chain's first 500 draws, read
# beside the comparison, not as it). Paired differences are move minus
# shipped, and beside them move minus prefix.
#
# Monte Carlo SEs follow Morris, White and Crowther (2019, Table 6), the
# replication the unit: a one-value estimand's coverage sqrt(p (1 - p) / n);
# a mean over fits (bias, interval length, a fit's share of units covered, a
# paired difference) sd / sqrt(n); a one-value estimand's RMSE through the
# MSE's SE, divided by 2 RMSE. A pooled reading is the mean of the 12 cell
# readings; its SE takes the replication as the unit across cells, since the
# two ACIC sets share a replication's rows and surfaces and a set's three
# regimes share its surfaces: the cells' values are averaged within a
# replication and the SE is the sd of those averages over sqrt(replications).
# RMSE ratios, RMSE differences and pooled RMSEs: 4,000 bootstrap resamples of
# replications, one resample of replications for every cell.
#
# Usage (each action one process):
#   Rscript kfix-study-read.R selftest
#   Rscript kfix-study-read.R extract <fits> <truths.rds> <ratios.rds> <out>
#   Rscript kfix-study-read.R crosscheck <fits> <out>
#   Rscript kfix-study-read.R tables <out>
#   Rscript kfix-study-read.R figures <out>
#   Rscript kfix-study-read.R all <fits> <truths.rds> <ratios.rds> <out>
# <fits> holds move/ and shipped/, each a directory a cell (<set>_<regime>)
# of r001.rds to r200.rds; <truths.rds> is the truths action's table and
# <ratios.rds> the timing table the run read. all runs selftest, extract,
# crosscheck, tables and figures in turn.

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
source(file.path(scriptDir, "kfix-study-data.R"))

readHarnessCommit <- "cedf06c1575c788cd84f54413f5c15fca52e392e"
readReps <- 1:200
readArms <- c("move", "shipped", "prefix")
readComparisons <- list(c("move", "shipped"), c("move", "prefix"))
readBootstraps <- 4000L
readSeed <- 20261213L
readInterior <- c(0.01, 0.99)
readMetrics <- c(
  "cover90",
  "cover95",
  "coverN95",
  "width90",
  "width95",
  "err",
  "rmse",
  "truth",
  "est"
)
# Estimands present in every cell, read pooled.
readPooled <- c(
  "ite",
  "ite.interior",
  "subgroups",
  "cate",
  "catt",
  "catc",
  "cate.bartc",
  "logRR",
  "logOR"
)

## ----------------------------------------------------------- extraction

# The cells present, in the study's order.
cellsIn <- function(cells) {
  u <- setdiff(unique(cells), "pooled")
  c(kfixCells[kfixCells %in% u], sort(setdiff(u, kfixCells)))
}

interiorOf <- function(p0, p1) {
  inside <- function(v) v >= readInterior[1L] & v <= readInterior[2L]
  inside(p0) & inside(p1)
}

unitReading <- function(lo90, hi90, lo95, hi95, m, tau) {
  c(
    cover90 = mean(lo90 <= tau & tau <= hi90),
    cover95 = mean(lo95 <= tau & tau <= hi95),
    coverN95 = NA,
    width90 = mean(hi90 - lo90),
    width95 = mean(hi95 - lo95),
    err = mean(m - tau),
    rmse = sqrt(mean((m - tau)^2)),
    truth = NA,
    est = NA
  )
}

storedUnit <- function(v) {
  c(
    cover90 = v[["cover90"]],
    cover95 = v[["cover95"]],
    coverN95 = NA,
    width90 = v[["width90"]],
    width95 = v[["width95"]],
    err = v[["bias"]],
    rmse = v[["rmse"]],
    truth = NA,
    est = NA
  )
}

# One arm's readings of one fit: a matrix, a row an estimand and a column a
# metric, with the kind of each row ("scalar" or "unit"), and the fit-level
# values.
armReading <- function(o, arm) {
  rd <- if (arm == "prefix") o$prefix else o$full
  tau <- o$p1 - o$p0
  interior <- interiorOf(o$p0, o$p1)
  sc <- rd$scalars
  scal <- cbind(
    cover90 = sc[, "cover90"],
    cover95 = sc[, "cover95"],
    coverN95 = sc[, "coverNormal95"],
    width90 = sc[, "hi90"] - sc[, "lo90"],
    width95 = sc[, "hi95"] - sc[, "lo95"],
    err = sc[, "mean"] - sc[, "truth"],
    rmse = NA,
    truth = sc[, "truth"],
    est = sc[, "mean"]
  )
  rownames(scal) <- rownames(sc)
  rows <- list(scal)
  kinds <- rep("scalar", nrow(scal))
  if (arm != "prefix") {
    s <- o$summaryCate
    t <- sc["cate", "truth"]
    rows[[2L]] <- matrix(
      c(
        NA,
        s[["ci.lower"]] <= t && t <= s[["ci.upper"]],
        NA,
        NA,
        s[["ci.upper"]] - s[["ci.lower"]],
        s[["estimate"]] - t,
        NA,
        t,
        s[["estimate"]]
      ),
      1L,
      dimnames = list("cate.bartc", readMetrics)
    )
    kinds <- c(kinds, "scalar")
  }
  u <- rd$unit
  units <- list(ite = storedUnit(rd$units$all))
  if (!is.null(rd$units$comparison)) {
    units$ite.comparison <- storedUnit(rd$units$comparison)
    units$ite.noComparison <- storedUnit(rd$units$noComparison)
  }
  m <- interior
  units$ite.interior <- unitReading(
    u$lo90[m],
    u$hi90[m],
    u$lo95[m],
    u$hi95[m],
    u$mean[m],
    tau[m]
  )
  # x_2's groups (a near copy of the sample average and groups of a few
  # units) are read apart, not in the combined reading
  inSet <- grepl("^sub[.]", rownames(sc)) & !grepl("^sub[.]x_2=", rownames(sc))
  sub <- sc[inSet, , drop = FALSE]
  subErr <- sub[, "mean"] - sub[, "truth"]
  units$subgroups <- c(
    cover90 = mean(sub[, "cover90"]),
    cover95 = mean(sub[, "cover95"]),
    coverN95 = mean(sub[, "coverNormal95"]),
    width90 = mean(sub[, "hi90"] - sub[, "lo90"]),
    width95 = mean(sub[, "hi95"] - sub[, "lo95"]),
    err = mean(subErr),
    rmse = sqrt(mean(subErr^2)),
    truth = NA,
    est = NA
  )
  um <- do.call(rbind, units)
  rows[[length(rows) + 1L]] <- um
  kinds <- c(kinds, rep("unit", nrow(um)))
  est <- do.call(rbind, rows)
  ex <- u$excludes95
  wrong <- (ex == 1L & tau < 0) | (ex == -1L & tau > 0)
  full <- arm != "prefix"
  fit <- c(
    band90 = rd$band90,
    bandCollapsed = rd$bandCollapsed,
    wrongSign95 = rd$wrongSign95,
    wrongSignInt = mean(wrong[interior]),
    declared95 = mean(ex != 0L),
    kMedian = rd$k[["median"]],
    kQ10 = rd$k[["q10"]],
    kRhat = rd$k[["rhat"]],
    kEssBulk = rd$k[["essBulk"]],
    kEssTail = rd$k[["essTail"]],
    cateRhat = rd$cateRhat,
    draws = rd$draws,
    seconds = if (full) o$seconds else NA,
    secTrt = if (full) o$phases[1L] else NA,
    secRsp = if (full) o$phases[2L] else NA,
    inBoth = o$inBoth,
    interiorShare = mean(interior),
    lowE = o$lowE,
    finite = rd$finite,
    warnings = length(o$warnings)
  )
  list(est = est, kinds = kinds, fit = fit, excludes = ex)
}

# Checks of one pair against the run's own record; a miss stops the reading.
checkPairInput <- function(mo, so, cell, r, truths, shippedDraws) {
  miss <- character()
  add <- function(ok, what) {
    if (!isTRUE(ok)) miss <<- c(miss, what)
  }
  for (o in list(mo, so)) {
    add(identical(o$cell, cell) && identical(o$rep, as.integer(r)), "label")
    add(identical(o$harness[["commit"]], readHarnessCommit), "harness commit")
    add(identical(unname(o$libId[1L]), o$build), "library stamp")
  }
  add(identical(mo$build, "move") && identical(so$build, "shipped"), "builds")
  add(
    identical(mo$p0, so$p0) &&
      identical(mo$p1, so$p1) &&
      identical(mo$z, so$z) &&
      identical(mo$y, so$y),
    "arms' data differ"
  )
  tr <- truths[truths$cell == cell & truths$rep == r, , drop = FALSE]
  add(nrow(tr) == 1L, "truths row")
  if (nrow(tr) == 1L) {
    add(
      mo$n == tr$n &&
        mo$treated == tr$treated &&
        mo$events == tr$events &&
        sum(mo$z) == tr$treated &&
        sum(mo$y) == tr$events &&
        abs(mo$inBoth - tr$inBoth) < 1e-12 &&
        abs(mean(interiorOf(mo$p0, mo$p1)) - tr$inBoth) < 1e-12 &&
        abs(mean(mo$p1 - mo$p0) - tr$cate) < 1e-9 &&
        identical(is.na(mo$lowE), is.na(tr$lowE)) &&
        (is.na(tr$lowE) || abs(mo$lowE - tr$lowE) < 1e-12),
      "data against truths table"
    )
  }
  ok <- function(o) is.null(o$error) && isTRUE(o$full$finite)
  if (ok(mo) && ok(so)) {
    add(identical(mo$pScore, so$pScore), "propensity scores differ")
    add(mo$full$draws == 500L, "move draws")
    add(so$full$draws == shippedDraws, "shipped draws")
    add(!is.null(so$prefix) && so$prefix$draws == 500L, "prefix draws")
    add(is.null(mo$prefix), "prefix in move")
  }
  if (length(miss)) {
    stop(sprintf("%s r%03d: %s", cell, r, paste(miss, collapse = "; ")))
  }
  invisible(TRUE)
}

# The readings of one pair: rows of est, fits and pairs, or a status row only
# when either fit failed or is not finite (its pair then left out).
extractPair <- function(mo, so) {
  ok <- function(o) is.null(o$error) && isTRUE(o$full$finite)
  status <- data.frame(
    cell = mo$cell,
    rep = mo$rep,
    arm = c("move", "shipped"),
    error = c(!is.null(mo$error), !is.null(so$error)),
    nonFinite = c(
      is.null(mo$error) && !isTRUE(mo$full$finite),
      is.null(so$error) && !isTRUE(so$full$finite)
    ),
    warnings = c(length(mo$warnings), length(so$warnings))
  )
  if (!ok(mo) || !ok(so)) {
    return(list(status = status))
  }
  parts <- strsplit(mo$cell, ":")[[1L]]
  rds <- list(
    move = armReading(mo, "move"),
    shipped = armReading(so, "shipped"),
    prefix = armReading(so, "prefix")
  )
  est <- lapply(names(rds), function(a) {
    e <- rds[[a]]$est
    list(
      meta = data.frame(
        cell = mo$cell,
        set = parts[1L],
        regime = parts[2L],
        rep = mo$rep,
        arm = a,
        estimand = rownames(e),
        kind = rds[[a]]$kinds
      ),
      values = e
    )
  })
  fits <- lapply(names(rds), function(a) {
    data.frame(
      cell = mo$cell,
      set = parts[1L],
      regime = parts[2L],
      rep = mo$rep,
      arm = a,
      t(rds[[a]]$fit)
    )
  })
  dis <- function(a, b) {
    ea <- rds[[a]]$excludes
    eb <- rds[[b]]$excludes
    c(
      disagree95 = mean(ea != eb),
      disagreeExclude95 = mean((ea != 0L) != (eb != 0L)),
      signFlip95 = mean(ea * eb == -1L)
    )
  }
  pairs <- data.frame(
    cell = mo$cell,
    rep = mo$rep,
    comparison = c("move-shipped", "move-prefix"),
    rbind(dis("move", "shipped"), dis("move", "prefix")),
    timeRatio = c(mo$phases[2L] / so$phases[2L], NA)
  )
  list(status = status, est = est, fits = fits, pairs = pairs)
}

bindExtracts <- function(xs) {
  est <- unlist(lapply(xs, `[[`, "est"), recursive = FALSE)
  meta <- do.call(rbind, lapply(est, `[[`, "meta"))
  values <- do.call(rbind, lapply(est, `[[`, "values"))
  rownames(meta) <- NULL
  rownames(values) <- NULL
  estDf <- cbind(meta, as.data.frame(values))
  fits <- do.call(rbind, unlist(lapply(xs, `[[`, "fits"), recursive = FALSE))
  for (v in c("band90", "bandCollapsed", "finite")) {
    fits[[v]] <- as.logical(fits[[v]])
  }
  list(
    est = estDf,
    fits = fits,
    pairs = do.call(rbind, lapply(xs, `[[`, "pairs")),
    status = do.call(rbind, lapply(xs, `[[`, "status"))
  )
}

fitPath <- function(fitsDir, build, cell, r) {
  file.path(
    fitsDir,
    build,
    sub(":", "_", cell, fixed = TRUE),
    sprintf("r%03d.rds", as.integer(r))
  )
}

runExtract <- function(fitsDir, truthsPath, ratiosPath, out) {
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  truths <- readRDS(truthsPath)
  ratios <- readRDS(ratiosPath)
  failedFiles <- list.files(fitsDir, "[.]failed[.]rds$", recursive = TRUE)
  xs <- list()
  md5s <- list()
  for (cell in kfixCells) {
    sd <- ratios$shippedDraws[ratios$cell == cell]
    for (r in readReps) {
      mo <- readRDS(fitPath(fitsDir, "move", cell, r))
      so <- readRDS(fitPath(fitsDir, "shipped", cell, r))
      checkPairInput(mo, so, cell, r, truths, sd)
      md5s[[length(md5s) + 1L]] <- paste(mo$harness, collapse = " ")
      md5s[[length(md5s) + 1L]] <- paste(so$harness, collapse = " ")
      xs[[length(xs) + 1L]] <- extractPair(mo, so)
    }
    cat(cell, "read\n")
  }
  x <- bindExtracts(xs)
  x$meta <- list(
    fitsDir = normalizePath(fitsDir),
    files = 2L * length(xs),
    failedFiles = failedFiles,
    harness = unique(unlist(md5s)),
    truthsMd5 = unname(tools::md5sum(truthsPath)),
    ratiosMd5 = unname(tools::md5sum(ratiosPath)),
    ratios = ratios,
    truthsRows = nrow(truths),
    read = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
    r = R.version.string
  )
  if (length(x$meta$harness) != 1L) {
    stop("the fits carry more than one harness manifest")
  }
  saveRDS(x, file.path(out, "extract.rds"))
  cat(
    "extract:",
    x$meta$files,
    "files,",
    nrow(x$est),
    "estimand rows; truths md5",
    x$meta$truthsMd5,
    "ratios md5",
    x$meta$ratiosMd5,
    "\n"
  )
  invisible(x)
}

## ------------------------------------------------------------ summaries

seMean <- function(x) stats::sd(x) / sqrt(length(x))

isCover <- function(metric) startsWith(metric, "cover")

# Per cell, arm and estimand: each metric's estimate and Monte Carlo SE.
armSummary <- function(est) {
  key <- paste(est$cell, est$arm, est$estimand, sep = "|")
  out <- lapply(split(est, key), function(g) {
    kind <- g$kind[1L]
    res <- list()
    for (mt in c("cover90", "cover95", "coverN95", "width90", "width95")) {
      x <- g[[mt]][!is.na(g[[mt]])]
      if (!length(x)) {
        next
      }
      p <- mean(x)
      se <- if (kind == "scalar" && isCover(mt)) {
        sqrt(p * (1 - p) / length(x))
      } else {
        seMean(x)
      }
      res[[mt]] <- c(length(x), p, se)
    }
    e <- g$err
    n <- length(e)
    res$bias <- c(n, mean(e), seMean(e))
    if (kind == "scalar") {
      mse <- mean(e^2)
      seMse <- sqrt(sum((e^2 - mse)^2) / (n * (n - 1)))
      res$rmse <- c(n, sqrt(mse), seMse / (2 * sqrt(mse)))
    } else {
      res$rmse <- c(n, mean(g$rmse), seMean(g$rmse))
    }
    data.frame(
      cell = g$cell[1L],
      arm = g$arm[1L],
      estimand = g$estimand[1L],
      kind = kind,
      metric = names(res),
      n = vapply(res, `[`, 0, 1L),
      estimate = vapply(res, `[`, 0, 2L),
      mcse = vapply(res, `[`, 0, 3L)
    )
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out
}

# A metric's per-fit value: coverage, lengths and bias as stored; for a
# unit-level estimand the fit's RMSE; for a one-value estimand the squared
# error (its mean is the MSE).
fitValue <- function(d, metric, kind) {
  if (metric == "bias") {
    return(d$err)
  }
  if (metric == "rmse") {
    return(if (kind == "scalar") d$err^2 else d$rmse)
  }
  d[[metric]]
}

# The pooled estimates' SE: the replication the unit across cells.
clusterSe <- function(value, rep) {
  v <- tapply(value, rep, mean, na.rm = TRUE)
  v <- v[is.finite(v)]
  stats::sd(v) / sqrt(length(v))
}

pooledArmSummary <- function(est, cellSummary) {
  rows <- list()
  for (e in readPooled) {
    for (a in readArms) {
      g <- est[est$estimand == e & est$arm == a, ]
      if (!nrow(g) || length(unique(g$cell)) != length(unique(est$cell))) {
        next
      }
      kind <- g$kind[1L]
      cs <- cellSummary[
        cellSummary$estimand == e & cellSummary$arm == a,
      ]
      for (mt in unique(cs$metric)) {
        ci <- cs[cs$metric == mt, ]
        se <- if (mt == "rmse" && kind == "scalar") {
          NA # from the bootstrap
        } else {
          clusterSe(fitValue(g, mt, kind), g$rep)
        }
        rows[[length(rows) + 1L]] <- data.frame(
          cell = "pooled",
          arm = a,
          estimand = e,
          kind = kind,
          metric = mt,
          n = sum(ci$n),
          estimate = mean(ci$estimate),
          mcse = se
        )
      }
    }
  }
  do.call(rbind, rows)
}

# A paired difference of two 0/1 indicators over n pairs: the discordant
# counts (only x holds, only y holds) and an exact interval for the
# difference conditional on the d discordant pairs (McNemar-type): only x
# holds in a discordant pair with probability q, the difference is
# d / n (2 q - 1), and q's Clopper-Pearson 95 percent interval maps to it. No
# discordant pair: no interval.
exactPaired <- function(x, y) {
  ok <- !is.na(x) & !is.na(y)
  x <- x[ok] == 1
  y <- y[ok] == 1
  n <- length(x)
  onlyX <- sum(x & !y)
  onlyY <- sum(!x & y)
  d <- onlyX + onlyY
  if (!d) {
    return(c(onlyA = onlyX, onlyB = onlyY, exactLo = NA, exactHi = NA))
  }
  q <- stats::binom.test(onlyX, d)$conf.int
  c(
    onlyA = onlyX,
    onlyB = onlyY,
    exactLo = d / n * (2 * q[1L] - 1),
    exactHi = d / n * (2 * q[2L] - 1)
  )
}

pairedMetrics <- c(
  "cover90",
  "cover95",
  "coverN95",
  "width90",
  "width95",
  "bias",
  "rmse"
)

# Paired differences a minus b, per cell and pooled: the mean over
# replications of the difference of the per-fit values (for a one-value
# estimand's rmse, the difference of squared errors: an MSE difference).
pairedSummary <- function(est, a, b) {
  keys <- c("cell", "set", "regime", "rep", "estimand", "kind")
  m <- merge(
    est[est$arm == a, ],
    est[est$arm == b, ],
    by = keys,
    suffixes = c(".a", ".b")
  )
  side <- function(g, s) {
    x <- g[, paste0(c(readMetrics), s)]
    names(x) <- readMetrics
    x
  }
  rows <- list()
  nCells <- length(unique(est$cell))
  for (e in unique(m$estimand)) {
    ge <- m[m$estimand == e, ]
    kind <- ge$kind[1L]
    diffs <- lapply(pairedMetrics, function(mt) {
      fitValue(side(ge, ".a"), mt, kind) - fitValue(side(ge, ".b"), mt, kind)
    })
    names(diffs) <- pairedMetrics
    for (mt in pairedMetrics) {
      d <- diffs[[mt]]
      if (all(is.na(d))) {
        next
      }
      label <- if (mt == "rmse" && kind == "scalar") "mse" else mt
      per <- tapply(d, ge$cell, function(v) {
        v <- v[!is.na(v)]
        c(length(v), mean(v), seMean(v))
      })
      binary <- kind == "scalar" && isCover(mt)
      ex <- list()
      for (cl in names(per)) {
        i <- ge$cell == cl
        ex[[cl]] <- if (binary) {
          exactPaired(ge[[paste0(mt, ".a")]][i], ge[[paste0(mt, ".b")]][i])
        } else {
          c(onlyA = NA, onlyB = NA, exactLo = NA, exactHi = NA)
        }
        rows[[length(rows) + 1L]] <- data.frame(
          cell = cl,
          comparison = paste(a, b, sep = "-"),
          estimand = e,
          kind = kind,
          metric = label,
          n = per[[cl]][1L],
          diff = per[[cl]][2L],
          mcse = per[[cl]][3L],
          t(ex[[cl]])
        )
      }
      if (e %in% readPooled && length(per) == nCells) {
        # pooled: the summed discordant counts; the interval is the Wald one
        # with the replication as the unit (an exact interval over the summed
        # counts would take the cells' pairs as independent)
        rows[[length(rows) + 1L]] <- data.frame(
          cell = "pooled",
          comparison = paste(a, b, sep = "-"),
          estimand = e,
          kind = kind,
          metric = label,
          n = sum(vapply(per, `[`, 0, 1L)),
          diff = mean(vapply(per, `[`, 0, 2L)),
          mcse = clusterSe(d, ge$rep),
          onlyA = sum(vapply(ex, `[[`, 0, "onlyA")),
          onlyB = sum(vapply(ex, `[[`, 0, "onlyB")),
          exactLo = NA,
          exactHi = NA
        )
      }
    }
  }
  out <- do.call(rbind, rows)
  out$lo <- out$diff - stats::qnorm(0.975) * out$mcse
  out$hi <- out$diff + stats::qnorm(0.975) * out$mcse
  rownames(out) <- NULL
  out
}

# RMSE of each arm, their ratio a over b and difference a minus b, with
# bootstrap SEs and percentile intervals: replications resampled with
# replacement, one resample of replications for every cell. A one-value
# estimand's RMSE is the root mean squared error over replications; a
# unit-level estimand's is the mean over fits of each fit's RMSE.
rmseBoot <- function(est, a, b) {
  keys <- c("cell", "rep", "estimand", "kind")
  m <- merge(
    est[est$arm == a, c(keys, "err", "rmse")],
    est[est$arm == b, c(keys, "err", "rmse")],
    by = keys,
    suffixes = c(".a", ".b")
  )
  reps <- sort(unique(m$rep))
  R <- length(reps)
  set.seed(readSeed)
  idx <- matrix(
    sample.int(R, readBootstraps * R, replace = TRUE),
    readBootstraps
  )
  nCells <- length(unique(est$cell))
  stat <- function(v, kind) {
    if (kind == "scalar") {
      list(
        point = sqrt(mean(v^2, na.rm = TRUE)),
        boot = sqrt(rowMeans(matrix(v[idx]^2, readBootstraps), na.rm = TRUE))
      )
    } else {
      list(
        point = mean(v, na.rm = TRUE),
        boot = rowMeans(matrix(v[idx], readBootstraps), na.rm = TRUE)
      )
    }
  }
  q <- function(v) {
    stats::quantile(v, c(0.025, 0.975), names = FALSE, na.rm = TRUE)
  }
  sdOf <- function(v) stats::sd(v, na.rm = TRUE)
  row <- function(cl, e, kind, n, sa, sb) {
    ratio <- sa$boot / sb$boot
    diff <- sa$boot - sb$boot
    data.frame(
      cell = cl,
      comparison = paste(a, b, sep = "-"),
      estimand = e,
      kind = kind,
      n = n,
      rmseA = sa$point,
      seA = sdOf(sa$boot),
      rmseB = sb$point,
      seB = sdOf(sb$boot),
      ratio = sa$point / sb$point,
      ratioSe = sdOf(ratio),
      ratioLo = q(ratio)[1L],
      ratioHi = q(ratio)[2L],
      diff = sa$point - sb$point,
      diffSe = sdOf(diff),
      diffLo = q(diff)[1L],
      diffHi = q(diff)[2L]
    )
  }
  rows <- list()
  for (e in unique(m$estimand)) {
    ge <- m[m$estimand == e, ]
    kind <- ge$kind[1L]
    col <- if (kind == "scalar") "err" else "rmse"
    pa <- list()
    pb <- list()
    for (cl in unique(ge$cell)) {
      g <- ge[ge$cell == cl, ]
      va <- vb <- rep(NA_real_, R)
      va[match(g$rep, reps)] <- g[[paste0(col, ".a")]]
      vb[match(g$rep, reps)] <- g[[paste0(col, ".b")]]
      sa <- stat(va, kind)
      sb <- stat(vb, kind)
      pa[[cl]] <- sa
      pb[[cl]] <- sb
      rows[[length(rows) + 1L]] <- row(cl, e, kind, nrow(g), sa, sb)
    }
    if (e %in% readPooled && length(pa) == nCells) {
      avg <- function(L) {
        list(
          point = mean(vapply(L, `[[`, 0, "point")),
          boot = rowMeans(do.call(cbind, lapply(L, `[[`, "boot")))
        )
      }
      rows[[length(rows) + 1L]] <- row(
        "pooled",
        e,
        kind,
        nrow(ge),
        avg(pa),
        avg(pb)
      )
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# The pooled one-value RMSEs' SEs, taken from the bootstrap.
fillPooledRmse <- function(arms, boots) {
  for (i in which(
    arms$cell == "pooled" & arms$metric == "rmse" & arms$kind == "scalar"
  )) {
    b <- boots[
      boots$cell == "pooled" &
        boots$estimand == arms$estimand[i] &
        boots$comparison == "move-shipped",
    ]
    if (arms$arm[i] == "prefix") {
      b <- boots[
        boots$cell == "pooled" &
          boots$estimand == arms$estimand[i] &
          boots$comparison == "move-prefix",
      ]
    }
    if (nrow(b) == 1L) {
      arms$mcse[i] <- if (arms$arm[i] == "move") b$seA else b$seB
    }
  }
  arms
}

# Everything that is a mean of estimand rows: per arm, paired, RMSE ratios.
estimandTables <- function(est) {
  arms <- armSummary(est)
  arms <- rbind(arms, pooledArmSummary(est, arms))
  paired <- do.call(
    rbind,
    lapply(readComparisons, function(p) pairedSummary(est, p[1L], p[2L]))
  )
  boots <- do.call(
    rbind,
    lapply(readComparisons, function(p) rmseBoot(est, p[1L], p[2L]))
  )
  arms <- fillPooledRmse(arms, boots)
  list(arms = arms, paired = paired, rmse = boots)
}

# The pooled band rate (the mean of the cell rates) resampled with the
# replication as the unit: replications drawn with replacement, one draw of
# replications for every cell.
bandPooledBoot <- function(f) {
  cells <- unique(f$cell)
  reps <- sort(unique(f$rep))
  held <- matrix(NA_real_, length(reps), length(cells))
  held[cbind(match(f$rep, reps), match(f$cell, cells))] <- f$band90
  set.seed(readSeed)
  idx <- matrix(
    sample.int(length(reps), readBootstraps * length(reps), replace = TRUE),
    readBootstraps
  )
  boot <- rowMeans(vapply(
    seq_along(cells),
    function(j) rowMeans(matrix(held[idx, j], readBootstraps), na.rm = TRUE),
    numeric(readBootstraps)
  ))
  c(
    se = stats::sd(boot),
    lo = stats::quantile(boot, 0.025, names = FALSE),
    hi = stats::quantile(boot, 0.975, names = FALSE)
  )
}

# Per arm: the band rate with its interval, exact binomial per cell and a
# bootstrap over replications pooled.
bandTable <- function(fits) {
  rows <- list()
  for (cl in c(cellsIn(fits$cell), "pooled")) {
    for (a in readArms) {
      f <- fits[fits$arm == a & (cl == "pooled" | fits$cell == cl), ]
      if (!nrow(f)) {
        next
      }
      x <- sum(f$band90)
      if (cl == "pooled") {
        b <- bandPooledBoot(f)
        rate <- mean(tapply(f$band90, f$cell, mean))
        ci <- b[c("lo", "hi")]
        se <- b[["se"]]
        method <- "bootstrap over replications"
      } else {
        rate <- x / nrow(f)
        ci <- stats::binom.test(x, nrow(f))$conf.int
        se <- sqrt(rate * (1 - rate) / nrow(f))
        method <- "exact binomial"
      }
      rows[[length(rows) + 1L]] <- data.frame(
        cell = cl,
        arm = a,
        fits = nrow(f),
        held = x,
        rate = rate,
        mcse = se,
        lo = ci[[1L]],
        hi = ci[[2L]],
        interval = method,
        collapsed = mean(f$bandCollapsed)
      )
    }
  }
  do.call(rbind, rows)
}

# The band's paired difference, first arm minus second, per cell and pooled:
# discordant counts, the Wald SE (pooled: the replication the unit) and per
# cell the exact interval conditional on the discordant pairs.
bandPaired <- function(fits) {
  rows <- list()
  for (p in readComparisons) {
    m <- merge(
      fits[fits$arm == p[1L], c("cell", "rep", "band90")],
      fits[fits$arm == p[2L], c("cell", "rep", "band90")],
      by = c("cell", "rep"),
      suffixes = c(".a", ".b")
    )
    m$d <- m$band90.a - m$band90.b
    cells <- cellsIn(m$cell)
    ex <- list()
    for (cl in cells) {
      g <- m[m$cell == cl, ]
      ex[[cl]] <- exactPaired(g$band90.a, g$band90.b)
      rows[[length(rows) + 1L]] <- data.frame(
        cell = cl,
        comparison = paste(p, collapse = "-"),
        n = nrow(g),
        diff = mean(g$d),
        mcse = seMean(g$d),
        t(ex[[cl]])
      )
    }
    rows[[length(rows) + 1L]] <- data.frame(
      cell = "pooled",
      comparison = paste(p, collapse = "-"),
      n = nrow(m),
      diff = mean(tapply(m$d, m$cell, mean)),
      mcse = clusterSe(m$d, m$rep),
      onlyA = sum(vapply(ex, `[[`, 0, "onlyA")),
      onlyB = sum(vapply(ex, `[[`, 0, "onlyB")),
      exactLo = NA,
      exactHi = NA
    )
  }
  out <- do.call(rbind, rows)
  out$lo <- out$diff - stats::qnorm(0.975) * out$mcse
  out$hi <- out$diff + stats::qnorm(0.975) * out$mcse
  out
}

# Wrong-sign declarations (all units and interior units), the share of units
# declared, per arm with SEs and paired; the samplers' disagreement shares.
declarationTables <- function(fits, pairs) {
  cells <- c(cellsIn(fits$cell), "pooled")
  per <- list()
  for (cl in cells) {
    for (a in readArms) {
      f <- fits[fits$arm == a & (cl == "pooled" | fits$cell == cl), ]
      for (v in c("wrongSign95", "wrongSignInt", "declared95")) {
        per[[length(per) + 1L]] <- data.frame(
          cell = cl,
          arm = a,
          metric = v,
          n = nrow(f),
          estimate = if (cl == "pooled") {
            mean(tapply(f[[v]], f$cell, mean))
          } else {
            mean(f[[v]])
          },
          mcse = if (cl == "pooled") {
            clusterSe(f[[v]], f$rep)
          } else {
            seMean(f[[v]])
          }
        )
      }
    }
  }
  per <- do.call(rbind, per)
  dif <- list()
  for (p in readComparisons) {
    ma <- fits[fits$arm == p[1L], ]
    mb <- fits[fits$arm == p[2L], ]
    mm <- merge(ma, mb, by = c("cell", "rep"), suffixes = c(".a", ".b"))
    for (v in c("wrongSign95", "wrongSignInt", "declared95")) {
      d <- mm[[paste0(v, ".a")]] - mm[[paste0(v, ".b")]]
      for (cl in cells) {
        s <- if (cl == "pooled") rep(TRUE, length(d)) else mm$cell == cl
        dif[[length(dif) + 1L]] <- data.frame(
          cell = cl,
          comparison = paste(p, collapse = "-"),
          metric = v,
          n = sum(s),
          diff = if (cl == "pooled") {
            mean(tapply(d, mm$cell, mean))
          } else {
            mean(d[s])
          },
          mcse = if (cl == "pooled") clusterSe(d, mm$rep) else seMean(d[s])
        )
      }
    }
    pp <- pairs[pairs$comparison == paste(p, collapse = "-"), ]
    for (v in c("disagree95", "disagreeExclude95", "signFlip95")) {
      for (cl in cells) {
        s <- if (cl == "pooled") rep(TRUE, nrow(pp)) else pp$cell == cl
        dif[[length(dif) + 1L]] <- data.frame(
          cell = cl,
          comparison = paste(p, collapse = "-"),
          metric = v,
          n = sum(s),
          diff = if (cl == "pooled") {
            mean(tapply(pp[[v]], pp$cell, mean))
          } else {
            mean(pp[[v]][s])
          },
          mcse = if (cl == "pooled") {
            clusterSe(pp[[v]], pp$rep)
          } else {
            seMean(pp[[v]][s])
          }
        )
      }
    }
  }
  dif <- do.call(rbind, dif)
  dif$lo <- dif$diff - stats::qnorm(0.975) * dif$mcse
  dif$hi <- dif$diff + stats::qnorm(0.975) * dif$mcse
  list(perArm = per, paired = dif)
}

timeTable <- function(fits, pairs, ratios) {
  rows <- list()
  for (cl in cellsIn(fits$cell)) {
    fm <- fits[fits$cell == cl & fits$arm == "move", ]
    fs <- fits[fits$cell == cl & fits$arm == "shipped", ]
    pr <- pairs[pairs$cell == cl & pairs$comparison == "move-shipped", ]
    rt <- ratios[ratios$cell == cl, ]
    rows[[length(rows) + 1L]] <- data.frame(
      cell = cl,
      pairs = nrow(pr),
      drawsMove = stats::median(fm$draws),
      drawsShipped = stats::median(fs$draws),
      r = rt$r,
      secondsMove = stats::median(fm$seconds),
      secondsShipped = stats::median(fs$seconds),
      meanSecondsMove = mean(fm$seconds),
      meanSecondsShipped = mean(fs$seconds),
      outcomeMove = stats::median(fm$secRsp),
      outcomeShipped = stats::median(fs$secRsp),
      propensityMove = stats::median(fm$secTrt),
      propensityShipped = stats::median(fs$secTrt),
      timeRatio = stats::median(pr$timeRatio),
      timeRatioQ10 = stats::quantile(pr$timeRatio, 0.1, names = FALSE),
      timeRatioQ90 = stats::quantile(pr$timeRatio, 0.9, names = FALSE)
    )
  }
  do.call(rbind, rows)
}

convergenceTable <- function(fits) {
  rows <- list()
  q <- function(v, p) stats::quantile(v, p, names = FALSE)
  for (cl in c(cellsIn(fits$cell), "pooled")) {
    for (a in readArms) {
      f <- fits[fits$arm == a & (cl == "pooled" | fits$cell == cl), ]
      rows[[length(rows) + 1L]] <- data.frame(
        cell = cl,
        arm = a,
        fits = nrow(f),
        kRhatMedian = stats::median(f$kRhat),
        kRhatQ90 = q(f$kRhat, 0.9),
        kRhatMax = max(f$kRhat),
        kRhatOver101 = mean(f$kRhat > 1.01),
        kRhatOver105 = mean(f$kRhat > 1.05),
        kEssBulkMedian = stats::median(f$kEssBulk),
        kEssBulkQ10 = q(f$kEssBulk, 0.1),
        kEssBulkMin = min(f$kEssBulk),
        kEssTailMedian = stats::median(f$kEssTail),
        kEssTailQ10 = q(f$kEssTail, 0.1),
        kEssTailMin = min(f$kEssTail),
        cateRhatMedian = stats::median(f$cateRhat),
        cateRhatQ90 = q(f$cateRhat, 0.9),
        cateRhatMax = max(f$cateRhat),
        cateRhatOver101 = mean(f$cateRhat > 1.01),
        cateRhatOver105 = mean(f$cateRhat > 1.05)
      )
    }
  }
  do.call(rbind, rows)
}

failureTable <- function(status, failedFiles) {
  rows <- lapply(c(cellsIn(status$cell), "pooled"), function(cl) {
    s <- if (cl == "pooled") status else status[status$cell == cl, ]
    do.call(
      rbind,
      lapply(c("move", "shipped"), function(a) {
        sa <- s[s$arm == a, ]
        data.frame(
          cell = cl,
          arm = a,
          fits = nrow(sa),
          errors = sum(sa$error),
          nonFinite = sum(sa$nonFinite),
          warnings = sum(sa$warnings),
          failedCheckFiles = if (cl == "pooled") {
            sum(grepl(paste0("^", a, "/"), failedFiles))
          } else {
            sum(grepl(
              paste0("^", a, "/", sub(":", "_", cl, fixed = TRUE), "/"),
              failedFiles
            ))
          }
        )
      })
    )
  })
  do.call(rbind, rows)
}

# What the study reaches: each fit's posterior median of k, per cell and arm,
# and the interior shares.
premiseTable <- function(fits) {
  rows <- list()
  q <- function(v, p) stats::quantile(v, p, names = FALSE)
  for (cl in cellsIn(fits$cell)) {
    for (a in readArms) {
      f <- fits[fits$cell == cl & fits$arm == a, ]
      rows[[length(rows) + 1L]] <- data.frame(
        cell = cl,
        arm = a,
        fits = nrow(f),
        kMedian = stats::median(f$kMedian),
        kQ10 = q(f$kMedian, 0.1),
        kQ90 = q(f$kMedian, 0.9),
        kUnder1 = sum(f$kMedian < 1),
        kLowestQ10 = min(f$kQ10),
        interiorMedian = stats::median(f$interiorShare),
        interiorQ10 = q(f$interiorShare, 0.1),
        interiorMin = min(f$interiorShare)
      )
    }
  }
  do.call(rbind, rows)
}

# The descriptive logistic mixed model of the average effects' coverage:
# the sampler fixed, the cell random (move and shipped only).
mixedModelTable <- function(est) {
  rows <- list()
  for (e in c("cate", "catt", "catc")) {
    for (mt in c("cover90", "cover95")) {
      g <- est[est$estimand == e & est$arm %in% c("move", "shipped"), ]
      g$cover <- g[[mt]]
      g$arm <- factor(g$arm, levels = c("shipped", "move"))
      msgs <- character()
      fit <- withCallingHandlers(
        lme4::glmer(
          cover ~ arm + (1 | cell),
          data = g,
          family = stats::binomial
        ),
        warning = function(w) {
          msgs <<- c(msgs, conditionMessage(w))
          invokeRestart("muffleWarning")
        },
        message = function(m) {
          msgs <<- c(msgs, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      )
      cf <- summary(fit)$coefficients
      vc <- as.data.frame(lme4::VarCorr(fit))
      b <- cf["armmove", "Estimate"]
      se <- cf["armmove", "Std. Error"]
      rows[[length(rows) + 1L]] <- data.frame(
        estimand = e,
        level = mt,
        fits = nrow(g),
        intercept = cf["(Intercept)", "Estimate"],
        interceptSe = cf["(Intercept)", "Std. Error"],
        moveLogOdds = b,
        moveSe = se,
        moveOddsRatio = exp(b),
        moveOrLo = exp(b - stats::qnorm(0.975) * se),
        moveOrHi = exp(b + stats::qnorm(0.975) * se),
        cellSd = vc$sdcor[vc$grp == "cell"],
        singular = lme4::isSingular(fit),
        notes = paste(unique(msgs), collapse = " | ")
      )
    }
  }
  do.call(rbind, rows)
}

# All tables from an extract; sens restricts nothing, the sensitivity
# readings are made from subsets.
readTables <- function(x) {
  est <- x$est
  fits <- x$fits
  main <- estimandTables(est)
  # sensitivity 1: data sets under half interior dropped, both arms
  satur <- unique(fits[fits$inBoth < 0.5, c("cell", "rep")])
  keep <- !paste(est$cell, est$rep) %in% paste(satur$cell, satur$rep)
  s1 <- estimandTables(est[keep, ])
  # sensitivity 3: setting 25 split at the median low-propensity share
  ai <- fits[fits$set == "acicIncomplete" & fits$arm == "move", ]
  lowE <- tapply(ai$lowE, ai$rep, unique)
  med <- stats::median(lowE)
  lowReps <- as.integer(names(lowE)[lowE <= med])
  s3 <- lapply(c(low = TRUE, high = FALSE), function(lo) {
    sel <- est$set == "acicIncomplete" &
      (if (lo) est$rep %in% lowReps else !est$rep %in% lowReps)
    t <- estimandTables(est[sel, ])
    t$arms <- t$arms[t$arms$cell != "pooled", ]
    t$paired <- t$paired[t$paired$cell != "pooled", ]
    t$rmse <- t$rmse[t$rmse$cell != "pooled", ]
    t
  })
  list(
    main = main,
    sens1 = s1,
    sens1Dropped = satur,
    sens3 = s3,
    sens3Median = med,
    sens3Reps = c(low = length(lowReps), high = length(lowE) - length(lowReps)),
    band = bandTable(fits),
    bandPaired = bandPaired(fits),
    declarations = declarationTables(fits, x$pairs),
    time = timeTable(fits, x$pairs, x$meta$ratios),
    convergence = convergenceTable(fits),
    failures = failureTable(x$status, x$meta$failedFiles),
    premise = premiseTable(fits),
    mixed = mixedModelTable(est),
    meta = x$meta
  )
}

## ---------------------------------------------------------- crosscheck

# A second path to three headline numbers per cell and arm, from the stored
# per-unit summaries alone, apart from the extraction above: individual-effect
# 90 percent coverage and RMSE (each a mean over fits) and the CATE's RMSE
# over replications, the CATE's posterior mean taken as the mean of the units'
# posterior means. Each fit's recomputed individual-effect readings are also
# held against its stored ones.
crossValues <- function(fitsDir, cells, reps) {
  rows <- list()
  for (cl in cells) {
    for (build in c("move", "shipped")) {
      for (r in reps) {
        o <- readRDS(fitPath(fitsDir, build, cl, r))
        if (!is.null(o$error) || !isTRUE(o$full$finite)) {
          next
        }
        tau <- o$p1 - o$p0
        for (arm in if (build == "move") "move" else c("shipped", "prefix")) {
          rd <- if (arm == "prefix") o$prefix else o$full
          u <- rd$unit
          c90 <- mean(u$lo90 <= tau & tau <= u$hi90)
          rm <- sqrt(mean((u$mean - tau)^2))
          stored <- rd$units$all
          if (
            abs(c90 - stored[["cover90"]]) > 1e-12 ||
              abs(rm - stored[["rmse"]]) > 1e-12
          ) {
            stop(sprintf(
              "%s %s r%03d: stored per-fit reading differs",
              cl,
              arm,
              r
            ))
          }
          rows[[length(rows) + 1L]] <- c(
            rep = r,
            c90 = c90,
            rmse = rm,
            cateErr = mean(u$mean) - mean(tau)
          )
          names(rows)[length(rows)] <- paste(cl, arm, sep = "|")
        }
      }
    }
  }
  key <- names(rows)
  v <- do.call(rbind, rows)
  out <- lapply(split(seq_len(nrow(v)), key), function(i) {
    w <- v[i, , drop = FALSE]
    c(
      iteCover90 = mean(w[, "c90"]),
      iteRmse = mean(w[, "rmse"]),
      cateRmse = sqrt(mean(w[, "cateErr"]^2))
    )
  })
  parts <- do.call(rbind, strsplit(names(out), "|", fixed = TRUE))
  data.frame(
    cell = parts[, 1L],
    arm = parts[, 2L],
    do.call(rbind, out),
    row.names = NULL
  )
}

crossCompare <- function(cross, arms) {
  get <- function(cl, a, e, mt) {
    arms$estimate[
      arms$cell == cl & arms$arm == a & arms$estimand == e & arms$metric == mt
    ]
  }
  cross$readIteCover90 <- mapply(get, cross$cell, cross$arm, "ite", "cover90")
  cross$readIteRmse <- mapply(get, cross$cell, cross$arm, "ite", "rmse")
  cross$readCateRmse <- mapply(get, cross$cell, cross$arm, "cate", "rmse")
  cross$maxAbsDiff <- pmax(
    abs(cross$iteCover90 - cross$readIteCover90),
    abs(cross$iteRmse - cross$readIteRmse),
    abs(cross$cateRmse - cross$readCateRmse)
  )
  cross
}

runCrosscheck <- function(fitsDir, out, cells = kfixCells, reps = readReps) {
  tabs <- readRDS(file.path(out, "tables.rds"))
  cross <- crossCompare(
    crossValues(fitsDir, cells, reps),
    tabs$main$arms
  )
  utils::write.csv(cross, file.path(out, "crosscheck.csv"), row.names = FALSE)
  worst <- max(cross$maxAbsDiff)
  cat(
    "crosscheck:",
    nrow(cross),
    "cell-arm rows, largest difference",
    format(worst, digits = 3),
    "\n"
  )
  if (!is.finite(worst) || worst > 1e-9) {
    stop("crosscheck: the second path misses the reading")
  }
  invisible(cross)
}

## ------------------------------------------------------------- output

fmt <- function(x, d) {
  ifelse(is.na(x), "", formatC(x, format = "f", digits = d))
}
# An SE that rounds to 0 at the estimate's digits is printed to 1 significant
# digit.
fmtSe <- function(x, se, d) {
  s <- ifelse(
    !is.na(se) & se > 0 & se < 0.5 * 10^-d,
    formatC(se, format = "e", digits = 0L),
    fmt(se, d)
  )
  ifelse(is.na(x), "", paste0(fmt(x, d), " (", s, ")"))
}
digitsOf <- function(metric) if (isCover(metric)) 3L else 4L

mdTable <- function(df) {
  c(
    paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1L, function(r) paste0("| ", paste(r, collapse = " | "), " |"))
  )
}

cellOrder <- function(cells) {
  c(cellsIn(cells), if ("pooled" %in% cells) "pooled")
}

# One estimand's table for a comparison: per arm (MCSE) and the paired
# difference (MCSE) for each metric; RMSE with the ratio and its bootstrap
# interval.
estimandMd <- function(t, e, a, b, metrics) {
  cmp <- paste(a, b, sep = "-")
  arms <- t$arms[t$arms$estimand == e, ]
  pr <- t$paired[t$paired$estimand == e & t$paired$comparison == cmp, ]
  bt <- t$rmse[t$rmse$estimand == e & t$rmse$comparison == cmp, ]
  cells <- cellOrder(unique(arms$cell))
  df <- data.frame(cell = cells, n = "")
  for (cl in cells) {
    df$n[df$cell == cl] <- max(arms$n[arms$cell == cl & arms$arm == a])
  }
  for (mt in metrics) {
    d <- digitsOf(mt)
    one <- function(arm) {
      vapply(
        cells,
        function(cl) {
          r <- arms[arms$cell == cl & arms$arm == arm & arms$metric == mt, ]
          if (nrow(r)) fmtSe(r$estimate, r$mcse, d) else ""
        },
        ""
      )
    }
    if (mt == "rmse") {
      df[[paste("rmse", a)]] <- vapply(
        cells,
        function(cl) {
          r <- bt[bt$cell == cl, ]
          if (nrow(r)) fmtSe(r$rmseA, r$seA, 4L) else ""
        },
        ""
      )
      df[[paste("rmse", b)]] <- vapply(
        cells,
        function(cl) {
          r <- bt[bt$cell == cl, ]
          if (nrow(r)) fmtSe(r$rmseB, r$seB, 4L) else ""
        },
        ""
      )
      df[["rmse diff (boot se)"]] <- vapply(
        cells,
        function(cl) {
          r <- bt[bt$cell == cl, ]
          if (nrow(r)) fmtSe(r$diff, r$diffSe, 4L) else ""
        },
        ""
      )
      df[["rmse ratio [95% boot]"]] <- vapply(
        cells,
        function(cl) {
          r <- bt[bt$cell == cl, ]
          if (!nrow(r)) {
            return("")
          }
          sprintf(
            "%s [%s, %s]",
            fmt(r$ratio, 3L),
            fmt(r$ratioLo, 3L),
            fmt(r$ratioHi, 3L)
          )
        },
        ""
      )
      next
    }
    df[[paste(mt, a)]] <- one(a)
    df[[paste(mt, b)]] <- one(b)
    df[[paste(mt, "diff")]] <- vapply(
      cells,
      function(cl) {
        r <- pr[pr$cell == cl & pr$metric == mt, ]
        if (nrow(r)) fmtSe(r$diff, r$mcse, d) else ""
      },
      ""
    )
    if (isCover(mt) && any(!is.na(pr$onlyA[pr$metric == mt]))) {
      df[[paste(mt, "discordant [exact]")]] <- vapply(
        cells,
        function(cl) {
          r <- pr[pr$cell == cl & pr$metric == mt, ]
          if (nrow(r)) discordantText(r) else ""
        },
        ""
      )
    }
  }
  mdTable(df)
}

# Discordant counts, first arm only / second arm only, and the exact
# conditional interval; pooled rows carry the counts alone.
discordantText <- function(r) {
  if (is.na(r$onlyA)) {
    return("")
  }
  counts <- sprintf("%d/%d", as.integer(r$onlyA), as.integer(r$onlyB))
  if (r$cell == "pooled") {
    return(counts)
  }
  if (is.na(r$exactLo)) {
    return(paste(counts, "[none discordant]"))
  }
  sprintf("%s [%s, %s]", counts, fmt(r$exactLo, 3L), fmt(r$exactHi, 3L))
}

estimandsOf <- function(t) {
  e <- unique(t$arms$estimand)
  lead <- c(
    "ite",
    "ite.interior",
    "ite.comparison",
    "ite.noComparison",
    "subgroups",
    "cate",
    "cate.bartc",
    "catt",
    "catc",
    "logRR",
    "logOR"
  )
  c(lead[lead %in% e], sort(setdiff(e, lead)))
}

coverMetricsOf <- function(e) {
  if (e == "cate.bartc") {
    return("cover95")
  }
  if (startsWith(e, "ite")) {
    c("cover90", "cover95")
  } else {
    c("cover90", "cover95", "coverN95")
  }
}

estimandSection <- function(t, a, b, estimands, title, level = "##") {
  sub <- paste0(level, "#")
  lines <- c(paste(level, title), "")
  for (e in estimands) {
    if (!e %in% t$arms$estimand) {
      next
    }
    lines <- c(
      lines,
      paste0(sub, " ", e, ": coverage"),
      "",
      estimandMd(t, e, a, b, coverMetricsOf(e)),
      "",
      paste0(sub, " ", e, ": interval length, RMSE, bias"),
      "",
      estimandMd(
        t,
        e,
        a,
        b,
        if (e == "cate.bartc") {
          c("width95", "rmse", "bias")
        } else {
          c("width90", "width95", "rmse", "bias")
        }
      ),
      ""
    )
  }
  lines
}

# Subgroups: one row a cell and subgroup, 90 percent coverage per arm and
# paired, and the RMSE ratio.
subgroupMd <- function(t) {
  arms <- t$arms[startsWith(t$arms$estimand, "sub."), ]
  pr <- t$paired[
    startsWith(t$paired$estimand, "sub.") &
      t$paired$comparison == "move-shipped",
  ]
  bt <- t$rmse[
    startsWith(t$rmse$estimand, "sub.") & t$rmse$comparison == "move-shipped",
  ]
  rows <- list()
  for (cl in cellOrder(unique(arms$cell))) {
    for (e in sort(unique(arms$estimand[arms$cell == cl]))) {
      g <- function(a) {
        arms[
          arms$cell == cl &
            arms$estimand == e &
            arms$arm == a &
            arms$metric == "cover90",
        ]
      }
      m <- g("move")
      s <- g("shipped")
      p <- pr[pr$cell == cl & pr$estimand == e & pr$metric == "cover90", ]
      r <- bt[bt$cell == cl & bt$estimand == e, ]
      name <- sub("^sub[.]", "", e)
      if (startsWith(name, "x_2=")) {
        name <- paste(name, "(x_2, read apart)")
      }
      rows[[length(rows) + 1L]] <- data.frame(
        cell = cl,
        subgroup = name,
        fits = m$n,
        `cover90 move` = fmtSe(m$estimate, m$mcse, 3L),
        `cover90 shipped` = fmtSe(s$estimate, s$mcse, 3L),
        `cover90 diff` = fmtSe(p$diff, p$mcse, 3L),
        `cover90 discordant [exact]` = discordantText(p),
        `rmse move` = fmtSe(r$rmseA, r$seA, 4L),
        `rmse shipped` = fmtSe(r$rmseB, r$seB, 4L),
        `rmse ratio [95% boot]` = sprintf(
          "%s [%s, %s]",
          fmt(r$ratio, 3L),
          fmt(r$ratioLo, 3L),
          fmt(r$ratioHi, 3L)
        ),
        check.names = FALSE
      )
    }
  }
  mdTable(do.call(rbind, rows))
}

plainMd <- function(df, digits = 3L) {
  for (v in names(df)) {
    if (is.double(df[[v]]) && all(df[[v]] == round(df[[v]]), na.rm = TRUE)) {
      df[[v]] <- format(df[[v]])
    } else if (is.double(df[[v]])) {
      df[[v]] <- fmt(df[[v]], digits)
    }
  }
  mdTable(df)
}

declarationMd <- function(d) {
  per <- d$perArm
  dif <- d$paired
  cells <- c(cellsIn(per$cell), "pooled")
  df <- data.frame(cell = cells)
  for (v in c("wrongSign95", "wrongSignInt", "declared95")) {
    for (a in readArms) {
      df[[paste(v, a)]] <- vapply(
        cells,
        function(cl) {
          r <- per[per$cell == cl & per$arm == a & per$metric == v, ]
          fmtSe(r$estimate, r$mcse, 4L)
        },
        ""
      )
    }
    df[[paste(v, "move-shipped")]] <- vapply(
      cells,
      function(cl) {
        r <- dif[
          dif$cell == cl & dif$metric == v & dif$comparison == "move-shipped",
        ]
        fmtSe(r$diff, r$mcse, 4L)
      },
      ""
    )
  }
  dis <- data.frame(cell = cells)
  for (cmp in c("move-shipped", "move-prefix")) {
    for (v in c("disagree95", "disagreeExclude95", "signFlip95")) {
      dis[[paste(v, cmp)]] <- vapply(
        cells,
        function(cl) {
          r <- dif[dif$cell == cl & dif$metric == v & dif$comparison == cmp, ]
          fmtSe(r$diff, r$mcse, 4L)
        },
        ""
      )
    }
  }
  list(perArm = mdTable(df), disagree = mdTable(dis))
}

writeTables <- function(tabs, out) {
  w <- function(df, name) {
    utils::write.csv(df, file.path(out, name), row.names = FALSE)
  }
  w(tabs$main$arms, "arms.csv")
  w(tabs$main$paired, "paired.csv")
  w(tabs$main$rmse, "rmse-ratio.csv")
  w(tabs$band, "band.csv")
  w(tabs$bandPaired, "band-paired.csv")
  w(tabs$declarations$perArm, "declarations.csv")
  w(tabs$declarations$paired, "declarations-paired.csv")
  w(tabs$time, "time.csv")
  w(tabs$convergence, "convergence.csv")
  w(tabs$failures, "failures.csv")
  w(tabs$premise, "premise.csv")
  w(tabs$mixed, "mixed-model.csv")
  w(tabs$sens1$arms, "sens1-arms.csv")
  w(tabs$sens1$paired, "sens1-paired.csv")
  w(tabs$sens1$rmse, "sens1-rmse-ratio.csv")
  w(tabs$sens1Dropped, "sens1-dropped.csv")
  for (h in names(tabs$sens3)) {
    w(tabs$sens3[[h]]$arms, paste0("sens3-", h, "-arms.csv"))
    w(tabs$sens3[[h]]$paired, paste0("sens3-", h, "-paired.csv"))
    w(tabs$sens3[[h]]$rmse, paste0("sens3-", h, "-rmse-ratio.csv"))
  }
  meta <- tabs$meta
  main <- c(
    "ite",
    "ite.interior",
    "ite.comparison",
    "ite.noComparison",
    "subgroups",
    "cate",
    "cate.bartc",
    "catt",
    "catc",
    "logRR",
    "logOR"
  )
  dec <- declarationMd(tabs$declarations)
  md <- c(
    "# kfix study: tables of the main fits",
    "",
    paste0(
      "Read ",
      meta$read,
      " from ",
      meta$files,
      " stored fits (harness ",
      substr(readHarnessCommit, 1L, 9L),
      "); truths table md5 ",
      meta$truthsMd5,
      ", timing table md5 ",
      meta$ratiosMd5,
      ". ",
      meta$r,
      "."
    ),
    "",
    "Arms: move (the collapsed k-rescaling step on), shipped (the step off,",
    "run to equal outcome-fit time), prefix (the step off, each chain's first",
    "500 draws). diff is the paired difference, first arm minus second, the",
    "mean over replications. Each entry: estimate (Monte Carlo SE). Cells:",
    "set:regime, CS rate .30 signal 2.5, RM rate .05 signal 1, CM rate .30",
    "signal 1. pooled: the mean of the 12 cell readings; its SE takes the",
    "replication as the unit across cells. Coverage of a one-value estimand",
    "is the share of replications whose interval holds the truth; of a",
    "unit-level estimand (ite, subgroups as a set) the mean over fits of the",
    "fit's share. coverN95: the normal interval mean +/- 1.96 sd of the draws.",
    "cate.bartc: summary(fit, target = \"cate\"), bartc's own 95 percent",
    "interval. RMSE of a one-value estimand: over replications, SE by the",
    "delta method (pooled: bootstrap); of a unit-level estimand: the mean of",
    "the fits' RMSEs. RMSE ratio: first arm over second, 4,000 bootstrap",
    "resamples of replications, percentile interval; the pooled RMSE ratio is",
    "the mean of the 12 cell RMSEs of the first arm over the same mean of the",
    "second (not the mean of the cell ratios). Beside each paired coverage",
    "difference of a one-value estimand: the discordant pairs (covered by the",
    "first arm only / by the second only) and, per cell, an exact 95 percent",
    "interval for the difference conditional on the discordant pairs",
    "(McNemar-type; none when no pair is discordant); pooled rows give the",
    "summed counts, their interval being the Wald one with the replication",
    "as the unit. subgroups (combined) leaves out x_2's groups, which are",
    "read apart in the per-subgroup table. Effects on the",
    "risk-difference scale; logRR and logOR of the sample's mean",
    "probabilities, formed per draw.",
    "",
    "## Runs",
    "",
    "Failed and non-finite fits (failedCheckFiles: .failed.rds files):",
    "",
    plainMd(tabs$failures),
    "",
    "Draws a chain, seconds a fit (median; mean beside), the outcome fit's",
    "seconds, and the achieved time ratio: the median over pairs of the",
    "outcome fit's seconds, move over shipped (10th and 90th percentiles",
    "beside); r is the timing table's per-sweep ratio.",
    "",
    plainMd(tabs$time),
    "",
    estimandSection(
      tabs$main,
      "move",
      "shipped",
      main,
      "Comparison: move against shipped"
    ),
    "## Subgroups, each apart (move against shipped)",
    "",
    "IHDP: birth-weight quartiles (bw) and mother's education (edu). ACIC:",
    "quartiles of the numeric covariate with most distinct values (q), the",
    "levels of x_2 with at least 5 units, the six largest levels of x_21.",
    "",
    subgroupMd(tabs$main),
    "",
    "## Simultaneous 90 percent band over a fit's individual effects",
    "",
    "Rate of fits whose band holds every unit's true effect, with an exact",
    "binomial (Clopper-Pearson) 95 percent interval per cell; pooled, the",
    "mean of the cell rates with a percentile interval from 4,000 bootstrap",
    "resamples of replications (the replication the unit, as elsewhere);",
    "collapsed: share of fits whose band reached the draws' range.",
    "",
    plainMd(tabs$band),
    "",
    "The band's paired difference, first arm minus second, is added per",
    "dec-B625 (the maintainer's ruling asks for the difference between the",
    "samplers with its interval; the pre-registration called the band \"not a",
    "comparison\", and the ruling outranks it). onlyA / onlyB: fits whose band",
    "held in the first arm only / the second only; mcse and lo, hi: Wald,",
    "pooled with the replication as the unit; exactLo, exactHi: per cell, the",
    "exact interval conditional on the discordant pairs.",
    "",
    plainMd(tabs$bandPaired),
    "",
    "## Declarations",
    "",
    "Per arm: wrongSign95, the share of a fit's units whose 95 percent",
    "individual-effect interval excludes 0 on the side opposite the true",
    "effect's sign; wrongSignInt, the same over interior units; declared95,",
    "the share whose interval excludes 0. Mean over fits (MCSE).",
    "",
    dec$perArm,
    "",
    "Disagreement between two arms on a data set: disagree95, the share of",
    "units whose declaration (excludes 0 above, below, or not) differs;",
    "disagreeExclude95, one excludes 0 and the other does not;",
    "signFlip95, both exclude 0 on opposite sides.",
    "",
    dec$disagree,
    "",
    "## Convergence of k and of the sample average",
    "",
    "Per fit, over its 10 chains: k's split R-hat and bulk and tail effective",
    "draws (posterior package), and the CATE's R-hat. Median, 90th or 10th",
    "percentile, extreme, and the share of fits over 1.01 and 1.05.",
    "",
    plainMd(tabs$convergence),
    "",
    "## What the study reaches: posterior k per fit",
    "",
    "Each fit's posterior median of k: median over the cell's fits, 10th and",
    "90th percentiles, fits under 1, and the lowest posterior 10th percentile",
    "of k in any fit; interior: the share of a data set's units with both",
    "true probabilities in [.01, .99].",
    "",
    plainMd(tabs$premise),
    "",
    "## Logistic mixed model of average-effect coverage (descriptive)",
    "",
    "lme4::glmer(cover ~ arm + (1 | cell), binomial), move and shipped fits,",
    "shipped the reference; one model an estimand and level.",
    "",
    plainMd(tabs$mixed),
    "",
    estimandSection(
      tabs$main,
      "move",
      "prefix",
      main,
      "Beside it: move against prefix (shipped's first 500 draws a chain)"
    ),
    "## Sensitivity 1: saturated data sets dropped",
    "",
    paste0(
      "Dropped (both arms): ",
      paste(
        sprintf(
          "%s r%03d",
          tabs$sens1Dropped$cell,
          tabs$sens1Dropped$rep
        ),
        collapse = ", "
      ),
      ". Full tables: sens1-*.csv; here the estimands of the main table."
    ),
    "",
    estimandSection(
      tabs$sens1,
      "move",
      "shipped",
      main,
      "Sensitivity 1, move against shipped",
      "###"
    ),
    "## Sensitivity 2: interior units only",
    "",
    "The estimand ite.interior in the main tables above (coverage, length,",
    "RMSE and bias over a fit's interior units), and wrongSignInt under",
    "Declarations.",
    "",
    "## Sensitivity 3: setting 25 by its low-propensity share",
    "",
    paste0(
      "acicIncomplete cells split at the median, over the 200 data sets, of",
      " the share of units with true propensity below 0.001 (median ",
      fmt(tabs$sens3Median, 4L),
      "): low, at or below it (",
      tabs$sens3Reps[["low"]],
      " data sets); high, above it (",
      tabs$sens3Reps[["high"]],
      ")."
    ),
    "",
    estimandSection(
      tabs$sens3$low,
      "move",
      "shipped",
      main,
      "Sensitivity 3, low half, move against shipped",
      "###"
    ),
    estimandSection(
      tabs$sens3$high,
      "move",
      "shipped",
      main,
      "Sensitivity 3, high half, move against shipped",
      "###"
    )
  )
  writeLines(md, file.path(out, "tables.md"))
  saveRDS(tabs, file.path(out, "tables.rds"))
  invisible(tabs)
}

runTables <- function(out) {
  x <- readRDS(file.path(out, "extract.rds"))
  tabs <- readTables(x)
  writeTables(tabs, out)
  cat("tables written to", out, "\n")
  invisible(tabs)
}

## ------------------------------------------------------------ figures

figEstimands <- c(
  "ite",
  "ite.interior",
  "subgroups",
  "cate",
  "catt",
  "catc",
  "logRR",
  "logOR"
)

panelSetup <- function(xlim, cells, main, xlab, log = "") {
  y <- rev(seq_along(cells))
  graphics::plot(
    NA,
    xlim = xlim,
    ylim = c(0.5, length(cells) + 0.5),
    yaxt = "n",
    xlab = xlab,
    ylab = "",
    main = main,
    log = log
  )
  graphics::axis(2L, at = y, labels = cells, las = 1L, cex.axis = 0.7)
  graphics::abline(h = 1.5, col = "grey70")
  y
}

pairedLegend <- c(
  paste(
    "One-value coverage and the band, per cell: exact 95% interval",
    "conditional on the discordant pairs, counts (move only/shipped only) at"
  ),
  paste(
    "right; open circle: no discordant pair. Other rows and pooled: Wald,",
    "the replication the unit."
  )
)

# One panel of paired differences: the exact conditional interval where a row
# carries one, else the Wald interval; the discordant counts at the right.
pairedPanel <- function(p, cells, main) {
  hasExact <- !is.null(p$onlyA) && any(!is.na(p$onlyA))
  lo <- p$lo
  hi <- p$hi
  none <- rep(FALSE, nrow(p))
  if (hasExact) {
    useExact <- !is.na(p$exactLo)
    lo[useExact] <- p$exactLo[useExact]
    hi[useExact] <- p$exactHi[useExact]
    none <- p$cell != "pooled" & !is.na(p$onlyA) & p$onlyA + p$onlyB == 0
  }
  xlim <- range(c(0, lo, hi), na.rm = TRUE)
  if (hasExact) {
    xlim[2L] <- xlim[2L] + 0.2 * diff(xlim)
  }
  y <- panelSetup(xlim, cells, main, "move minus shipped, 95% interval")
  graphics::abline(v = 0, lty = 2L)
  graphics::segments(lo, y, hi, y)
  graphics::points(p$diff, y, pch = ifelse(none, 1L, 19L), cex = 0.7)
  if (hasExact) {
    graphics::text(
      xlim[2L],
      y,
      ifelse(
        is.na(p$onlyA),
        "",
        sprintf("%d/%d", as.integer(p$onlyA), as.integer(p$onlyB))
      ),
      adj = 1,
      cex = 0.55
    )
  }
  invisible(y)
}

runFigures <- function(out) {
  tabs <- readRDS(file.path(out, "tables.rds"))
  t <- tabs$main
  cells <- c(kfixCells, "pooled")
  # paired differences, move minus shipped
  grDevices::pdf(file.path(out, "fig-paired.pdf"), width = 8.5, height = 11)
  for (mt in c("cover90", "cover95", "width90", "bias")) {
    graphics::par(
      mfrow = c(4L, 2L),
      mar = c(4, 9, 2.5, 1),
      oma = c(3, 0, 0, 0)
    )
    for (e in figEstimands) {
      p <- t$paired[
        t$paired$estimand == e &
          t$paired$comparison == "move-shipped" &
          t$paired$metric == mt,
      ]
      p <- p[match(cells, p$cell), ]
      pairedPanel(p, cells, paste(e, mt))
    }
    graphics::mtext(
      pairedLegend,
      side = 1L,
      line = 1:2 - 0.5,
      outer = TRUE,
      cex = 0.65
    )
  }
  graphics::par(mfrow = c(4L, 2L), mar = c(4, 9, 2.5, 1), oma = c(3, 0, 0, 0))
  bp <- tabs$bandPaired[tabs$bandPaired$comparison == "move-shipped", ]
  pairedPanel(bp[match(cells, bp$cell), ], cells, "band90 held (dec-B625)")
  graphics::mtext(
    pairedLegend,
    side = 1L,
    line = 1:2 - 0.5,
    outer = TRUE,
    cex = 0.65
  )
  grDevices::dev.off()
  # coverage against nominal, per arm
  grDevices::pdf(file.path(out, "fig-coverage.pdf"), width = 8.5, height = 11)
  pchs <- c(move = 19L, shipped = 1L, prefix = 4L)
  offs <- c(move = 0.2, shipped = 0, prefix = -0.2)
  for (mt in c("cover90", "cover95")) {
    nominal <- if (mt == "cover90") 0.9 else 0.95
    graphics::par(
      mfrow = c(4L, 2L),
      mar = c(4, 9, 2.5, 1),
      oma = c(1.5, 0, 0, 0)
    )
    for (e in figEstimands) {
      a <- t$arms[t$arms$estimand == e & t$arms$metric == mt, ]
      lo <- a$estimate - 1.96 * a$mcse
      hi <- a$estimate + 1.96 * a$mcse
      y <- panelSetup(
        range(c(nominal, lo, hi), na.rm = TRUE),
        cells,
        paste(e, mt),
        "coverage, 95% interval"
      )
      graphics::abline(v = nominal, lty = 2L)
      for (arm in readArms) {
        s <- a[a$arm == arm, ]
        s <- s[match(cells, s$cell), ]
        yy <- y + offs[[arm]]
        graphics::segments(
          s$estimate - 1.96 * s$mcse,
          yy,
          s$estimate + 1.96 * s$mcse,
          yy,
          col = if (arm == "prefix") "grey60" else "black"
        )
        graphics::points(s$estimate, yy, pch = pchs[[arm]], cex = 0.7)
      }
    }
    graphics::mtext(
      "filled: move; open: shipped; x (grey): prefix; dashed: nominal",
      side = 1L,
      outer = TRUE,
      cex = 0.7
    )
  }
  grDevices::dev.off()
  # RMSE ratios, move over shipped
  grDevices::pdf(file.path(out, "fig-rmse-ratio.pdf"), width = 8.5, height = 11)
  graphics::par(mfrow = c(4L, 2L), mar = c(4, 9, 2.5, 1))
  for (e in figEstimands) {
    b <- t$rmse[t$rmse$estimand == e & t$rmse$comparison == "move-shipped", ]
    b <- b[match(cells, b$cell), ]
    y <- panelSetup(
      range(c(1, b$ratioLo, b$ratioHi), na.rm = TRUE),
      cells,
      paste(e, "RMSE ratio"),
      "move over shipped, 95% bootstrap interval",
      log = "x"
    )
    graphics::abline(v = 1, lty = 2L)
    graphics::segments(b$ratioLo, y, b$ratioHi, y)
    graphics::points(b$ratio, y, pch = 19L, cex = 0.7)
  }
  grDevices::dev.off()
  cat("figures written to", out, "\n")
  invisible(NULL)
}

## ------------------------------------------------------------ selftest

# Synthetic stored outputs with set coverage, bias and pairing, in the stored
# layout, read back through extraction, tables and the second path. Two cells,
# 10 replications, 20 units, every truth effect 0.1; unit 20 is not interior.
synthPair <- function(cell, r) {
  n <- 20L
  p0 <- c(seq(0.1, 0.5, length.out = 19L), 0.005)
  p1 <- p0 + 0.1
  tau <- p1 - p0
  z <- rep(0:1, 10L)
  y <- rep(c(0L, 1L, 1L, 0L), 5L)
  inBoth <- mean(interiorOf(p0, p1))
  b <- startsWith(cell, "B")
  arm <- function(build) {
    move <- build == "move"
    # individual effects: move covers 18 units at odd replications and 17 at
    # even ones; shipped covers 16; every unit's error 0.02 (move) against
    # +-0.04 alternating over replications (shipped)
    covered <- seq_len(if (move) (if (r %% 2L) 18L else 17L) else 16L)
    off <- if (move) 0.02 else 0.04 * (-1)^r
    m <- tau + off
    w <- if (move) 0.1 else 0.2
    lo90 <- m - w / 2
    hi90 <- m + w / 2
    shift <- ifelse(seq_len(n) %in% covered, 0, 5)
    lo90 <- lo90 + shift
    hi90 <- hi90 + shift
    lo95 <- lo90 - 0.01
    hi95 <- hi90 + 0.01
    ex <- if (move) {
      rep(c(1L, 0L), each = 10L)
    } else {
      c(rep(1L, 8L), rep(0L, 11L), -1L)
    }
    unitRd <- function(mask) {
      t <- tau[mask]
      c(
        cover90 = mean(lo90[mask] <= t & t <= hi90[mask]),
        cover95 = mean(lo95[mask] <= t & t <= hi95[mask]),
        width90 = mean(hi90[mask] - lo90[mask]),
        width95 = mean(hi95[mask] - lo95[mask]),
        rmse = sqrt(mean((m[mask] - t)^2)),
        bias = mean(m[mask] - t)
      )
    }
    # one-value estimands: cate covered at replications 1 to 9 (move) and 1
    # to 7 (shipped) in cell A, always in cell B; catt at 1 to 8 in both
    # arms; each error the units' (the CATE's posterior mean is the units'
    # mean)
    # catc: move misses replication 2, shipped 5 and 6; x_2's group is never
    # covered and stays out of the combined subgroup reading
    names <- c(
      "cate",
      "catt",
      "catc",
      "sub.g1",
      "sub.g2",
      "sub.x_2=C",
      "logRR",
      "logOR"
    )
    truth <- c(0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.5, 0.6)
    est <- truth + off
    cov <- c(
      cate = if (b) TRUE else r <= (if (move) 9L else 7L),
      catt = r <= 8L,
      catc = if (move) r != 2L else !r %in% 5:6,
      sub.g1 = TRUE,
      sub.g2 = move,
      `sub.x_2=C` = FALSE,
      logRR = TRUE,
      logOR = TRUE
    )
    halfW <- 0.3
    lo <- ifelse(cov, est - halfW, est + 1)
    hi <- ifelse(cov, est + halfW, est + 2)
    sc <- cbind(
      truth = truth,
      mean = est,
      sd = 0.1,
      lo95 = lo - 0.05,
      lo90 = lo,
      hi90 = hi,
      hi95 = hi + 0.05,
      cover90 = cov,
      cover95 = cov,
      coverNormal95 = cov,
      finite = 1
    )
    rownames(sc) <- names
    reading <- function(draws) {
      list(
        draws = draws,
        units = list(all = unitRd(rep(TRUE, n))),
        band90 = if (move) r <= 3L else r == 1L,
        bandCollapsed = !move && r <= 5L,
        wrongSign95 = mean((ex == 1L & tau < 0) | (ex == -1L & tau > 0)),
        scalars = sc,
        unit = list(
          mean = m,
          lo90 = lo90,
          hi90 = hi90,
          lo95 = lo95,
          hi95 = hi95,
          excludes95 = ex
        ),
        k = c(
          median = if (move) 1.5 else 0.9,
          q10 = 1,
          rhat = if (move || r > 5L) 1.005 else 1.02,
          essBulk = 400,
          essTail = 300
        ),
        cateRhat = 1,
        finite = TRUE
      )
    }
    o <- list(
      cell = cell,
      set = strsplit(cell, ":")[[1L]][1L],
      regime = "CS",
      rep = as.integer(r),
      build = build,
      libId = c(build, "x"),
      harness = c(commit = readHarnessCommit, f = "0"),
      n = n,
      treated = sum(z),
      events = sum(y),
      inBoth = inBoth,
      lowE = NA_real_,
      z = z,
      y = y,
      p0 = p0,
      p1 = p1,
      drawsPerChain = if (move) 500L else 520L,
      seconds = if (move) 5 else 5.4,
      phases = c(1, if (move) 4 else 4.4),
      warnings = character(),
      pScore = rep(0.5, n),
      summaryCate = c(
        estimate = est[1L],
        sd = 0.1,
        ci.lower = if (move) est[1L] - 1 else est[1L] + 1,
        ci.upper = est[1L] + 2
      ),
      full = reading(if (move) 500L else 520L)
    )
    if (!move) {
      o$prefix <- reading(500L)
    }
    o
  }
  list(move = arm("move"), shipped = arm("shipped"))
}

runSelftest <- function() {
  cells <- c("A:CS", "B:CS")
  reps <- 1:10
  dir <- file.path(tempdir(), "kfix-read-selftest")
  truths <- list()
  for (cl in cells) {
    for (r in reps) {
      p <- synthPair(cl, r)
      for (b in c("move", "shipped")) {
        f <- fitPath(dir, b, cl, r)
        dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
        saveRDS(p[[b]], f)
      }
      truths[[length(truths) + 1L]] <- data.frame(
        cell = cl,
        rep = r,
        n = p$move$n,
        treated = p$move$treated,
        events = p$move$events,
        inBoth = p$move$inBoth,
        cate = mean(p$move$p1 - p$move$p0),
        lowE = NA_real_
      )
    }
  }
  truths <- do.call(rbind, truths)
  # extraction in a shuffled order: pairing must go by replication
  set.seed(1L)
  order <- expand.grid(r = sample(reps), cl = cells, stringsAsFactors = FALSE)
  xs <- list()
  for (i in seq_len(nrow(order))) {
    mo <- readRDS(fitPath(dir, "move", order$cl[i], order$r[i]))
    so <- readRDS(fitPath(dir, "shipped", order$cl[i], order$r[i]))
    checkPairInput(mo, so, order$cl[i], order$r[i], truths, 520L)
    xs[[i]] <- extractPair(mo, so)
  }
  x <- bindExtracts(xs)
  main <- estimandTables(x$est)
  misses <- character()
  nExpect <- 0L
  expect <- function(got, want, what, tol = 1e-12) {
    nExpect <<- nExpect + 1L
    if (length(got) != 1L || !isTRUE(abs(got - want) <= tol)) {
      misses <<- c(
        misses,
        sprintf("%s: got %s, want %s", what, toString(got), format(want))
      )
    }
  }
  A <- function(cl, a, e, mt, v = "estimate") {
    t <- main$arms
    t[[v]][t$cell == cl & t$arm == a & t$estimand == e & t$metric == mt]
  }
  P <- function(cl, e, mt, v = "diff", cmp = "move-shipped") {
    t <- main$paired
    t[[v]][
      t$cell == cl & t$comparison == cmp & t$estimand == e & t$metric == mt
    ]
  }
  B <- function(cl, e, v) {
    t <- main$rmse
    t[[v]][t$cell == cl & t$comparison == "move-shipped" & t$estimand == e]
  }
  # individual effects
  expect(A("A:CS", "move", "ite", "cover90"), 0.875, "ite cover90 move")
  expect(A("A:CS", "shipped", "ite", "cover90"), 0.8, "ite cover90 shipped")
  expect(P("A:CS", "ite", "cover90"), 0.075, "ite cover90 diff")
  expect(P("A:CS", "ite", "cover90", "mcse"), 0.025 / 3, "ite cover90 diff se")
  expect(A("A:CS", "move", "ite", "bias"), 0.02, "ite bias move")
  expect(A("A:CS", "shipped", "ite", "bias"), 0, "ite bias shipped")
  expect(A("A:CS", "shipped", "ite", "rmse"), 0.04, "ite rmse shipped")
  expect(A("A:CS", "move", "ite", "rmse"), 0.02, "ite rmse move")
  expect(P("A:CS", "ite", "width90"), -0.1, "ite width90 diff")
  expect(B("A:CS", "ite", "ratio"), 0.5, "ite rmse ratio")
  expect(B("A:CS", "ite", "ratioSe"), 0, "ite rmse ratio se")
  expect(
    A("A:CS", "move", "ite.interior", "cover90"),
    (18 / 19 + 17 / 19) / 2,
    "interior cover90 move"
  )
  expect(
    A("A:CS", "shipped", "ite.interior", "cover90"),
    16 / 19,
    "interior cover90 shipped"
  )
  # one-value estimands
  expect(A("A:CS", "move", "cate", "cover90"), 0.9, "cate cover90 move")
  expect(
    A("A:CS", "move", "cate", "cover90", "mcse"),
    sqrt(0.9 * 0.1 / 10),
    "cate cover90 move se"
  )
  expect(A("A:CS", "shipped", "cate", "cover90"), 0.7, "cate cover90 shipped")
  expect(P("A:CS", "cate", "cover90"), 0.2, "cate cover90 diff")
  expect(
    P("A:CS", "cate", "cover90", "mcse"),
    sqrt((2 * 0.8^2 + 8 * 0.2^2) / 9 / 10),
    "cate cover90 diff se"
  )
  expect(P("A:CS", "catt", "cover90"), 0, "catt cover90 diff")
  expect(P("A:CS", "catt", "cover90", "mcse"), 0, "catt paired se")
  expect(
    A("A:CS", "move", "catt", "cover90", "mcse"),
    sqrt(0.8 * 0.2 / 10),
    "catt cover90 move se"
  )
  expect(A("A:CS", "move", "cate", "bias"), 0.02, "cate bias move")
  expect(A("A:CS", "shipped", "cate", "bias"), 0, "cate bias shipped")
  expect(A("A:CS", "move", "cate", "rmse"), 0.02, "cate rmse move")
  expect(A("A:CS", "shipped", "cate", "rmse"), 0.04, "cate rmse shipped")
  expect(B("A:CS", "cate", "ratio"), 0.5, "cate rmse ratio")
  expect(B("A:CS", "cate", "ratioLo"), 0.5, "cate rmse ratio lo")
  expect(B("A:CS", "cate", "ratioHi"), 0.5, "cate rmse ratio hi")
  expect(P("A:CS", "cate", "mse"), 0.02^2 - 0.04^2, "cate mse diff")
  expect(A("A:CS", "move", "cate.bartc", "cover95"), 1, "bartc cover move")
  expect(
    A("A:CS", "shipped", "cate.bartc", "cover95"),
    0,
    "bartc cover shipped"
  )
  expect(A("A:CS", "move", "subgroups", "cover90"), 1, "subgroups move")
  expect(A("A:CS", "shipped", "subgroups", "cover90"), 0.5, "subgroups shipped")
  expect(A("A:CS", "move", "sub.x_2=C", "cover90"), 0, "x_2 group apart")
  # discordant counts and the exact conditional interval
  exactMap <- function(k, d, n) {
    d / n * (2 * stats::binom.test(k, d)$conf.int - 1)
  }
  expect(P("A:CS", "cate", "cover90", "onlyA"), 2, "cate move only")
  expect(P("A:CS", "cate", "cover90", "onlyB"), 0, "cate shipped only")
  expect(
    P("A:CS", "cate", "cover90", "exactLo"),
    exactMap(2, 2, 10)[1L],
    "cate exact lo"
  )
  expect(P("A:CS", "cate", "cover90", "exactHi"), 0.2, "cate exact hi")
  expect(P("A:CS", "catc", "cover90"), 0.1, "catc diff")
  expect(P("A:CS", "catc", "cover90", "onlyA"), 2, "catc move only")
  expect(P("A:CS", "catc", "cover90", "onlyB"), 1, "catc shipped only")
  expect(
    P("A:CS", "catc", "cover90", "exactLo"),
    exactMap(2, 3, 10)[1L],
    "catc exact lo"
  )
  expect(
    P("A:CS", "catc", "cover90", "exactHi"),
    exactMap(2, 3, 10)[2L],
    "catc exact hi"
  )
  expect(P("A:CS", "catt", "cover90", "onlyA"), 0, "catt no discordant")
  if (!is.na(P("A:CS", "catt", "cover90", "exactLo"))) {
    misses <- c(misses, "catt: an interval with no discordant pair")
  }
  expect(P("pooled", "catc", "cover90", "onlyA"), 4, "pooled catc move only")
  expect(P("pooled", "catc", "cover90", "onlyB"), 2, "pooled catc shipped only")
  # pooled
  expect(A("pooled", "move", "cate", "cover90"), 0.95, "pooled cate move")
  expect(A("pooled", "shipped", "cate", "cover90"), 0.85, "pooled cate shipped")
  expect(P("pooled", "cate", "cover90"), 0.1, "pooled cate diff")
  expect(
    P("pooled", "cate", "cover90", "mcse"),
    P("A:CS", "cate", "cover90", "mcse") / 2,
    "pooled cate diff se"
  )
  expect(B("pooled", "cate", "ratio"), 0.5, "pooled cate ratio")
  # the prefix: identical to shipped here
  expect(
    P("A:CS", "cate", "cover90", cmp = "move-prefix"),
    0.2,
    "prefix cate diff"
  )
  # bands, declarations, convergence, time
  band <- bandTable(x$fits)
  expect(
    band$rate[band$cell == "A:CS" & band$arm == "move"],
    0.3,
    "band move"
  )
  expect(
    band$lo[band$cell == "A:CS" & band$arm == "move"],
    stats::binom.test(3, 10)$conf.int[1L],
    "band move lo"
  )
  expect(
    band$collapsed[band$cell == "A:CS" & band$arm == "shipped"],
    0.5,
    "band collapsed shipped"
  )
  # pooled band: the two cells are identical, so with the replication as the
  # unit the SE is sqrt(0.3 0.7 / 10) = 0.145, not the 0.102 of 20
  # independent fits; the bootstrap's own error is about 0.002
  bp <- band[band$cell == "pooled" & band$arm == "move", ]
  expect(bp$rate, 0.3, "pooled band rate")
  expect(bp$mcse, sqrt(0.3 * 0.7 / 10), "pooled band se", tol = 0.008)
  # the band's paired difference: move holds alone at replications 2 and 3
  bpd <- bandPaired(x$fits)
  bpd <- bpd[bpd$comparison == "move-shipped", ]
  bA <- bpd[bpd$cell == "A:CS", ]
  expect(bA$diff, 0.2, "band diff")
  expect(bA$onlyA, 2, "band move only")
  expect(bA$onlyB, 0, "band shipped only")
  expect(
    bA$mcse,
    sqrt((2 * 0.8^2 + 8 * 0.2^2) / 9 / 10),
    "band diff se"
  )
  expect(bA$exactLo, exactMap(2, 2, 10)[1L], "band exact lo")
  bP <- bpd[bpd$cell == "pooled", ]
  expect(bP$diff, 0.2, "pooled band diff")
  expect(bP$onlyA, 4, "pooled band move only")
  expect(bP$mcse, bA$mcse, "pooled band diff se")
  dec <- declarationTables(x$fits, x$pairs)
  dp <- dec$paired
  expect(
    dp$diff[
      dp$cell == "A:CS" &
        dp$comparison == "move-shipped" &
        dp$metric == "disagree95"
    ],
    0.15,
    "disagreement"
  )
  expect(
    dp$diff[
      dp$cell == "A:CS" &
        dp$comparison == "move-shipped" &
        dp$metric == "signFlip95"
    ],
    0,
    "sign flips"
  )
  da <- dec$perArm
  expect(
    da$estimate[
      da$cell == "A:CS" & da$arm == "shipped" & da$metric == "wrongSign95"
    ],
    0.05,
    "wrong sign shipped"
  )
  expect(
    da$estimate[
      da$cell == "A:CS" & da$arm == "shipped" & da$metric == "wrongSignInt"
    ],
    0,
    "wrong sign interior shipped"
  )
  cv <- convergenceTable(x$fits)
  expect(
    cv$kRhatOver101[cv$cell == "A:CS" & cv$arm == "shipped"],
    0.5,
    "k rhat share"
  )
  pairsA <- x$pairs[
    x$pairs$cell == "A:CS" & x$pairs$comparison == "move-shipped",
  ]
  expect(stats::median(pairsA$timeRatio), 4 / 4.4, "time ratio")
  # the second path on the synthetic files
  cross <- crossCompare(crossValues(dir, cells, reps), main$arms)
  expect(max(cross$maxAbsDiff), 0, "second path", tol = 1e-15)
  expect(
    cross$iteCover90[cross$cell == "A:CS" & cross$arm == "move"],
    0.875,
    "second path ite cover90"
  )
  # a stored reading changed: the second path must refuse it
  bad <- readRDS(fitPath(dir, "move", "A:CS", 3L))
  bad$full$units$all[["cover90"]] <- 0.5
  saveRDS(bad, fitPath(dir, "move", "A:CS", 3L))
  refused <- tryCatch(
    {
      crossValues(dir, cells, reps)
      FALSE
    },
    error = function(e) TRUE
  )
  if (!refused) {
    misses <- c(misses, "second path accepted a changed stored reading")
  }
  # data that miss the truths table must stop the reading
  mo <- readRDS(fitPath(dir, "move", "A:CS", 1L))
  so <- readRDS(fitPath(dir, "shipped", "A:CS", 1L))
  so$p1[1L] <- so$p1[1L] + 0.01
  stopped <- tryCatch(
    {
      checkPairInput(mo, so, "A:CS", 1L, truths, 520L)
      FALSE
    },
    error = function(e) TRUE
  )
  if (!stopped) {
    misses <- c(misses, "arms' differing data passed the input check")
  }
  if (length(misses)) {
    stop("selftest:\n  ", paste(misses, collapse = "\n  "))
  }
  cat(sprintf("selftest: all %d known answers read back\n", nExpect))
  invisible(TRUE)
}

## ---------------------------------------------------------------- main

kfixReadMain <- function(args) {
  what <- args[1L]
  switch(
    what,
    selftest = runSelftest(),
    extract = runExtract(args[2L], args[3L], args[4L], args[5L]),
    crosscheck = runCrosscheck(args[2L], args[3L]),
    tables = runTables(args[2L]),
    figures = runFigures(args[2L]),
    all = {
      runSelftest()
      runExtract(args[2L], args[3L], args[4L], args[5L])
      runTables(args[5L])
      runCrosscheck(args[2L], args[5L])
      runFigures(args[5L])
    },
    stop("unknown action ", what)
  )
  invisible(NULL)
}

if (sys.nframe() == 0L) {
  kfixReadMain(commandArgs(TRUE))
}
