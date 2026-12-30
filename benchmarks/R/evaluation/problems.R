# The evaluation suite's problems: the sources it downloads, the generators,
# and the list of problems with the size and repetitions of each. run.R sources
# this file after binary-study-common.R (seeds, checksums, atomic files,
# mapSurfaces), surfaces-common.R (Friedman, He and Hahn) and scoring.R.
#
# A problem's make(seed, rep) returns a list with `x`, `y` and, by kind:
#   known    xNew, fNew                          the true mean at new rows
#   real     xNew, yNew                          outcomes held out
#   effects  z, tau, scored, population          individual effects, the rows
#            the average is over, the population's average effect (or NA);
#            a yes/no outcome adds xNew, zNew, pNew
#   groups   z, tau, scored, g, sdGroup          the sds of the group terms
# The kinds `counts` and `noise` have lists of their own, in counts-problems.R and
# noise-problems.R.
# The data depend on the seed alone, which names the problem, size and
# repetition and never an arm.

suiteDir <- function() {
  dir <- Sys.getenv("DBARTS_EVALUATION_DIR")
  if (!nzchar(dir)) {
    dir <- tools::R_user_dir("dbarts-evaluation", "cache")
  }
  ensureDir(dir)
}

## ------------------------------------------------------------ downloads

# sources.csv: one row per file, with its address, sha256 and license. A file
# is kept under data/<set>/ and is checked at every read.
sourceTable <- function() {
  utils::read.csv(file.path(harnessDir(), "sources.csv"))
}

# The condition of a file that is not the copy the suite was written for, or
# that could not be had. `changed` says that it is another one now, or gone, at
# an address known to change; a connection that failed is not that.
otherFile <- function(set, ..., gone = TRUE) {
  structure(
    class = c("otherFile", "error", "condition"),
    list(
      message = paste0(...),
      call = NULL,
      changed = gone && set %in% changingSources
    )
  )
}

# Downloads a file, or leaves nothing behind. What went wrong is in the error, with the server's answer,
# which R gives in a warning.
download <- function(set, file, url, to) {
  said <- character()
  # half a file is of no use to the next try
  done <- FALSE
  on.exit(if (!done) unlink(to))
  tryCatch(
    withCallingHandlers(
      utils::download.file(url, to, quiet = TRUE, mode = "wb"),
      warning = function(w) {
        said <<- c(said, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) {
      said <- toString(unique(c(said, conditionMessage(e))))
      gone <- grepl("HTTP status was '(403|404|410)", said)
      stop(otherFile(set, "no ", set, "/", file, ": ", said, gone = gone))
    }
  )
  done <- TRUE
}

sourceFile <- function(set, file, sources = sourceTable()) {
  row <- sources[sources$set == set & sources$file == file, ]
  if (nrow(row) != 1L) {
    stop("sources.csv has no single row for ", set, "/", file)
  }
  path <- file.path(suiteDir(), "data", set, file)
  url <- row$url
  if (nzchar(datedCopies) && set %in% changingSources) {
    url <- paste(datedCopies, set, file, sep = "/")
  }
  if (!file.exists(path)) {
    ensureDir(dirname(path))
    part <- paste0(path, ".part", Sys.getpid())
    old <- options(timeout = max(3600, getOption("timeout")))
    on.exit(options(old))
    download(set, file, url, part)
    file.rename(part, path)
  }
  if (!identical(sha256Of(path), row$sha256)) {
    stop(otherFile(
      set,
      "sha256 mismatch for ",
      file.path("data", set, file),
      ", from ",
      url,
      if (set %in% changingSources) {
        paste(
          "; the file at this address changes, and the suite needs the copy of",
          "2026-12-28"
        )
      }
    ))
  }
  path
}

# The contest's generator is an R package that is not on CRAN; it is installed
# from the checked files into a library of its own beside them. Returns the
# function that reads one of its exports.
acicPackage <- function() {
  lib <- file.path(suiteDir(), "data", "acic2016-lib")
  if (!requireNamespace("aciccomp2016", lib.loc = lib, quietly = TRUE)) {
    files <- subset(sourceTable(), set == "acic2016")$file
    for (file in files) {
      sourceFile("acic2016", file)
    }
    ensureDir(lib)
    utils::install.packages(
      file.path(suiteDir(), "data", "acic2016"),
      lib = lib,
      repos = NULL,
      type = "source",
      quiet = TRUE
    )
    loadNamespace("aciccomp2016", lib.loc = lib)
  }
  function(name) getExportedValue("aciccomp2016", name)
}

# Fetches what is not here and checks every file. It goes on past one that is
# not the suite's copy and names all of those at the end.
fetchSources <- function(real = FALSE) {
  sources <- sourceTable()
  if (!real) {
    held <- startsWith(sources$set, "openml") | sources$set %in% realSources
    sources <- sources[!held, ]
  }
  wrong <- character()
  note <- function(e) wrong <<- c(wrong, conditionMessage(e))
  for (i in seq_len(nrow(sources))) {
    tryCatch(
      sourceFile(sources$set[i], sources$file[i], sources),
      otherFile = note
    )
  }
  count <- nrow(sources)
  right <- count - length(wrong)
  # its own files are in the list already
  tryCatch(acicPackage(), otherFile = function(e) NULL)
  cat(right, "of", count, "files are the suite's, under", suiteDir(), "\n")
  if (length(wrong) > 0L) {
    cat(paste0("  ", wrong, "\n"), sep = "")
    stop(
      length(wrong),
      " files are not the suite's copies; README.md says what runs without them"
    )
  }
}

## ----------------------------------------------------- known mean function

# `training` scores f at the training rows instead of 1,000 new ones.
makeFriedman <- function(n, p, sigma, training = FALSE) {
  force(c(n, p, sigma, training))
  function(seed, rep, size) {
    d <- withSeed(seed, surfacesFriedman(n, 1000L, p, sigma))
    if (training) {
      return(list(x = d$x, y = d$y, xNew = d$x, fNew = d$f))
    }
    list(x = d$x, y = d$y, xNew = d$xTest, fNew = d$fTest)
  }
}

# He and Hahn's section 4.1 design with 30 independent predictors and kappa 1,
# the noise sd equal to the sd of f. The predictors are standard normal, as the
# paper has them, or uniform on -2 to 2, as its authors' script has them.
makeHeHahn <- function(n, which, design = "independent") {
  force(n)
  force(which)
  force(design)
  function(seed, rep, size) {
    d <- withSeed(
      seed,
      surfacesHeHahn(n, 1000L, 30L, which, 1, design = design)
    )
    list(x = d$x, y = d$y, xNew = d$xTest, fNew = d$fTest)
  }
}

# A function with small local features: 2 (x4 + x5) and, inside each of 200 small
# boxes in x1, x2 and x3, that box's level. The boxes are one draw for every data
# set. The noise variance is half the variance of f, `localVariance`, which is
# that of 1,000,000 rows (localBoxes() and test.R).
localBoxes <- function() {
  withSeed(seedOf("local", "boxes"), {
    side <- matrix(runif(600L, 0.04, 0.12), 200L)
    lower <- matrix(runif(600L), 200L) * (1 - side)
    list(lower = lower, upper = lower + side, level = rnorm(200L, 0, 4))
  })
}

localMean <- function(x, boxes = localBoxes()) {
  f <- 2 * (x[, 4L] + x[, 5L])
  for (b in seq_along(boxes$level)) {
    held <- which(x[, 1L] >= boxes$lower[b, 1L] & x[, 1L] < boxes$upper[b, 1L])
    for (j in 2:3) {
      at <- x[held, j]
      held <- held[at >= boxes$lower[b, j] & at < boxes$upper[b, j]]
    }
    f[held] <- f[held] + boxes$level[b]
  }
  f
}

localVariance <- 2.373497

makeLocal <- function(n) {
  force(n)
  function(seed, rep, size) {
    withSeed(seed, {
      x <- matrix(runif((n + 1000L) * 10L), ncol = 10L)
      colnames(x) <- paste0("x", 1:10)
      f <- localMean(x)
      fit <- seq_len(n)
      list(
        x = x[fit, ],
        y = f[fit] + rnorm(n, 0, sqrt(localVariance / 2)),
        xNew = x[-fit, ],
        fNew = f[-fit]
      )
    })
  }
}

## ----------------------------------------------------- treatment effects

# Hahn, Murray and Carvalho (2020), section 6.1. The text gives x4 two levels
# and x5 three, but g three values and the effect 1 + 2 x2 x5: the labels of
# the two are exchanged there, so g reads the three-level predictor and the
# effect the two-level one. The noise sd is not printed. It is a third of the
# sd of E[y], which is from the authors' later code and not from the paper
# (stochtree, tools/simulations/bcf-sim-study.R at 19097820); so are the two
# levels 0 and 1 at 1/2 and the three equal ones, which the paper leaves open.
makeHahn <- function(n, nonlinear = TRUE, varying = TRUE) {
  force(c(n, nonlinear, varying))
  function(seed, rep, size) {
    withSeed(seed, {
      x <- data.frame(
        x1 = rnorm(n),
        x2 = rnorm(n),
        x3 = rnorm(n),
        x4 = rbinom(n, 1L, 0.5),
        x5 = factor(sample.int(3L, n, replace = TRUE))
      )
      g <- c(2, -1, -4)[as.integer(x$x5)]
      mu <- if (nonlinear) {
        -6 + g + 6 * abs(x$x3 - 1)
      } else {
        1 + g + x$x1 * x$x3
      }
      tau <- if (varying) 1 + 2 * x$x2 * x$x4 else rep(3, n)
      p <- 0.8 * pnorm(3 * mu / sd(mu) - 0.5 * x$x1) + 0.05 + runif(n) / 10
      z <- rbinom(n, 1L, p)
      expected <- mu + tau * z
      list(
        x = x,
        z = z,
        y = expected + rnorm(n, 0, sd(expected) / 3),
        tau = tau,
        scored = rep(TRUE, n),
        population = if (varying) 1 else 3
      )
    })
  }
}

# The contest's repetitions run through its 77 settings in turn, so the first
# 77 are every setting once; past its 100 data sets a setting takes new seeds.
acicSurfaces <- function(setting, iteration) {
  acic <- acicPackage()
  parameters <- if (iteration <= 100L) {
    setting
  } else {
    as.list(acic("parameters_2016")[setting, ])
  }
  withSeed(1L, acic("dgp_2016")(acic("input_2016"), parameters, iteration))
}

# The full size starts at each setting's second data set, the first being the
# published check's. With `n`, that many rows of the same data sets, drawn
# without replacement.
makeAcic <- function(n = NULL) {
  force(n)
  function(seed, rep, size) {
    first <- if (size == "full") 2L else 1L
    d <- acicSurfaces((rep - 1L) %% 77L + 1L, (rep - 1L) %/% 77L + first)
    rows <- seq_along(d$z)
    if (!is.null(n)) {
      rows <- withSeed(seed, sample.int(length(rows), n))
    }
    c(
      # the published error of the individual effects is against these
      if (size == "published") list(outcomes = (d$y.1 - d$y.0)[rows]),
      list(
        x = acicPackage()("input_2016")[rows, ],
        z = d$z[rows],
        y = d$y[rows],
        tau = (d$mu.1 - d$mu.0)[rows],
        scored = d$z[rows] == 1L,
        population = NA_real_,
        estimand = "att"
      )
    )
  }
}

# The contest's predictors with a yes/no outcome: 1,000 of the 4,802 rows are
# fitted and 1,000 others are the new rows. The surfaces are those of setting
# 31, mapped to probabilities as the fixed-truth study of k mapped them
# (kfix-study-data.R): standardized on the controls, slope 1 on the logit, the
# controls' mean probability at `rate`. The full size's surfaces are 10,001 on,
# so that it has none the quick size has used.
makeAcicYesNo <- function(rate) {
  force(rate)
  function(seed, rep, size) {
    first <- if (size == "full") 10000L else 100L
    d <- acicSurfaces(31L, first + rep)
    p <- mapSurfaces(list(d$mu.0, d$mu.1), d$z == 0L, 1, rate, "logistic")
    pz <- ifelse(d$z == 1L, p[[2L]], p[[1L]])
    withSeed(seed, {
      rows <- sample.int(length(pz), 2000L)
      fitted <- rows[1:1000]
      new <- rows[1001:2000]
      x <- acicPackage()("input_2016")
      list(
        x = x[fitted, ],
        z = d$z[fitted],
        y = rbinom(1000L, 1L, pz[fitted]),
        tau = (p[[2L]] - p[[1L]])[fitted],
        scored = rep(TRUE, 1000L),
        population = NA_real_,
        xNew = x[new, ],
        zNew = d$z[new],
        pNew = pz[new]
      )
    })
  }
}

## ------------------------------------------------- inside a larger model

# Dorie, Perrett, Hill and Goodrich (2022), section 6: the infant health study's
# 747 children, response surface C, and the mother's age (26 levels) as the
# group, with a varying intercept and a varying slope of treatment. The effect
# on the treated averages 4 in every data set. Coefficients, group variances
# and the age classes are those of the paper's code (stan4bart, ihdp/sim.R);
# the slope is by mother's age, as the paper has it, where that code reads the
# site.
ihdpGrouped <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      con <- gzfile(sourceFile("ihdp", "sim.data.gz"))
      d <- utils::read.table(con, header = TRUE, sep = "\t")
      d <- subset(d, treat != 1 | momwhite != 0)
      numeric <- c("bw", "b.head", "preterm", "birth.o", "nnhealth")
      binary <- strsplit(
        paste(
          "sex twin b.marr mom.lths mom.hs mom.scoll cig first booze drugs",
          "work.dur prenatal ark ein har mia pen tex was"
        ),
        " "
      )[[1L]]
      x <- as.matrix(d[, c(numeric, binary)])
      x[, numeric] <- scale(x[, numeric])
      second <- stats::model.matrix(
        stats::as.formula(paste(
          "~ .^2 +",
          paste0("I(", numeric, "^2)", collapse = " + ")
        )),
        as.data.frame(x)
      )[, -1L]
      decomposition <- qr(cbind(1, second))
      kept <- decomposition$pivot[seq_len(decomposition$rank)] - 1L
      second <- second[, setdiff(kept, c(0L, seq_len(ncol(x))))]
      cache <<- list(
        x = x,
        second = second,
        z = d$treat,
        g = factor(pmin(pmax(d$momage, 15), 40))
      )
    }
    cache
  }
})

makeGrouped <- function(seed, rep, size) {
  d <- ihdpGrouped()
  n <- length(d$z)
  sdGroup <- sqrt(c(1, 0.5))
  withSeed(seed, {
    mu <- lapply(1:2, function(arm) {
      main <- sample(
        c(0, 1, 2),
        ncol(d$x) + 1L,
        replace = TRUE,
        prob = c(0.6, 0.3, 0.1)
      )
      second <- sample(
        c(0, 0.5, 1),
        ncol(d$second),
        replace = TRUE,
        prob = c(0.8, 0.15, 0.05)
      )
      drop(cbind(1, d$x) %*% main + d$second %*% second)
    })
    b <- matrix(rnorm(2L * nlevels(d$g)), ncol = 2L) %*% diag(sdGroup)
    tau <- mu[[2L]] - mu[[1L]] + b[as.integer(d$g), 2L]
    tau <- tau - mean(tau[d$z == 1]) + 4
    list(
      x = as.data.frame(d$x),
      z = d$z,
      g = d$g,
      y = mu[[1L]] + b[as.integer(d$g), 1L] + tau * d$z + rnorm(n),
      tau = tau,
      scored = d$z == 1,
      population = NA_real_,
      sdGroup = sdGroup
    )
  })
}

## ------------------------------------------------------------- real data

# TabArena's sets as OpenML serves them, with the benchmark's own splits: three
# folds, ten repeats up to 2,500 rows and three above. Repetition r is fold
# (r - 1) %% 3 of repeat (r - 1) %/% 3.
tabarena <- function() {
  utils::read.csv(file.path(harnessDir(), "tabarena.csv"))
}

# An ARFF file as OpenML writes it, which foreign's reader refuses: integer
# columns, names in quotes, and quotes escaped by a backslash. Nominal and
# text columns are factors, their levels sorted by byte.
readArff <- function(path) {
  lines <- readLines(path, warn = FALSE)
  start <- grep("^@data", lines, ignore.case = TRUE)[1L]
  header <- grep(
    "^@attribute",
    lines[seq_len(start)],
    ignore.case = TRUE,
    value = TRUE
  )
  pattern <- paste0(
    "^@attribute[[:space:]]+('[^']*'|\"[^\"]*\"|[^[:space:]]+)",
    "[[:space:]]+(.*)$"
  )
  name <- gsub("['\"]", "", sub(pattern, "\\1", header, ignore.case = TRUE))
  type <- tolower(trimws(sub(pattern, "\\2", header, ignore.case = TRUE)))
  body <- lines[-seq_len(start)]
  body <- body[nzchar(body) & !startsWith(body, "%")]
  number <- type %in% c("integer", "real", "numeric")
  mark <- "\001"
  d <- utils::read.table(
    text = gsub("\\'", mark, body, fixed = TRUE),
    sep = ",",
    quote = "'\"",
    na.strings = "?",
    comment.char = "",
    strip.white = TRUE,
    col.names = name,
    check.names = FALSE,
    colClasses = ifelse(number, "numeric", "character")
  )
  d[!number] <- lapply(d[!number], function(x) {
    x <- gsub("\\", "", gsub(mark, "'", x, fixed = TRUE), fixed = TRUE)
    factor(x, levels = sort(unique(x), method = "radix"))
  })
  if (nrow(d) != length(body)) {
    stop("read ", nrow(d), " of ", length(body), " rows of ", path)
  }
  d
}

makeReal <- function(row) {
  force(row)
  set <- paste0("openml-", row$data_id)
  function(seed, rep, size) {
    d <- readArff(sourceFile(set, "data.arff"))
    splits <- readArff(sourceFile(set, "splits.arff"))
    splits <- splits[
      splits$fold == (rep - 1L) %% 3L & splits$`repeat` == (rep - 1L) %/% 3L,
    ]
    rows <- lapply(c(TRAIN = "TRAIN", TEST = "TEST"), function(type) {
      as.integer(splits$rowid[splits$type == type]) + 1L
    })
    stopifnot(
      nrow(d) == row$rows,
      setequal(unlist(rows), seq_len(nrow(d))),
      !anyDuplicated(unlist(rows))
    )
    y <- d[[row$target]]
    if (row$outcome == "yesno") {
      # the rarer class is the event; the scores do not depend on which is
      y <- as.character(y)
      y <- as.integer(y == names(which.min(table(y))))
    }
    x <- d[setdiff(names(d), row$target)]
    names(x) <- make.names(names(x), unique = TRUE)
    list(
      x = x[rows$TRAIN, , drop = FALSE],
      y = as.numeric(y[rows$TRAIN]),
      xNew = x[rows$TEST, , drop = FALSE],
      yNew = as.numeric(y[rows$TEST])
    )
  }
}

## ---------------------------------------------------------- the problems

# `quick` and `full` are repetitions, 0 for a problem the size leaves out;
# `published` marks what only the check against published numbers runs. `cost`
# orders the jobs, most expensive first: core-seconds of a default fit. `study`
# names the question whose own problem it is; the suite's have none. Where the
# repetitions run through a fixed list of settings in turn, `settings` is how
# many.
problem <- function(
  kind,
  make,
  quick,
  full,
  cost,
  yesno = FALSE,
  real = FALSE,
  study = "",
  settings = 1L
) {
  list(
    kind = kind,
    make = make,
    reps = c(quick = quick, full = full),
    cost = cost,
    yesno = yesno,
    real = real,
    study = study,
    settings = settings
  )
}

ownProblem <- function(study, kind, make, full, cost, ...) {
  problem(kind, make, 0L, full, cost, study = study, ...)
}

# The setting of each repetition, NULL where there is no list of them.
settingsOf <- function(name, rep) {
  settings <- problems[[name]]$settings
  if (isTRUE(settings > 1L)) (rep - 1L) %% settings + 1L
}

problems <- c(
  list(
    friedman = problem("known", makeFriedman(500L, 10L, 1), 25L, 100L, 2),
    friedmanLow = problem("known", makeFriedman(500L, 10L, 0.25), 25L, 100L, 2),
    friedman100 = problem("known", makeFriedman(500L, 100L, 1), 0L, 100L, 2),
    index10k = problem(
      "known",
      makeHeHahn(10000L, "singleindex"),
      0L,
      100L,
      20
    ),
    trig10k = problem("known", makeHeHahn(10000L, "trigpoly"), 0L, 100L, 20),
    index100k = problem(
      "known",
      makeHeHahn(100000L, "singleindex"),
      0L,
      10L,
      300
    ),
    trig100k = problem("known", makeHeHahn(100000L, "trigpoly"), 0L, 10L, 300),
    hahn250 = problem("effects", makeHahn(250L), 0L, 200L, 6),
    hahn500 = problem("effects", makeHahn(500L), 25L, 200L, 8),
    acic = problem("effects", makeAcic(), 0L, 231L, 40, settings = 77L),
    acicYesNo30 = problem(
      "effects",
      makeAcicYesNo(0.30),
      25L,
      200L,
      15,
      yesno = TRUE
    ),
    acicYesNo05 = problem(
      "effects",
      makeAcicYesNo(0.05),
      0L,
      200L,
      15,
      yesno = TRUE
    ),
    ihdpGrouped = problem("groups", makeGrouped, 25L, 200L, 30)
  ),
  local({
    own <- function(...) ownProblem("n-trees", ...)
    list(
      index500 = own("known", makeHeHahn(500L, "singleindex"), 100L, 2),
      trig500 = own("known", makeHeHahn(500L, "trigpoly"), 100L, 2),
      index1k = own("known", makeHeHahn(1000L, "singleindex"), 100L, 3),
      trig1k = own("known", makeHeHahn(1000L, "trigpoly"), 100L, 3),
      friedman10k = own("known", makeFriedman(10000L, 10L, 1), 100L, 20),
      friedman100k = own("known", makeFriedman(100000L, 10L, 1), 10L, 300),
      local10k = own("known", makeLocal(10000L), 100L, 20),
      local100k = own("known", makeLocal(100000L), 10L, 300),
      acic1k = own("effects", makeAcic(1000L), 231L, 11, settings = 77L)
    )
  }),
  local({
    sets <- tabarena()
    made <- lapply(seq_len(nrow(sets)), function(i) {
      problem(
        "real",
        makeReal(sets[i, ]),
        0L,
        if (sets$listed[i]) sets$splits[i] else 0L,
        sets$rows[i] / 250,
        yesno = sets$outcome[i] == "yesno",
        real = TRUE
      )
    })
    names(made) <- paste0("real.", sets$name)
    made
  })
)

# The designs whose BART results are published, at the published sizes: run at
# size "published" only.
publishedProblems <- list(
  chipman = problem("known", makeFriedman(100L, 10L, 1), 0L, 0L, 1),
  chipmanTraining = problem(
    "known",
    makeFriedman(100L, 10L, 1, training = TRUE),
    0L,
    0L,
    1
  ),
  # He and Hahn's table 4 as their script has it (JingyuHe/XBART at 7c72084,
  # tests/test_BART_init.R). It differs from index10k and trig10k under the arm
  # heHahn in two settings: the predictors are uniform on -2 to 2, not standard
  # normal, and BART has 30 trees, not 200 (the arm heHahn30). The rows, the
  # number of predictors, the functions, the noise and the chain are the same.
  # The script fits the BART package and scores 5,000 new rows, the suite 1,000.
  # That the script made the table is inferred from its columns and from most of
  # the difference in coverage and width going away at its settings.
  index10kUniform = problem(
    "known",
    makeHeHahn(10000L, "singleindex", "uniform"),
    0L,
    0L,
    10
  ),
  trig10kUniform = problem(
    "known",
    makeHeHahn(10000L, "trigpoly", "uniform"),
    0L,
    0L,
    10
  )
)
for (n in c(250L, 500L)) {
  for (nonlinear in c(FALSE, TRUE)) {
    for (varying in c(FALSE, TRUE)) {
      publishedProblems[[paste0(
        "hahn",
        n,
        if (nonlinear) "Nonlinear" else "Linear",
        if (varying) "Varying" else "Constant"
      )]] <- problem("effects", makeHahn(n, nonlinear, varying), 0L, 0L, 6)
    }
  }
}

# Said wherever a problem is listed.
ownMark <- function(p) {
  if (nzchar(p$study)) paste0(", ", p$study, "'s own") else ""
}

allProblems <- function(size) {
  own <- listOf(size)
  if (!is.null(own)) {
    own$problems()
  } else if (size == "published") {
    c(publishedProblems, problems)
  } else {
    problems
  }
}

# The data of one repetition, with the seeds: `fit` for the sampler, of which
# an arm may ask for a second stream, `noise` for predictive draws.
problemData <- function(name, size, rep) {
  p <- allProblems(size)[[name]]
  d <- p$make(seedOf(name, size, rep, "data"), as.integer(rep), size)
  d$kind <- p$kind
  d$yesno <- p$yesno
  d$x <- as.data.frame(d$x)
  if (!is.null(d$xNew)) {
    d$xNew <- as.data.frame(d$xNew)
  }
  d
}

# A checksum of the data to 8 significant digits, so that it does not depend
# on the last bits of a platform's math library.
dataChecksum <- function(d) {
  d <- d[!vapply(d, is.character, NA)]
  values <- unlist(rapply(d, as.numeric, how = "list"), use.names = FALSE)
  path <- tempfile()
  on.exit(unlink(path))
  writeBin(signif(values, 8L), path, endian = "little")
  substr(unname(tools::md5sum(path)), 1L, 12L)
}
