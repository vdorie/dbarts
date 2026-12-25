# Compares what standalone_consumer and spec_append printed, one file each, with
# the draws of the samplers the installed dbarts makes of the same data, seed
# and settings: they are to be the same numbers. The installed dbarts is to be
# one that this tree built, since the programs' support library is configured
# as it was.
#
# Usage: Rscript standalone_draws.R consumer.txt appended.txt

suppressPackageStartupMessages(library(dbarts))

if (dbarts:::buildInfo()$fp.contract == "fast") {
  cat("standalone-draws: skipped, since the installed dbarts fuses products\n")
  quit(status = 0L)
}

if (dbarts:::buildInfo()$mode == "reference") {
  cat(
    "standalone-draws: skipped, since the installed dbarts is the reference",
    "build, which adds up rows in another order than these programs may\n"
  )
  quit(status = 0L)
}

lines <- unlist(lapply(commandArgs(trailingOnly = TRUE), readLines))
words <- strsplit(lines, " ", fixed = TRUE)
printed <- lapply(words, function(line) as.numeric(line[-1L]))
names(printed) <- vapply(words, `[[`, "", 1L)

x <- matrix(printed$data.x, ncol = 3L)
x.test <- matrix(printed$data.xTest, ncol = 3L)
control <- dbartsControl(
  n.chains = 2L,
  n.threads = 1L,
  n.samples = 4L,
  keepTrees = TRUE,
  updateState = FALSE,
  seed = 31L
)
treated <- factor(printed$data.basis[seq_len(nrow(x))] == 0)
samplers <- list(
  gaussian = dbarts(
    x,
    printed$data.y,
    test = x.test,
    sigest = 1,
    n.trees = 12L,
    control = control
  ),
  drawnSd = dbarts(
    x,
    printed$data.y,
    test = x.test,
    sigest = 1,
    n.trees = 12L,
    leaf.prior = normal(sd = invchi(1.5, 1.5)),
    control = control
  ),
  student = dbarts(
    x,
    printed$data.y,
    test = x.test,
    sigest = 1,
    n.trees = 12L,
    family = "student",
    control = control
  ),
  probit = dbarts(
    x,
    printed$data.yBinary,
    test = x.test,
    n.trees = 12L,
    family = "probit",
    control = control
  ),
  treated = dbarts(
    x,
    printed$data.y,
    sigest = 1,
    n.trees = 12L,
    forests = list(
      forest(amplitude = student(1), sd = 3),
      forest(basis = ~treated, n.trees = 5L)
    ),
    control = control
  )
)

# R's own names for what the programs print
channels <- c(
  train = "train",
  test = "test",
  sigma = "sigma",
  k = "k",
  residualDf = "resid.df"
)
differ <- character()
numCompared <- 0L
for (name in names(samplers)) {
  drawn <- samplers[[name]]$run(3L, 4L)[channels]
  names(drawn) <- names(channels)
  if (name != "treated") {
    drawn$predicted <- samplers[[name]]$predict(x.test)
  }
  drawn <- drawn[!vapply(drawn, is.null, NA)]
  # a probit sampler's sigma is 1, which R does not return
  if (name == "probit") {
    drawn$sigma <- rep(1, 8L)
  }
  names(drawn) <- paste0(name, ".", names(drawn))
  ours <- grep(paste0("^", name, "\\."), names(printed), value = TRUE)
  differ <- c(differ, setdiff(ours, names(drawn)), setdiff(names(drawn), ours))
  for (channel in intersect(names(drawn), ours)) {
    numCompared <- numCompared + 1L
    if (!identical(as.vector(drawn[[channel]]), printed[[channel]])) {
      differ <- c(differ, channel)
    }
  }
}
if (length(differ) > 0L) {
  stop("standalone-draws: not R's draws: ", toString(differ))
}
cat("standalone-draws:", numCompared, "channels are R's draws\n")
