# What a prior of a variance forest expects between the rows of one data set, from
# draws of the prior, and how far apart the rows of the strongly varying settings are.
# Needs dbarts alone.
library(dbarts)
set.seed(11)
n <- 500L
x <- matrix(runif(n * 15L), n, dimnames = list(NULL, paste0("x", 1:15)))
y <- rnorm(n)
spreadOver <- function(l) exp(diff(quantile(l, c(0.05, 0.95), names = FALSE)))
priors <- list(
  `width 2.8, today's` = c(3, 0.9),
  `width 2.1` = c(4.743, 0.571),
  `width 1.7` = c(8.44, 0.55)
)
for (name in names(priors)) {
  df <- priors[[name]][1L]
  quant <- priors[[name]][2L]
  sampler <- dbarts(
    x,
    y,
    sigest = 1,
    family = gaussian(sigma = chisq(df, quant)),
    variance = TRUE,
    n.trees = 5L,
    control = dbartsControl(n.chains = 1L, n.threads = 1L, verbose = FALSE)
  )
  # a row for each draw: the log noise sd of every row of the data
  logs <- t(replicate(3000L, {
    sampler$sampleVarianceForestFromPrior()
    log(sampler$getVariance()[, 1L]) / 2
  }))
  ratio <- apply(logs, 1L, spreadOver)
  cat(sprintf(
    paste(
      "%s: a row's noise sd within %.1f times the center; shared by all rows",
      "%.2f; the 95 over the 5 percent point of the rows, median %.1f, %.1f to %.1f\n"
    ),
    name,
    exp(1.96 * mean(apply(logs, 2L, sd))),
    var(rowMeans(logs)) / mean(apply(logs, 2L, var)),
    median(ratio),
    quantile(ratio, 0.025),
    quantile(ratio, 0.975)
  ))
}
u <- matrix(runif(5e6), ncol = 5L)
friedman <- 10 * sin(pi * u[, 1L] * u[, 2L]) + 20 * (u[, 3L] - 0.5)^2
friedman <- friedman + 10 * u[, 4L] + 5 * u[, 5L]
cat(sprintf("strongly varying noise: %.1f\n", spreadOver(friedman / 10 - 1.5)))
