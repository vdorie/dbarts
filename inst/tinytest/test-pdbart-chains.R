# pdbart and pd2bart return each chain's draws where the fit does: a margin of
# chains where it keeps them apart, one after another where it combines them.
# The draws of each chain are the averages of predict's for that chain.
suppressMessages(library(survival))

set.seed(1)
n <- 40L
df <- data.frame(x = rnorm(n), z = rnorm(n), w = runif(n))
df$y <- df$x + rnorm(n)
df$time <- sample(1:4, n, TRUE)
df$status <- rbinom(n, 1L, 0.7)
several <- ~ forest(x) + forest(x + z, basis = w)
kinds <- list(
  one = list(y ~ x + z),
  variance = list(y ~ x + z, variance = ~x),
  several = list(update(several, y ~ .)),
  hazard = list(update(several, Surv(time, status) ~ .), family = "hazard")
)
levs <- list(c(-1, 0, 1), c(-0.5, 0.5))
grid <- expand.grid(x = levs[[1L]], z = levs[[2L]])

for (kind in names(kinds)) {
  for (n.chains in 1:2) {
    for (combineChains in c(TRUE, FALSE)) {
      info <- paste(kind, n.chains, combineChains)
      fit <- do.call(
        bart,
        c(
          kinds[[kind]],
          list(
            data = df,
            n.trees = 5L,
            n.samples = 7L,
            n.burn = 3L,
            n.chains = n.chains,
            n.threads = 1L,
            seed = 2L,
            verbose = FALSE,
            keepTrees = TRUE,
            combineChains = combineChains
          )
        )
      )
      type <- if (kind == "hazard") {
        list(type = "survival", times = c(1, 3))
      } else {
        list(type = "ev")
      }
      # chains x draws (x times) x settings, by hand
      byChain <- function(settings) {
        simplify2array(lapply(seq_len(nrow(settings)), function(i) {
          rows <- df
          rows[names(settings)] <- as.list(settings[i, , drop = FALSE])
          drawn <- do.call(
            predict,
            c(list(fit, rows, combineChains = FALSE), type)
          )
          rowMeans(drawn, dims = length(dim(drawn)) - 1L)
        }))
      }
      # as the fit has its chains
      asFit <- function(draws) {
        dims <- dim(draws)
        if (n.chains > 1L && !combineChains) {
          return(draws)
        }
        draws <- aperm(draws, c(2L, 1L, seq_along(dims)[-(1:2)]))
        array(draws, c(prod(dims[1:2]), dims[-(1:2)]))
      }
      args <- c(list(fit, pl = FALSE), type)
      one <- do.call(pdbart, c(args, list(xind = "x", levs = levs[1L])))
      two <- do.call(pd2bart, c(args, list(xind = c("x", "z"), levs = levs)))
      for (drawn in list(
        list(one$fd[[1L]], asFit(byChain(grid[1:3, "x", drop = FALSE]))),
        list(two$fd, asFit(byChain(grid)))
      )) {
        expect_equal(dim(drawn[[1L]]), dim(drawn[[2L]]), info = info)
        expect_equal(
          drawn[[1L]],
          drawn[[2L]],
          check.attributes = FALSE,
          info = info
        )
      }
      # and the counts that a summary reads are the fit's, chain by chain
      counts <- dbarts:::bartDrawsArray(fit, "varcount")
      stored <- extract(fit, type = "varcount", combineChains = FALSE)
      expect_equal(dim(counts), c(7L, n.chains, prod(dim(stored)[-(1:2)])))
      expect_equal(as.vector(aperm(counts, c(2L, 1L, 3L))), as.vector(stored))
    }
  }
}
expect_identical(
  summary(fit, vars = "varcount")$stats$variable[c(1L, 4L)],
  c("varcount[x,forest1]", "varcount[x,w]")
)
