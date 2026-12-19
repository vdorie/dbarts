# dbartsControl(freshLatentsAfterChange) on a logistic sampler whose rows, at weight
# 1,000 near log-odds 0, take the accept-or-keep step under the rule: a
# sampler nothing changes between sweeps steps; once changed between sweeps,
# no row steps at any sweep from then on; set off through $setControl, rows
# step again, as they do where it is set off at creation
# (test-flags-take-numbers.R refuses a value not TRUE or FALSE).

n <- 40L
x <- cbind((seq_len(n) - 1L) %% 4L / 4, (seq_len(n) - 1L) %% 5L / 5)
y <- as.double((seq_len(n) - 1L) %/% 20L)
w <- rep(1000, n)
latentControl <- function(fresh = TRUE) {
  dbarts::dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    updateState = FALSE,
    seed = 11L,
    freshLatentsAfterChange = fresh
  )
}
sampler <- dbarts::dbarts(
  x,
  y,
  weights = w,
  family = "logistic",
  n.trees = 5L,
  control = latentControl()
)
stepsOver <- function(sampler, sweeps = 8L) {
  before <- sampler$getLatentStepCounts()[1L, "steps"]
  for (i in seq_len(sweeps)) {
    invisible(sampler$run(0L, 1L))
  }
  unname(sampler$getLatentStepCounts()[1L, "steps"] - before)
}

invisible(sampler$run(1L, 1L))
expect_true(stepsOver(sampler) > 0)
sampler$setWeights(replace(w, 5L, 1001))
expect_identical(stepsOver(sampler), 0)
expect_identical(stepsOver(sampler), 0)
sampler$setControl(latentControl(fresh = FALSE))
expect_true(stepsOver(sampler) > 0)

# set off at creation, rows step after a change
off <- dbarts::dbarts(
  x,
  y,
  weights = w,
  family = "logistic",
  n.trees = 5L,
  control = latentControl(fresh = FALSE)
)
invisible(off$run(1L, 1L))
off$setWeights(replace(w, 5L, 1001))
expect_true(stepsOver(off) > 0)

rm(n, x, y, w, latentControl, sampler, off, stepsOver)
