# $setResponse on the survival samplers. An aft sampler reads a Surv, or a
# two-column (time, status) matrix or data frame, as creation does: the times
# are logged and the status installed. A hazard sampler's response is its
# per-period event rows, so it refuses a survival response and names $setData.

if (!requireNamespace("survival", quietly = TRUE)) {
  exit_file("survival is not installed")
}
Surv <- survival::Surv

set.seed(31L)
n <- 40L
x <- matrix(runif(n * 2L), n, 2L)
control <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 5L,
  n.burn = 0L,
  updateState = FALSE,
  seed = 5L
)
time <- rexp(n) + 0.1
status <- rbinom(n, 1L, 0.7)
newTime <- time * 1.5
newStatus <- rbinom(n, 1L, 0.5)
makeAft <- function() {
  dbarts(
    x,
    cbind(time, status),
    family = "aft",
    control = control,
    n.trees = 5L
  )
}

# ---- aft: a Surv, a matrix and a frame are read as creation reads them ----
reference <- makeAft()
reference$setResponse(log(newTime), status = newStatus)
for (given in list(
  Surv(newTime, newStatus),
  cbind(newTime, newStatus),
  data.frame(newTime, newStatus)
)) {
  aft <- makeAft()
  aft$setResponse(given)
  expect_identical(aft$data@y, reference$data@y)
  expect_identical(aft$data@status, reference$data@status)
  # the sampler goes on from the same state as a call in log times
  expect_identical(
    aft$run(3L, 2L)$train,
    {
      replay <- makeAft()
      replay$setResponse(log(newTime), status = newStatus)
      replay$run(3L, 2L)$train
    }
  )
}
# the times are logged, so the sampler's response is not the raw times
expect_false(isTRUE(all.equal(reference$data@y, newTime)))

# a status beside a response that carries its own is refused, and so are
# creation's checks, and a refused call leaves the sampler as it was
aft <- makeAft()
before <- list(y = aft$data@y, status = aft$data@status)
unchanged <- function() {
  expect_identical(aft$data@y, before$y)
  expect_identical(aft$data@status, before$status)
}
expect_error(
  aft$setResponse(Surv(newTime, newStatus), status = newStatus),
  "a Surv or (time, status) response carries its own status; leave 'status' out",
  fixed = TRUE
)
unchanged()
expect_error(
  aft$setResponse(cbind(newTime, newStatus), status = newStatus),
  "carries its own status",
  fixed = TRUE
)
unchanged()
expect_error(
  aft$setResponse(Surv(-newTime, newStatus)),
  "survival times must be finite and positive",
  fixed = TRUE
)
unchanged()
expect_error(
  aft$setResponse(cbind(newTime, newStatus + 1)),
  "survival status must be 0 (censored) or 1 (event)",
  fixed = TRUE
)
unchanged()
expect_error(
  aft$setResponse(Surv(newTime, newStatus, type = "left")),
  "only right-censoring",
  fixed = TRUE
)
unchanged()
expect_error(
  aft$setResponse(cbind(c(NA, newTime[-1L]), newStatus)),
  "response contains missing values",
  fixed = TRUE
)
unchanged()
expect_error(
  aft$setResponse(Surv(newTime[-1L], newStatus[-1L])),
  "y must be of length equal to 40",
  fixed = TRUE
)
unchanged()
# a wider matrix or frame says what an aft sampler takes
for (wide in list(
  cbind(newTime, newStatus, newStatus),
  data.frame(newTime, newStatus, newStatus)
)) {
  expect_error(
    aft$setResponse(wide),
    paste0(
      "an aft sampler's response is a Surv, a two-column (time, status) ",
      "matrix or data frame, or its log times as a vector with 'status' ",
      "beside them; y has 3 columns"
    ),
    fixed = TRUE
  )
  unchanged()
}
# log times as a vector, with or without a status, are as they were
aft$setResponse(log(newTime))
expect_identical(aft$data@y, log(newTime))
expect_identical(aft$data@status, before$status)

# ---- hazard: the response is the per-period event rows ----
hazard <- dbarts(
  x,
  Surv(time, status),
  family = "hazard",
  control = control,
  n.trees = 5L
)
hazardRows <- hazard$data@y
hazardMessage <- paste0(
  "$setResponse: a hazard sampler's response is its per-period event rows, ",
  "one for each subject and period at risk, so it takes no Surv or (time, ",
  "status) pair; give new survival times through ",
  "$setData(dbartsData(Surv(time, status) ~ x, newData))"
)
for (given in list(
  Surv(time, status),
  cbind(time, status),
  data.frame(time, status),
  data.frame(time, status, status)
)) {
  expect_error(hazard$setResponse(given), hazardMessage, fixed = TRUE)
  expect_identical(hazard$data@y, hazardRows)
}
# its own rows are taken
flipped <- 1 - hazardRows
hazard$setResponse(flipped)
expect_identical(hazard$data@y, flipped)

# ---- other samplers keep the wording they had ----
gauss <- dbarts(x, rnorm(n), control = control, n.trees = 5L)
expect_error(
  gauss$setResponse(data.frame(time, status, status)),
  "data frame of 3 columns, and this sampler's response is one column; give a vector, d$y or d[[1]]",
  fixed = TRUE
)
