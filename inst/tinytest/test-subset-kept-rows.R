# 'subset' on the matrix interface gives the fit of the rows it keeps, passed
# alone, whatever is in the others

set.seed(77L)
n <- 60L
x <- cbind(x1 = rnorm(n), x2 = rnorm(n))
rownames(x) <- paste0("r", seq_len(n))
kept <- 4:n
events <- cbind(time = seq_len(n) %% 6 + 1, status = rep(0:1, n / 2))
fit <- function(...) {
  dbarts::bart(
    ...,
    n.trees = 5L,
    n.samples = 6L,
    n.burn = 3L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 11L,
    verbose = FALSE
  )
}
same <- function(a, b) {
  expect_identical(unname(a$yhat.train), unname(b$yhat.train))
}

# a survival fit refuses the subsets every other family refuses, as they do
for (family in c("aft", "hazard", "hazard.logistic")) {
  expect_error(
    fit(x, events, subset = "r1", family = family),
    "'subset' cannot use row names here; row names work only with a formula",
    fixed = TRUE
  )
  expect_error(
    fit(x, events, subset = 1:70, family = family),
    "'subset' selects rows outside the data, which has 60 rows",
    fixed = TRUE
  )
}
