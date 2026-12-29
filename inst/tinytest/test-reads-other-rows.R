# readsOtherRows() is not exported: stan4bart and bartCause call it for a term
# written with a treatment
readsOtherRows <- getFromNamespace("readsOtherRows", "dbarts")

set.seed(3)
sizes <- list(
  c(20L, 20L),
  c(21L, 21L),
  c(20L, 24L),
  c(18L, 23L),
  c(6L, 8L),
  c(2L, 2L),
  c(1L, 9L),
  c(9L, 1L)
)
for (size in sizes) {
  info <- paste(size, collapse = " and ")
  arm <- c(sample(rep(0:1, size)), NA)
  x <- rnorm(length(arm))
  others <- list(
    function(z) z - mean(z, na.rm = TRUE),
    function(z) z / sum(z, na.rm = TRUE),
    function(z) z * sum(z == 1, na.rm = TRUE),
    function(z) x + ave(x, z),
    function(z) cbind(x, z - mean(z, na.rm = TRUE)),
    function(z) ifelse(mean(z, na.rm = TRUE) == mean(arm, na.rm = TRUE), x, z),
    function(z) z - mean(z, na.rm = TRUE) + rnorm(length(z))
  )
  own <- list(
    function(z) z * x,
    function(z) factor(z, 0:1, c("no", "yes")),
    function(z) paste(z, x > 0),
    function(z) x > 0 & z == 1,
    function(z) cbind(x, z),
    function(z) 2,
    function(z) NULL,
    # random numbers alone, as many as one arm has too
    function(z) z * x + rnorm(length(z)),
    function(z) replace(x, which(z == 1), rnorm(sum(z == 1, na.rm = TRUE))),
    function(z) sample(c("a", "b"), length(z), TRUE)
  )
  expect_true(all(vapply(others, readsOtherRows, NA, arm = arm)), info = info)
  expect_false(any(vapply(own, readsOtherRows, NA, arm = arm)), info = info)
}

# a value that is missing for the rows at the other treatment is the caller's to
# refuse, and the generator is left as it was
arm <- rep(0:1, 10L)
few <- function(z) if (sum(z) == 10L && z[1L] == 0L) z
expect_false(readsOtherRows(arm, few))
set.seed(4)
state <- .GlobalEnv$.Random.seed
readsOtherRows(arm, function(z) z + rnorm(20L))
expect_identical(.GlobalEnv$.Random.seed, state)
rm(".Random.seed", envir = globalenv())
readsOtherRows(arm, function(z) z + rnorm(20L))
expect_false(exists(".Random.seed", globalenv(), inherits = FALSE))
set.seed(4)
