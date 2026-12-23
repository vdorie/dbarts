# The engine's normal distribution function against R's, on this platform: a
# grid over both tails, points just either side of where its approximations
# meet, the far tails of the log scale, and the arguments that are not finite.

near <- function(x) {
  as.vector(outer(x, c(-2, -1, 0, 1, 2) * .Machine$double.eps, function(x, e) {
    x * (1 + e)
  }))
}
x <- c(
  seq(-40, 40, length.out = 1601L),
  near(c(0.67448975, sqrt(32), 8.2924, 38.4674)),
  near(-c(0.67448975, sqrt(32), 8.2924, 38.4674)),
  near((1:32) / 4),
  2^-(20:60),
  -(10^(2:16)),
  10^(2:16),
  c(0, -Inf, Inf, NaN)
)

for (lower.tail in c(TRUE, FALSE)) {
  for (log.p in c(TRUE, FALSE)) {
    # before 4.5.0 R gives 0 where the probability is below about 2.2e-308
    known <- if (log.p || getRversion() >= "4.5.0") {
      rep_len(TRUE, length(x))
    } else {
      is.nan(x) | abs(x) <= 37.5 | abs(x) >= 38.5
    }
    ours <- .Call(dbarts:::C_dbarts_normalCdf, x[known], lower.tail, log.p)
    r <- pnorm(x[known], lower.tail = lower.tail, log.p = log.p)

    # equal values, the infinite ones and 0 included, or both NaN
    agrees <- ours == r | abs(ours - r) <= 1e-13 * abs(r)
    agrees <- ifelse(is.nan(r), is.nan(ours), agrees %in% TRUE)
    i <- which(!agrees)
    expect_true(
      length(i) == 0L,
      info = paste0(
        c(
          sprintf(
            "lower.tail %s, log.p %s: %d of %d points differ",
            lower.tail,
            log.p,
            length(i),
            length(r)
          ),
          sprintf("pnorm(%a): %a, R's %a", x[known][i], ours[i], r[i])
        ),
        collapse = "\n"
      )
    )
  }
}
