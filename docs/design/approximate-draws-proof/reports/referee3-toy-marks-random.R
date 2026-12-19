## Random-parameter and lazy-step versions of toy-marks.R (same chain, same marks).
set.seed(2)
rdir <- function(k) { x <- rexp(k); x / sum(x) }
S <- expand.grid(th = 1:2, a = 0:1, om = 1:2, m = 0:1); n <- nrow(S)
idx <- function(th, a, om, m) which(S$th == th & S$a == a & S$om == om & S$m == m)
run <- function(p0, p1, cc, g, qp, lazy = NULL) {
  stepK <- function(th) {
    if (!is.null(lazy)) return((1 - lazy) * matrix(cc[th, ], 2, 2, byrow = TRUE) + lazy * diag(2))
    K <- matrix(0, 2, 2)
    for (x in 1:2) for (y in 1:2) if (x != y)
      K[x, y] <- qp[th, y] * min(1, cc[th, y] * qp[th, x] / (cc[th, x] * qp[th, y]))
    diag(K) <- 1 - rowSums(K); K
  }
  pext <- function(th, a, om) if (a == 0) p0[th] * g[om] else p1[th] * cc[th, om]
  res <- c()
  for (variant in c("marks", "step", "fresh")) {
    L <- matrix(0, n, n); Tr <- L; M <- L
    for (s in 1:n) {
      th <- S$th[s]; a <- S$a[s]; om <- S$om[s]; m <- S$m[s]
      if (a == 0) L[s, s] <- 1 else {
        fresh <- switch(variant, marks = m == 1, step = FALSE, fresh = TRUE)
        for (y in 1:2) L[s, idx(th, 1, y, 0)] <- if (fresh) cc[th, y] else stepK(th)[om, y]
      }
      w <- if (a == 0) p0 else p1 * cc[, om]; w <- w / sum(w)
      for (t in 1:2) Tr[s, idx(t, a, om, m)] <- w[t]
      w <- c(pext(th, 0, om), pext(th, 1, om)); w <- w / sum(w)
      M[s, idx(th, 0, om, 1)] <- M[s, idx(th, 0, om, 1)] + w[1]
      m1 <- if (a == 0) 1 else m
      M[s, idx(th, 1, om, m1)] <- M[s, idx(th, 1, om, m1)] + w[2]
    }
    P <- L %*% Tr %*% M
    e <- eigen(t(P)); st <- Re(e$vectors[, which.max(Re(e$values))]); st <- st / sum(st)
    marg <- tapply(st, list(S$th, S$a), sum)
    res[variant] <- sum(abs(marg - cbind(p0, p1))) / 2
  }
  res
}
mk <- function() { p <- rdir(4); list(p0 = p[1:2], p1 = p[3:4],
  cc = rbind(rdir(2), rdir(2)), g = rdir(2), qp = rbind(rdir(2), rdir(2))) }
out <- t(replicate(2000, do.call(run, mk())))
cat("pseudo-prior toy, 2000 random: TV of (theta, a) from target, marks max", signif(max(out[, "marks"]), 3),
    "median", signif(median(out[, "marks"]), 3), "; step max", signif(max(out[, "step"]), 3),
    "fresh max", signif(max(out[, "fresh"]), 3), "\n")
z <- mk()
for (eps in c(0.5, 0.01, 1e-4))
  cat(sprintf("lazy step keeping with prob %g: TV(theta,a) marks %.3g\n", eps, do.call(run, c(z, lazy = eps))["marks"]))
