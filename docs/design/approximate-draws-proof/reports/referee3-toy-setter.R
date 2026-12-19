## Exact finite-state check of Theorem thm:setters(a) with the engine's marks, for
## a fixed set of rows: a contract-C outer step (Gibbs on phi given theta and
## omega) whose setter marks only the rows it changed (setPredictor's moved rows,
## setWeights' changed rows), the marked row drawn fresh at the next sweep's
## start, an unmarked one stepped (IMH). One row; phi, theta, omega in {1,2};
## c(omega | phi, theta) the row's latent conditional, p(phi, theta) their joint.
## Also: the lazy variant of the step (keeps with probability eps, else a fresh
## draw), to show the bias scales with how often the step keeps.
set.seed(1)
run <- function(pt, cc, qp, lazy = NULL) {
  ## pt[phi, theta]; cc[phi, theta, omega]; qp[phi, theta, omega] IMH proposal
  stepK <- function(ph, th) {
    if (!is.null(lazy)) return((1 - lazy) * matrix(cc[ph, th, ], 2, 2, byrow = TRUE) + lazy * diag(2))
    K <- matrix(0, 2, 2)
    for (x in 1:2) for (y in 1:2) if (x != y)
      K[x, y] <- qp[ph, th, y] * min(1, cc[ph, th, y] * qp[ph, th, x] / (cc[ph, th, x] * qp[ph, th, y]))
    diag(K) <- 1 - rowSums(K); K
  }
  S <- expand.grid(ph = 1:2, th = 1:2, om = 1:2, m = 0:1); n <- nrow(S)
  idx <- function(ph, th, om, m) which(S$ph == ph & S$th == th & S$om == om & S$m == m)
  joint <- function(ph, th, om) pt[ph, th] * cc[ph, th, om]
  res <- c()
  for (variant in c("marks", "step", "fresh")) {
    L <- matrix(0, n, n); Tr <- L; M <- L
    for (s in 1:n) {
      ph <- S$ph[s]; th <- S$th[s]; om <- S$om[s]; m <- S$m[s]
      fresh <- switch(variant, marks = m == 1, step = FALSE, fresh = TRUE)
      for (y in 1:2) L[s, idx(ph, th, y, 0)] <- if (fresh) cc[ph, th, y] else stepK(ph, th)[om, y]
      w <- sapply(1:2, function(t) joint(ph, t, om)); w <- w / sum(w)
      for (t in 1:2) Tr[s, idx(ph, t, om, m)] <- w[t]
      w <- sapply(1:2, function(f) joint(f, th, om)); w <- w / sum(w)
      for (f in 1:2) {
        mm <- if (f != ph) 1 else m
        M[s, idx(f, th, om, mm)] <- M[s, idx(f, th, om, mm)] + w[f]
      }
    }
    P <- L %*% Tr %*% M
    e <- eigen(t(P)); st <- Re(e$vectors[, which.max(Re(e$values))]); st <- st / sum(st)
    marg <- tapply(st, list(S$ph, S$th, S$om), sum)
    tgt <- array(0, c(2, 2, 2)); for (a in 1:2) for (b in 1:2) for (o in 1:2) tgt[a, b, o] <- joint(a, b, o)
    res[variant] <- sum(abs(marg - tgt)) / 2
  }
  res
}
rdir <- function(k) { x <- rexp(k); x / sum(x) }
mk <- function() {
  pt <- matrix(rdir(4), 2, 2)
  cc <- array(0, c(2, 2, 2)); qp <- cc
  for (a in 1:2) for (b in 1:2) { cc[a, b, ] <- rdir(2); qp[a, b, ] <- rdir(2) }
  list(pt = pt, cc = cc, qp = qp)
}
out <- t(replicate(2000, { z <- mk(); run(z$pt, z$cc, z$qp) }))
cat("random toys, 2000: max TV marks", signif(max(out[, "marks"]), 3),
    " median", signif(median(out[, "marks"]), 3),
    "; max TV step", signif(max(out[, "step"]), 3), " fresh", signif(max(out[, "fresh"]), 3), "\n")
z <- mk()
for (eps in c(0.5, 0.1, 0.01, 1e-3, 1e-4))
  cat(sprintf("lazy step keeping with prob %g: TV marks %.3g\n", eps, run(z$pt, z$cc, z$qp, lazy = eps)["marks"]))
