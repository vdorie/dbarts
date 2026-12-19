## Membership drawn with the latents integrated out (p(a | theta) only), the
## engine's marks (entering row drawn fresh, staying row stepped, leaving row
## frozen): the help's first route, in the step region. Same toy as toy-marks.R;
## TV of the (theta, a) marginal and of (theta, a = 1, omega) from the target.
p0 <- c(0.15, 0.25); p1 <- c(0.35, 0.25)
cc <- rbind(c(0.7, 0.3), c(0.2, 0.8)); qp <- rbind(c(0.5, 0.5), c(0.6, 0.4))
imh <- function(th) { K <- matrix(0, 2, 2)
  for (x in 1:2) for (y in 1:2) if (x != y)
    K[x, y] <- qp[th, y] * min(1, cc[th, y] * qp[th, x] / (cc[th, x] * qp[th, y]))
  diag(K) <- 1 - rowSums(K); K }
S <- expand.grid(th = 1:2, a = 0:1, om = 1:2, m = 0:1); n <- nrow(S)
idx <- function(th, a, om, m) which(S$th == th & S$a == a & S$om == om & S$m == m)
for (variant in c("marks", "step")) {
  L <- matrix(0, n, n); Tr <- L; M <- L
  for (s in 1:n) {
    th <- S$th[s]; a <- S$a[s]; om <- S$om[s]; m <- S$m[s]
    if (a == 0) L[s, s] <- 1 else {
      fresh <- variant == "marks" && m == 1
      for (y in 1:2) L[s, idx(th, 1, y, 0)] <- if (fresh) cc[th, y] else imh(th)[om, y] }
    w <- if (a == 0) p0 else p1 * cc[, om]; w <- w / sum(w)
    for (t in 1:2) Tr[s, idx(t, a, om, m)] <- w[t]
    w <- c(p0[th], p1[th]); w <- w / sum(w)
    M[s, idx(th, 0, om, 1)] <- M[s, idx(th, 0, om, 1)] + w[1]
    m1 <- if (a == 0) 1 else m
    M[s, idx(th, 1, om, m1)] <- M[s, idx(th, 1, om, m1)] + w[2]
  }
  st <- { e <- eigen(t(L %*% Tr %*% M)); v <- Re(e$vectors[, which.max(Re(e$values))]); v / sum(v) }
  stT <- st %*% L %*% Tr      # after the trees
  ta <- tapply(stT, list(S$th, S$a), sum)
  act <- tapply(stT[S$a == 1], list(S$th[S$a == 1], S$om[S$a == 1]), sum)
  cat(sprintf("%-6s TV(theta,a) %.2e  TV(theta, a=1, omega) %.2e\n", variant,
    sum(abs(ta - cbind(p0, p1))) / 2, sum(abs(act - p1 * cc)) / 2))
}
