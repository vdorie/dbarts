## Exact finite-state check of the pseudo-prior route with the engine's marks.
## Toy of referee1-reentry-pseudo.R (theta in {1,2}, a in {0,1}, omega in {1,2}),
## augmented with the row's mark m in {0,1}, as chain.hpp sets it: a row the mask
## leaves out is marked; a marked active row is drawn fresh (D) at the next
## sweep's start and its mark cleared; an unmarked active row takes the step (an
## IMH kernel for c(. | theta)); an inactive row is frozen.
## Cycle: latent step L, tree step T, membership step M (Gibbs on a given
## theta and omega under the extended target, the help's rule).
## Variants: "marks" (the build in the step region), "step" (every active row
## steps: the referees' toy), "fresh" (every active row drawn fresh: whole
## shapes, or a caller that marks every row each sweep).
p0 <- c(0.15, 0.25); p1 <- c(0.35, 0.25)
cc <- rbind(c(0.7, 0.3), c(0.2, 0.8))   # c(omega | theta)
g  <- c(0.45, 0.55)                     # pseudo-prior
qp <- rbind(c(0.5, 0.5), c(0.6, 0.4))   # IMH proposal given theta
imh <- function(th) {
  K <- matrix(0, 2, 2)
  for (x in 1:2) for (y in 1:2) if (x != y)
    K[x, y] <- qp[th, y] * min(1, cc[th, y] * qp[th, x] / (cc[th, x] * qp[th, y]))
  diag(K) <- 1 - rowSums(K); K
}
S <- expand.grid(th = 1:2, a = 0:1, om = 1:2, m = 0:1); n <- nrow(S)
idx <- function(th, a, om, m) which(S$th == th & S$a == a & S$om == om & S$m == m)
pext <- function(th, a, om) if (a == 0) p0[th] * g[om] else p1[th] * cc[th, om]
build <- function(variant) {
  L <- matrix(0, n, n); Tr <- L; M <- L
  for (s in 1:n) {
    th <- S$th[s]; a <- S$a[s]; om <- S$om[s]; m <- S$m[s]
    ## latent step
    if (a == 0) L[s, s] <- 1
    else {
      fresh <- switch(variant, marks = m == 1, step = FALSE, fresh = TRUE)
      for (y in 1:2)
        L[s, idx(th, 1, y, 0)] <- if (fresh) cc[th, y] else imh(th)[om, y]
    }
    ## tree step (reads omega only when active)
    w <- if (a == 0) p0 else p1 * cc[, om]; w <- w / sum(w)
    for (t in 1:2) Tr[s, idx(t, a, om, m)] <- w[t]
    ## membership step given theta and omega (extended conditional)
    w <- c(pext(th, 0, om), pext(th, 1, om)); w <- w / sum(w)
    M[s, idx(th, 0, om, 1)] <- M[s, idx(th, 0, om, 1)] + w[1]      # out: marked
    m1 <- if (a == 0) 1 else m                                     # in: mark kept
    M[s, idx(th, 1, om, m1)] <- M[s, idx(th, 1, om, m1)] + w[2]
  }
  list(L = L, T = Tr, M = M)
}
stat <- function(P) { e <- eigen(t(P)); v <- Re(e$vectors[, which.max(Re(e$values))]); v / sum(v) }
target <- mapply(pext, S$th, S$a, S$om)            # per (th, a, om), repeated over m
tv <- function(st, which) {
  marg <- tapply(st, list(S$th, S$a, S$om), sum)
  tgt <- tapply(target / 2, list(S$th, S$a, S$om), sum)
  if (which == "full") return(sum(abs(marg - tgt)) / 2)
  sum(abs(apply(marg, 1:2, sum) - apply(tgt, 1:2, sum))) / 2
}
for (v in c("step", "fresh", "marks")) {
  k <- build(v)
  P <- k$L %*% k$T %*% k$M        # cycle read just before the latent step
  st <- stat(P)
  stT <- st %*% k$L %*% k$T       # read after the trees (what a user saves)
  ## one-cycle invariance from the target with stationary marks: start from
  ## pext on (th, a, om), marks as the stationary chain carries them given (th,a,om)
  cat(sprintf("%-6s TV(th,a,om) before L %.5f  after T %.5f  TV(th,a) after T %.5f\n",
              v, tv(st, "full"), tv(stT, "full"), tv(stT, "ta")))
}
