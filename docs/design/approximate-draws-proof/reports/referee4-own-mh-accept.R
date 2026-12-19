## Own check: a latent-reading Metropolis-Hastings outer step on a global phi
## (an offset, say) whose caller calls setOffset only when the proposal is
## accepted. setOffset marks every row, so after an acceptance the row is drawn
## fresh and after a rejection it is stepped. One row, phi in {1,2}, omega in
## {1,2,3}, trees fixed (an identity tree step is invariant). Marks are all
## clear at the start of each cycle, so the chain on (phi, omega) is Markov.
## Exact linear algebra.
set.seed(11)
rdir <- function(k) { v <- rexp(k); v / sum(v) }
one <- function(pphi, cc, qp, variant) {
  S <- expand.grid(phi = 1:2, om = 1:3); n <- nrow(S)
  idx <- function(f, o) which(S$phi == f & S$om == o)
  step <- function(f) { K <- matrix(0, 3, 3)          # IMH for cc[f, ] from qp[f, ]
    for (a in 1:3) for (b in 1:3) if (a != b)
      K[a, b] <- qp[f, b] * min(1, (cc[f, b] / qp[f, b]) / (cc[f, a] / qp[f, a]))
    diag(K) <- 1 - rowSums(K); K }
  P <- matrix(0, n, n)
  for (s in 1:n) { f <- S$phi[s]; o <- S$om[s]; g <- 3 - f
    acc <- min(1, pphi[g] * cc[g, o] / (pphi[f] * cc[f, o]))   # MH given omega
    for (o2 in 1:3) {
      ## accepted: setOffset called, row marked, drawn fresh
      P[s, idx(g, o2)] <- P[s, idx(g, o2)] + acc * cc[g, o2]
      ## rejected: the caller calls nothing (or, variant "always", setOffset with
      ## the same phi, which marks every row: fresh); "step": every row stepped
      kr <- switch(variant, onAccept = step(f)[o, o2], always = cc[f, o2], step = step(f)[o, o2])
      P[s, idx(f, o2)] <- P[s, idx(f, o2)] + (1 - acc) * kr
    }
    if (variant == "step") {   # accepted rows stepped too
      P[s, ] <- 0
      for (o2 in 1:3) {
        P[s, idx(g, o2)] <- P[s, idx(g, o2)] + acc * step(g)[o, o2]
        P[s, idx(f, o2)] <- P[s, idx(f, o2)] + (1 - acc) * step(f)[o, o2] }
    }
  }
  tgt <- pphi[S$phi] * cc[cbind(S$phi, S$om)]
  e <- eigen(t(P)); st <- Re(e$vectors[, which.max(Re(e$values))]); st <- st / sum(st)
  c(oneCycle = sum(abs(tgt %*% P - tgt)) / 2, stationary = sum(abs(st - tgt)) / 2,
    phiStat = abs(sum(st[S$phi == 1]) - pphi[1]))
}
mk <- function() list(pphi = rdir(2), cc = rbind(rdir(3), rdir(3)), qp = rbind(rdir(3), rdir(3)))
out <- lapply(c("onAccept", "always", "step"), function(v) { set.seed(11); t(replicate(1000, do.call(one, c(mk(), variant = v)))) })
names(out) <- c("onAccept", "always", "step")
for (v in names(out)) cat(sprintf("%-9s 1000 random toys: one-cycle TV max %.3g median %.3g; stationary TV max %.3g median %.3g; |P(phi=1) error| max %.3g\n",
  v, max(out[[v]][, 1]), median(out[[v]][, 1]), max(out[[v]][, 2]), median(out[[v]][, 2]), max(out[[v]][, 3])))
