## Own check (independent of scratch/apx-conv-ref): the pseudo-prior membership
## route for one logistic row, with the engine's rule (a row that comes back in
## is marked and drawn fresh, a row that stays in is unmarked and stepped, a row
## out keeps its latent). Trees held fixed (an identity tree step is invariant),
## so the cycle is membership step then latent step. Start from the extended
## target; one cycle must return it if the chain is invariant.
## omega lives on a fine grid: the discretized PG(b, psi) is the target there,
## so every number below is exact for that finite-state chain.
## Step kernels: the lazy step (keep with prob eps, else fresh), which has a
## closed form, and an independence MH step with a moment-matched gamma
## proposal, as the engine's step is an independence MH step.
pg1 <- function(x, terms = 200L) {      # PG(1, 0) density, via J*(1): PG(1) = J*(1) / 4
  t <- 4 * x; n <- 0:(terms - 1L); s <- outer(t, n, function(t, n) {
    a <- n + 0.5
    ifelse(t > 0.64, pi * a * exp(-a^2 * pi^2 * t / 2),
           pi * a * (2 / (pi * t))^1.5 * exp(-2 * a^2 / t)) })
  4 * as.vector(s %*% (-1)^n)
}
x <- seq(5e-4, 6, length.out = 6000L)
p0 <- pg1(x); p0 <- p0 / sum(p0)                         # PG(1, 0) on the grid
run <- function(psi, y, p.in, eps = NULL) {
  b <- 1; kappa <- y - b / 2
  tgt <- p0 * exp(-x * psi^2 / 2); tgt <- tgt / sum(tgt) # PG(1, psi) on the grid
  c1 <- p.in * 2^-b * exp(kappa * psi) / cosh(psi / 2)^b # mass in (Bernoulli likelihood), times PG(psi)
  c0 <- 1 - p.in                                         # mass out, times PG(0) pseudo-prior
  P1 <- c1 / (c1 + c0)
  ## membership step given omega: P(in | omega), the help's log odds
  gin <- plogis(qlogis(p.in) - b * log(2) + kappa * psi - x * psi^2 / 2)
  stay  <- P1 * tgt * gin          # in, stays in: unmarked, stepped
  enter <- (1 - P1) * p0 * gin     # out, comes in: marked, drawn fresh
  ## the step
  if (!is.null(eps)) {
    stepOut <- eps * stay + (1 - eps) * sum(stay) * tgt
  } else {
    m <- tanh(psi / 2) / (2 * psi); v <- (sinh(psi) - psi) / (4 * psi^3 * cosh(psi / 2)^2)
    q <- dgamma(x, shape = m^2 / v, rate = m / v); q <- q / sum(q)
    w <- tgt / q
    A <- outer(w, w, function(wx, wy) pmin(1, wy / wx))  # A[x, y]
    K <- sweep(A, 2, q, `*`); diag(K) <- 0; diag(K) <- 1 - rowSums(K)
    stopifnot(max(abs(as.vector(tgt %*% K) - tgt)) < 1e-12)  # K keeps PG(1, psi)
    stepOut <- as.vector(stay %*% K)
  }
  inOut <- stepOut + sum(enter) * tgt                   # omega given in, after the cycle
  ## out rows keep omega; given out after the membership step omega is exact, so
  ## all the error sits in the in part
  c(P.stay = sum(stay) / P1, TV.in = sum(abs(inOut - P1 * tgt)) / 2,
    mean.omega.in.target = sum(x * tgt), mean.omega.in.after = sum(x * inOut) / P1,
    TV.q1 = sum(abs(stay / sum(stay) - tgt)) / 2)
}
cat("PG(1,0) grid mass check: mean", signif(sum(x * p0), 6), "(exact 0.25)\n")
for (psi in c(1, 2, 3)) for (pin in c(0.5, 0.9)) {
  r <- run(psi, 1, pin)
  l <- run(psi, 1, pin, eps = 0.5)
  cat(sprintf("psi %g p.in %.1f: P(stay|in) %.3f  TV(q1,PG) %.4f | IMH: TV one cycle %.5f, E[omega|in] %.5f -> %.5f | lazy 0.5: TV %.5f (closed form %.5f)\n",
    psi, pin, r["P.stay"], r["TV.q1"], r["TV.in"], r["mean.omega.in.target"], r["mean.omega.in.after"],
    l["TV.in"], 0.5 * l["P.stay"] * (pin * plogis(psi) / (pin * plogis(psi) + 1 - pin)) * l["TV.q1"]))
}
## controls: every in row drawn fresh, every in row stepped
ctl <- function(psi, y, p.in, mode) {
  b <- 1; kappa <- y - b / 2
  tgt <- p0 * exp(-x * psi^2 / 2); tgt <- tgt / sum(tgt)
  c1 <- p.in * 2^-b * exp(kappa * psi) / cosh(psi / 2)^b; c0 <- 1 - p.in; P1 <- c1 / (c1 + c0)
  gin <- plogis(qlogis(p.in) - b * log(2) + kappa * psi - x * psi^2 / 2)
  stay <- P1 * tgt * gin; enter <- (1 - P1) * p0 * gin
  m <- tanh(psi / 2) / (2 * psi); v <- (sinh(psi) - psi) / (4 * psi^3 * cosh(psi / 2)^2)
  q <- dgamma(x, shape = m^2 / v, rate = m / v); q <- q / sum(q); w <- tgt / q
  A <- outer(w, w, function(wx, wy) pmin(1, wy / wx)); K <- sweep(A, 2, q, `*`)
  diag(K) <- 0; diag(K) <- 1 - rowSums(K)
  inOut <- if (mode == "fresh") (sum(stay) + sum(enter)) * tgt else as.vector((stay + enter) %*% K)
  sum(abs(inOut - P1 * tgt)) / 2
}
cat(sprintf("controls at psi 2, p.in 0.5: all fresh TV %.2e, all stepped TV %.2e\n",
  ctl(2, 1, 0.5, "fresh"), ctl(2, 1, 0.5, "step")))
