## Membership flip rate per iteration, pseudo-prior route (membership given the
## kept Polya-Gamma latent) against the route with the latent integrated out,
## for a row whose membership probability given the trees is 1/2. With
## R(omega) = PG(omega | b, psi) / PG(omega | b, 0) = cosh(psi/2)^b exp(-omega psi^2/2),
## the pseudo-prior route flips with stationary probability E_{PG(b,psi)}[1 / (1 + R)]
## (equal to E_{PG(b,0)}[R / (1 + R)]); the integrated route flips with probability 1/2.
## PG draws by the series truncated at 400 terms plus the tail's mean (Monte Carlo, 4000 draws).
set.seed(4)
rpg <- function(nd, b, psi, K = 400) {
  d <- (seq_len(K) - 0.5)^2 + psi^2 / (4 * pi^2)
  tail <- b * sum(1 / ((K + seq_len(2e5) - 0.5)^2 + psi^2 / (4 * pi^2)))
  g <- matrix(rgamma(nd * K, b), nd, K)
  (g %*% (1 / d) + tail) / (2 * pi^2)
}
lcosh <- function(x) abs(x) + log1p(exp(-2 * abs(x))) - log(2)
res <- expand.grid(psi = c(0.5, 1, 2, 4), b = c(0.5, 1, 5, 20, 50, 200))
res$flip <- mapply(function(psi, b) {
  om <- rpg(4000, b, psi)
  logR <- b * lcosh(psi / 2) - om * psi^2 / 2
  mean(plogis(-logR))
}, res$psi, res$b)
print(xtabs(signif(flip, 2) ~ b + psi, res))
