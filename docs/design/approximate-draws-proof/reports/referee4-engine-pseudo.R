## Engine end-to-end (approximate, Monte Carlo): the help's pseudo-prior route on a
## small logistic fit at weight b, the step forced and made lazy (test-only
## settings, to bring the effect into view), against the same chain with every
## row marked each iteration by setOffset with the same offset (every row drawn
## fresh, exact by the argument). Same seeds; compares the long-run
## Rao-Blackwellized membership probability and E[omega | in].
args <- commandArgs(TRUE); iters <- as.integer(args[1]); b <- as.numeric(args[2]); keep <- as.numeric(args[3])
mode <- args[4]; contract <- if (length(args) >= 5L) args[5] else "C"
seedArg <- if (length(args) >= 6L) as.integer(args[6]) else 7L; set.seed(seedArg)
n <- 12L; x <- matrix(rep(1:4, each = 3L), n, 1L); y <- rep(c(0, 1, 1, 1, 0, 0), 2L)
w <- rep(b, n); off <- rep(0, n)
lpo <- 0       # background Bernoulli(1/2): a row is in with odds (2 plogis(+-psi))^b
s <- dbarts::dbarts(x, y, weights = w, offset = off, family = "logistic", n.trees = 3L,
  control = dbarts::dbartsControl(n.chains = 1L, n.threads = 1L, verbose = FALSE, updateState = FALSE,
                                  seed = 99L + seedArg))
dbarts:::setLatentMethod(s, "step"); dbarts:::setLatentTestSettings(s, stepKeep = keep)
invisible(s$run(200L, 1L))
pin <- numeric(n); nb <- 40L; bm <- numeric(nb); bs <- iters %/% nb
for (it in seq_len(iters)) {
  if (mode == "fresh") s$setOffset(off)
  invisible(s$run(0L, 1L))
  psi <- s$getFitsWithoutOffset()[, 1L] + off; omega <- s$getLatents()
  lo <- if (contract == "C") lpo - b * log(2) + b * (y - 0.5) * psi - omega * psi^2 / 2 else
    lpo + b * log(2) + b * plogis(ifelse(y == 1, psi, -psi), log.p = TRUE)  # latents integrated out
  p <- plogis(lo); pin <- pin + p; k <- min(nb, (it - 1L) %/% bs + 1L); bm[k] <- bm[k] + mean(p) / bs
  a <- as.double(runif(n) < p); s$setActiveRows(a)
}
cnt <- s$getLatentStepCounts()[1L, ]
cat(sprintf("%s %s b %g keep %g iters %d: mean P(in) %.4f (batch-means se %.4f)  rows: %s\n", contract, mode, b, keep, iters, mean(pin / iters), sd(bm) / sqrt(nb),
  paste(sprintf("%.3f", pin / iters), collapse = " ")))
print(cnt)
