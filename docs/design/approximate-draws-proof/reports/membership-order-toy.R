# order of a larger sampler's steps: one logistic row, f = 0, offset phi ~ N(0, tau^2), membership prior p,
# PG draws fresh and exact. "last": phi | omega, then membership integrated out. "first": the reverse.
suppressMessages(library(dbarts)); set.seed(3); M <- 40000L; its <- 400L; tau <- 5; p <- .95; b <- 4; y <- 1; kap <- b*(y-.5)
pg <- function(psi) dbartsDrawLatents("logistic", psi, rep(1,length(psi)), weights=rep(b,length(psi)))
g <- seq(-60,60,.001); d <- dnorm(g,0,tau); Lg <- plogis(g)^b; Z <- sum(d*(p*Lg+1-p))
ex <- c(sum(d*p*Lg)/Z, sum(g*d*(p*Lg+1-p))/Z)
run <- function(order) {
  phi <- rnorm(M,0,tau); a <- as.double(runif(M)<.5); om <- rep(b/4,M); acc <- matrix(0,0,2)
  for (t in seq_len(its)) {
    i <- a==1; om[i] <- pg(phi[i])                                   # the sweep: rows in drawn fresh
    phistep <- function() { v <- 1/(1/tau^2+a*om); rnorm(M, v*a*kap, sqrt(v)) }
    mstep <- function() as.double(runif(M) < plogis(qlogis(p)+b*plogis(phi,log.p=TRUE)))
    if (order=="last") { phi <- phistep(); a <- mstep() } else { a <- mstep(); phi <- phistep() }
    if (t>100) acc <- rbind(acc, c(mean(a), mean(phi)))
  }
  s <- acc; k <- rep(1:20, each=nrow(s)/20); bm <- apply(s,2,function(z) tapply(z,k,mean)); rbind(mean=colMeans(bm), se=apply(bm,2,sd)/sqrt(20))
}
cat("exact P(in), E(phi):", signif(ex,5), "\n"); for (o in c("last","first")) {cat(o,"\n"); print(signif(run(o),4))}
