# the wrong order on the engine, setting ON: membership integrated out (help's snippet), then an
# intercept phi ~ N(0, 2^2) drawn given the latents; against prior importance sampling
suppressMessages(library(dbarts)); args <- commandArgs(TRUE); what <- args[1]; N <- as.integer(args[2]); seed <- as.integer(args[3])
n <- 6L; x <- matrix(rep(1:2,each=3L),n,1L); y <- c(1,1,1,1,1,0); b <- 4; tau <- 2; p.in <- .8; set.seed(seed)
ll <- function(psi) b*ifelse(y==1,plogis(psi,log.p=TRUE),plogis(-psi,log.p=TRUE))
mk <- function() dbarts(x,y,weights=rep(b,n),offset=rep(0,n),family="logistic",n.trees=3L,leaf.prior=normal(1),
  control=dbartsControl(n.chains=1L,n.threads=1L,updateState=FALSE,seed=seed))
s <- mk()
if (what=="prior") { W <- P <- numeric(N); Q <- numeric(N)
  for (i in seq_len(N)) { s$sampleTreesFromPrior(); s$sampleLeafParametersFromPrior(); phi <- rnorm(1,0,tau)
    l <- exp(ll(s$getFitsWithoutOffset()[,1L]+phi)); W[i] <- prod(p.in*l+1-p.in); P[i] <- phi; Q[i] <- mean(p.in*l/(p.in*l+1-p.in)) }
  W <- W/mean(W); e <- c(mean(W*Q),mean(W*P)); cat(sprintf("exact: P(in) %.4f (%.4f), E(phi) %.4f (%.4f)\n",e[1],sd(W*(Q-e[1]))/sqrt(N),e[2],sd(W*(P-e[2]))/sqrt(N)))
} else { a <- rep(1,n); phi <- 0; nb <- 40L; bm <- matrix(0,nb,2); invisible(s$run(200L,1L))
  for (it in seq_len(1000L+N)) { invisible(s$run(0L,1L)); f <- s$getFitsWithoutOffset()[,1L]; om <- s$getLatents()
    dphi <- function() { i <- a==1; v <- 1/(1/tau^2+sum(om[i])); rnorm(1, v*sum((b*(y-.5)-om*f)[i]), sqrt(v)) }
    mem <- function() as.double(runif(n) < plogis(qlogis(p.in)+ll(f+phi)))
    if (what=="last") { phi <- dphi(); a <- mem() } else { a <- mem(); phi <- dphi() }
    s$setActiveRows(a); s$setOffset(rep(phi,n))
    if (it>1000L) {k <- (it-1001L)%/%(N%/%nb)+1L; bm[k,] <- bm[k,]+c(mean(a),phi)/(N%/%nb)} }
  cat(sprintf("membership %s: P(in) %.4f (%.4f), E(phi) %.4f (%.4f)\n",what,mean(bm[,1]),sd(bm[,1])/sqrt(nb),mean(bm[,2]),sd(bm[,2])/sqrt(nb))) }
