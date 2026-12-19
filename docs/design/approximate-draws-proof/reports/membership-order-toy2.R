# One logistic row, log odds mu + phi, both N(0, tau^2); weight b, membership prior p.
# sweep: omega fresh if in, then mu | phi, omega, a. Caller: phi | mu, omega, a (reads omega) and
# membership a | mu, phi (omega integrated out), in either order.
suppressMessages(library(dbarts)); set.seed(3); M <- 40000L; its <- 400L; tau <- 2; b <- 4; kap <- b*.5
pg <- function(psi) dbartsDrawLatents("logistic", psi, rep(1,length(psi)), weights=rep(b,length(psi)))
g <- seq(-30,30,.001); d <- dnorm(g,0,tau*sqrt(2)); Lg <- plogis(g)^b
for (p in c(.5,.9)) {
Z <- sum(d*(p*Lg+1-p)); cat(sprintf("p %.1f exact P(in) %.4f, E(phi) %.4f\n", p, sum(d*p*Lg)/Z, sum(g/2*d*(p*Lg+1-p))/Z))
for (order in c("last","first")) {
  phi <- rnorm(M,0,tau); mu <- rnorm(M,0,tau); a <- rep(1,M); om <- rep(b/4,M); acc <- NULL
  dr <- function(o) { v <- 1/(1/tau^2+a*om); rnorm(M, v*a*(kap-om*o), sqrt(v)) }
  ms <- function() as.double(runif(M) < plogis(qlogis(p)+b*plogis(mu+phi,log.p=TRUE)))
  for (t in seq_len(its)) { i <- a==1; om[i] <- pg(mu[i]+phi[i]); mu <- dr(phi)
    if (order=="last") { phi <- dr(mu); a <- ms() } else { a <- ms(); phi <- dr(mu) }
    if (t>100) acc <- rbind(acc, c(mean(a), mean(phi))) }
  bm <- apply(acc,2,function(z) tapply(z,rep(1:20,each=15),mean))
  cat(sprintf("  membership %-5s P(in) %.4f (se %.4f), E(phi) %.4f (se %.4f)\n", order, mean(bm[,1]), sd(bm[,1])/sqrt(20), mean(bm[,2]), sd(bm[,2])/sqrt(20))) } }
