# No membership: 3 unknowns, log odds mu + phi + g. sweep: omega fresh, mu | rest, omega. Caller: g by a
# random-walk Metropolis step with omega integrated out, phi | omega. Either order.
suppressMessages(library(dbarts)); set.seed(4); M <- 40000L; its <- 400L; tau <- c(2,2,2); b <- 4; kap <- b*.5
pg <- function(psi) dbartsDrawLatents("logistic", psi, rep(1,M), weights=rep(b,M))
gr <- seq(-40,40,.001); d <- dnorm(gr,0,sqrt(12))*plogis(gr)^b; cat("exact E of each unknown", sum(gr/3*d)/sum(d), "\n")
for (order in c("latents first","integrated first")) { mu <- phi <- g <- rnorm(M); acc <- NULL
  dr <- function(o) { v <- 1/(1/4+om); rnorm(M, v*(kap-om*o), sqrt(v)) }
  mh <- function() { p <- g+rnorm(M,0,3); l <- function(z) b*plogis(mu+phi+z,log.p=TRUE)-z^2/8; ifelse(log(runif(M))<l(p)-l(g),p,g) }
  for (t in seq_len(its)) { om <- pg(mu+phi+g); mu <- dr(phi+g)
    if (order=="latents first") { phi <- dr(mu+g); g <- mh() } else { g <- mh(); phi <- dr(mu+g) }
    if (t>100) acc <- rbind(acc, c(mean(mu),mean(phi),mean(g))) }
  bm <- apply(acc,2,function(z) tapply(z,rep(1:20,each=15),mean)); cat(sprintf("%-17s",order), sprintf("%.4f (%.4f)", colMeans(bm), apply(bm,2,sd)/sqrt(20)), "\n") }
