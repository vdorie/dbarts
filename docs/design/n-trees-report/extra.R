# The numbers the revision added, as \n{key}: counts of our own, and checks that
# are not in the protocol (marked exploratory in report.tex). Reads the study's
# table, the timings and compare.R's files; run after numbers.R.
here <- dirname(normalizePath(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(), value = TRUE)
)[1L]))
at <- function(...) file.path(here, ...)
fits <- read.csv(at("results/full.csv.gz"))
timing <- read.csv(at("results/timing.csv.gz"))
d <- read.csv(at("comparisons.csv"))
v <- read.csv(at("values.csv"))
keys <- read.csv(at("keys.csv"))
sizes <- read.csv(at("sizes.csv"))
settings <- read.csv(at("settings.csv"))

lines <- character()
put <- function(key, text) {
  stopifnot(length(text) == 1L, !is.na(text))
  lines <<- c(lines, sprintf("\\setn{%s}{%s}", key, text))
}
percent <- function(x) 100 * (exp(x) - 1)
points100 <- function(x) 100 * x
fixed <- function(x, digits) formatC(x, format = "f", digits = digits)
signed <- function(x, digits) {
  text <- fixed(x, digits)
  if (as.numeric(text) == 0) {
    return(if (x == 0 || digits > 1L) fixed(0, digits) else signed(x, digits + 1L))
  }
  sub("^-", "$-$", if (as.numeric(text) > 0) paste0("+", text) else text)
}
triple <- function(key, e, unit = percent, digits = 1L) {
  x <- unit(e)
  put(key, signed(x[1L], digits))
  put(paste0(key, ".abs"), fixed(abs(x[1L]), digits))
  put(
    paste0(key, ".ci"),
    paste(signed(x[2L], digits), "to", signed(x[3L], digits))
  )
}
mean3 <- function(x) {
  w <- t.test(x)
  c(w$estimate[[1L]], w$conf.int)
}
welch3 <- function(x, y) {
  w <- t.test(x, y)
  c(mean(x) - mean(y), w$conf.int)
}
ok <- fits[fits$status == "ok", ]
get <- function(p, a, column, length = 1L) {
  s <- ok[ok$problem == p & ok$arm == a & ok$length == length, ]
  s <- s[order(s$rep), ]
  setNames(s[[column]], s$rep)
}
ratio <- function(p, a, b, column, length = 1L) {
  x <- get(p, a, column, length)
  y <- get(p, b, column, length)
  k <- intersect(names(x), names(y))
  log(x[k]) - log(y[k])
}

## ------------------------------------------- the balance of the simulated ones

sim <- unique(ok$problem[!startsWith(ok$problem, "real.")])
effects <- c("acic", "acic1k", "acicYesNo30", "acicYesNo05", "ihdpGrouped", "hahn250", "hahn500")
lead <- function(p) if (p %in% effects) "ite" else ""
errorOf <- function(p) if (p %in% effects) "ite.rmse" else "rmse"
coverOf <- function(p) if (p %in% effects) "ite.cover" else "cover"
continuous <- setdiff(sim, c("acicYesNo30", "acicYesNo05"))
one <- function(p, reading, arm = "trees200", against = "default") {
  s <- d[d$problem == p & d$reading == reading & d$arm == arm & d$against == against & d$length == 1L, ]
  s <- s[!(s$reading %in% c("ate.error", "pate.error") & s$how == "plain"), ]
  stopifnot(nrow(s) == 1L)
  s
}
e <- do.call(rbind, lapply(continuous, function(p) one(p, errorOf(p))))
put("tally.sim", nrow(e))
put("tally.sim.better", sum(e$hi < 0))
put("tally.sim.worse", sum(e$lo > 0))
put("tally.sim.open", sum(e$hi >= 0 & e$lo <= 0))
print(e[order(e$rows, e$estimate), c("problem", "rows", "estimate", "lo", "hi")], digits = 2)
band <- cut(e$rows, c(0, 1000, 5000, 10000, 1e5), labels = c("small", "contest", "mid", "large"))
for (b in levels(band)) {
  s <- e[band == b, ]
  put(paste0("band.", b, ".n"), nrow(s))
  put(paste0("band.", b, ".better"), sum(s$hi < 0))
  put(paste0("band.", b, ".worse"), sum(s$lo > 0))
  put(paste0("band.", b, ".open"), sum(s$lo <= 0 & s$hi >= 0))
  put(paste0("band.", b, ".gain"), fixed(-percent(min(s$estimate)), 1L))
  put(paste0("band.", b, ".loss"), fixed(percent(max(s$estimate)), 1L))
}

# coverage with more chains: how far from 95 the mean is, before and after
many <- sim[vapply(sim, function(p) any(ok$problem == p & ok$arm %in% c("chains10", "chains25")), NA)]
further <- lapply(many, function(p) {
  arm <- if (p %in% effects) "chains25" else "chains10"
  s <- one(p, coverOf(p), arm)
  a <- v$value[v$problem == p & v$reading == coverOf(p) & v$arm == "default" & v$length == 1L]
  b <- v$value[v$problem == p & v$reading == coverOf(p) & v$arm == arm & v$length == 1L]
  data.frame(
    problem = p,
    before = a,
    after = b,
    further = abs(b - 0.95) > abs(a - 0.95),
    resolved = s$lo > 0 | s$hi < 0,
    wider = s$estimate > 0
  )
})
further <- do.call(rbind, further)
print(further, digits = 3)
put("chains.problems", nrow(further))
put("chains.further", sum(further$further))
put("chains.further.resolved", sum(further$further & further$resolved))
put("chains.nearer", sum(!further$further))
for (p in c("trig500", "friedmanLow", "index500")) {
  put(paste0("further.", p, ".before"), fixed(100 * further$before[further$problem == p], 1L))
  put(paste0("further.", p, ".after"), fixed(100 * further$after[further$problem == p], 1L))
}
equal <- do.call(rbind, lapply(many, function(p) {
  arm <- if (p %in% effects) "chains25" else "chains10"
  one(p, errorOf(p), arm, "trees200")
}))
print(equal[c("problem", "estimate", "lo", "hi")], digits = 2)
put("equal.chains", sum(equal$hi < 0))
put("equal.trees", sum(equal$lo > 0))
stopifnot(equal$problem[equal$lo > 0] == "trig100k")
raised <- do.call(rbind, lapply(many, function(p) {
  one(p, errorOf(p), if (p %in% effects) "chains25" else "chains10")
}))
stopifnot(!any(raised$lo > 0))
five <- e$rows <= 500 & percent(e$estimate) >= 6
stopifnot(sum(five) == 5L)
width <- vapply(
  many,
  function(p) {
    s <- one(p, if (p %in% effects) "ite.width" else "width", if (p %in% effects) "chains25" else "chains10")
    s$lo > 0
  },
  NA
)
put("chains.wider", sum(width))
s <- do.call(rbind, lapply(c("acic1k", "acicYesNo30", "hahn500"), function(p) one(p, "ate.cover", "chains25")))
print(s[c("problem", "estimate", "lo", "hi")], digits = 3)
put("chains.atec.resolved", sum(s$lo > 0 | s$hi < 0, na.rm = TRUE))
s <- do.call(rbind, lapply(c("acic1k", "acicYesNo30", "hahn500"), function(p) one(p, "ate.error", "chains25")))
cat("average effect's error, more chains\n")
print(s[c("problem", "estimate", "lo", "hi")], digits = 3)

## ---------------------------------------------------------------- public sets

over <- function(kind, reading, arm) {
  s <- d[d$outcome == kind & d$usable & d$reading == reading & d$arm == arm & d$against == "default", ]
  setNames(s$estimate, sub("^real\\.", "", s$problem))
}
x <- over("continuous", "rmse", "trees200")
stopifnot(length(x) == 12L)
put("cont.rmse.p", fixed(t.test(x)$p.value, 3L))
without <- vapply(seq_along(x), function(i) mean3(x[-i]), numeric(3L))
put("without.near", signed(percent(max(without[1L, ])), 1L))
put("without.far", signed(percent(min(without[1L, ])), 1L))
put("without.end", signed(percent(max(without[3L, ])), 2L))
rowsOf <- vapply(
  names(x),
  function(s) median(fits$n[fits$problem == paste0("real.", s)], na.rm = TRUE),
  0
)
small <- rowsOf <= 1025
put("cont.rows", paste(format(range(rowsOf), big.mark = ",", trim = TRUE), collapse = " to "))
print(data.frame(rows = rowsOf, change = percent(x)), digits = 3)
put("small.n", sum(small))
put("small.rows", format(max(rowsOf[small]), big.mark = ","))
triple("small", mean3(x[small]))
y <- over("yesno", "logLoss", "trees200")
stopifnot(length(y) == 19L)
put("hazelnut", fixed(-percent(min(y)), 1L))
put("churn", fixed(percent(max(y)), 1L))
stopifnot(grepl("hazelnut", names(which.min(y))), names(which.max(y)) == "churn")
triple("nohazelnut", mean3(y[-which.min(y)]))

fieller <- function(x, y) {
  n <- length(x)
  q <- qt(0.975, n - 1)^2
  w <- cov(cbind(x, y)) / n
  a <- mean(y)^2 - q * w[2L, 2L]
  b <- mean(x) * mean(y) - q * w[1L, 2L]
  c <- mean(x)^2 - q * w[1L, 1L]
  c(mean(x) / mean(y), if (a > 0) (b + c(-1, 1) * sqrt(b^2 - a * c)) / a else c(-Inf, Inf))
}
for (reading in c("rmse", "crps")) {
  s <- fieller(over("continuous", reading, "chains10"), over("continuous", reading, "trees200"))
  put(paste0("share.", reading), fixed(s[1L], 1L))
  put(paste0("share.", reading, ".ci"), paste(fixed(s[2L], 1L), "to", fixed(s[3L], 1L)))
  print(s)
}
stopifnot(is.infinite(fieller(over("yesno", "logLoss", "chains10"), y)[2L]))

covered <- function(arm) {
  vapply(
    names(x),
    function(s) {
      v$value[v$problem == paste0("real.", s) & v$reading == "cover" & v$arm == arm]
    },
    0
  )
}
distance <- function(arm) 100 * abs(covered(arm) - 0.95)
for (arm in c("default", "trees200", "chains10")) {
  put(paste0("distance.", arm), fixed(mean(distance(arm)), 2L))
}
for (arm in c("trees200", "chains10")) {
  triple(paste0("distance.", arm, ".change"), mean3(distance(arm) - distance("default")), identity, 2L)
}
for (kind in c("continuous", "yesno")) {
  s <- sizes[sizes$family == paste0("real.", kind), ]
  triple(paste0("slope.", kind), c(s$estimate, s$lo, s$hi), points100)
}
doublings <- log2(max(rowsOf) / min(rowsOf))
put("doublings", fixed(doublings, 1L))
s <- sizes[sizes$family == "real.continuous", ]
put("slope.allows", fixed(100 * doublings * max(abs(c(s$lo, s$hi))), 1L))

## -------------------------------------------------------------------- effects

shift <- welch3(
  ratio("hahn500", "trees200", "default", "ite.rmse"),
  ratio("hahn250", "trees200", "default", "ite.rmse")
)
triple("size.hahn", shift)
ratios <- vapply(
  effects,
  function(p) median(get(p, "trees200", "cpu")) / median(get(p, "default", "cpu")),
  0
)
print(ratios, digits = 3)
put("effects.time.200", paste(fixed(range(ratios), 1L), collapse = " to "))
settingOf <- function(rep) (as.integer(rep) - 1L) %% 77L + 1L
for (p in c("acic1k", "acic")) {
  a <- get(p, "trees200", "ate.error") / get(p, "trees200", "sdY")
  b <- get(p, "default", "ate.error") / get(p, "default", "sdY")
  s <- settingOf(names(a))
  r <- vapply(
    1:77,
    function(i) {
      k <- s != i
      log(mean(tapply(a[k]^2, s[k], mean)) / mean(tapply(b[k]^2, s[k], mean))) / 2
    },
    0
  )
  put(paste0(p, ".ate.without"), paste(signed(percent(min(r)), 1L), "to", signed(percent(max(r)), 1L)))
  # one setting, three data sets, with the spread within settings of all 77
  z <- ratio(p, "trees200", "default", "ite.rmse")
  s <- settingOf(names(z))
  a <- anova(lm(z ~ factor(s)))
  put(paste0(p, ".F"), fixed(a[["F value"]][1L], 2L))
  half <- qt(0.975, a[["Df"]][2L]) * sqrt(a[["Mean Sq"]][2L] / 3)
  triple(paste0(p, ".setting31"), mean(z[s == 31L]) + c(0, -1, 1) * half)
}
put(
  "yesno.correlation",
  fixed(cor(get("acicYesNo30", "default", "ite.rmse"), get("acicYesNo05", "default", "ite.rmse")), 2L)
)
s <- v[v$problem == "acicYesNo30" & v$reading == "ite.cover" & v$length == 1L, ]
put("acicYesNo30.itec.best1", fixed(100 * max(s$value), 1L))
s <- one("hahn500", "ate.cover")
triple("hahn500.atec2", c(s$estimate, s$lo, s$hi), points100, 1L)
# the exact test of the data sets on which only one of the two covered
a <- get("hahn500", "trees200", "ate.cover")
b <- get("hahn500", "default", "ate.cover")
stopifnot(identical(names(a), names(b)))
put("hahn500.atec.sets", length(a))
put("hahn500.atec.differ", sum(a != b))
put(
  "hahn500.atec.exact",
  fixed(binom.test(sum(a > b), sum(a != b))$p.value, 3L)
)
s <- one("friedman100", "rmse", "trees50")
triple("friedman100.trees50", c(s$estimate, s$lo, s$hi))
s <- one("hahn500", "ite.rmse", "trees50")
triple("hahn500.trees50", c(s$estimate, s$lo, s$hi))
for (p in c("acic1k", "hahn500", "acicYesNo30", "ihdpGrouped")) {
  a <- v[v$problem == p & v$reading == "ate.cover" & v$length == 1L, ]
  print(a[c("problem", "arm", "value")])
}
for (arm in c("default", "trees200")) {
  s <- v[v$problem == "acic" & v$reading == "chains" & v$arm == arm, ]
  put(paste0("acic.rhat.", arm), fixed(s$value, 1L))
  put(paste0("acic.ess.", arm), fixed(s$lo, 0L))
}
resolved <- keys$lo > 0 | keys$hi < 0
put("keys.n", nrow(keys))
put("keys.resolved", sum(keys$verdict %in% c("better", "worse")))
print(table(keys$outcomes, keys$verdict))
print(table(keys$outcomes, resolved))

## ------------------------------------------------------- the longer runs

for (p in c("friedman", "friedmanLow", "hahn500", "acicYesNo30")) {
  long <- ratio(p, "trees200.long", "default.long", errorOf(p), 16L)
  short <- ratio(p, "trees200.long", "default.long", errorOf(p), 1L)
  k <- intersect(names(long), names(short))
  stopifnot(length(k) == 10L)
  triple(paste0(p, ".longshift"), mean3(long[k] - short[k]))
  for (arm in c("default.long", "trees200.long")) {
    s <- ok[ok$problem == p & ok$arm == arm & ok$length == 16L, ]
    put(paste0(p, ".long.passed.", sub(".long", "", arm, fixed = TRUE)), sum(s$settled == 1))
  }
}

## ------------------------------------------------------- the clean timings

s <- timing[timing$rows <= 10000, ]
put("load.eight", paste(fixed(range(s$load), 1L), collapse = " to "))

writeLines(lines, at("extra.tex"))
cat(length(lines), "numbers\n")
cat(lines, sep = "\n")
