# Every number of report.tex that comes from the study, as \n{key}, and the
# appendix's tables. Reads the study's table, the timings and compare.R's files.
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
# the average effect's error is there twice: its root mean square, and its mean,
# which is the bias
isBias <- function(x) x$reading %in% c("ate.error", "pate.error") & x$how == "plain"
d$reading[isBias(d)] <- sub("error", "bias", d$reading[isBias(d)])
v$reading[isBias(v)] <- sub("error", "bias", v$reading[isBias(v)])
keys <- read.csv(at("keys.csv"))
sizes <- read.csv(at("sizes.csv"))
settings <- read.csv(at("settings.csv"))
registered <- readLines(at("registered-report.txt"))

lines <- character()
put <- function(key, text) {
  stopifnot(length(text) == 1L, !is.na(text))
  lines <<- c(lines, sprintf("\\setn{%s}{%s}", key, text))
}
big <- function(x) {
  format(round(x), big.mark = ",", trim = TRUE, scientific = FALSE)
}
percent <- function(x) 100 * (exp(x) - 1)
fixed <- function(x, digits) formatC(x, format = "f", digits = digits)
# an end that rounds to zero gets one more digit, so that its side is seen
signed <- function(x, digits, again = TRUE) {
  if (is.na(x)) {
    return("--")
  }
  if (is.infinite(x)) {
    return(if (x > 0) "$\\infty$" else "$-\\infty$")
  }
  text <- fixed(x, digits)
  if (as.numeric(text) == 0) {
    return(if (again && x != 0) signed(x, digits + 1L, FALSE) else fixed(0, digits))
  }
  sub("^-", "$-$", if (as.numeric(text) > 0) paste0("+", text) else text)
}
range2 <- function(lo, hi, digits) {
  paste(signed(lo, digits), "to", signed(hi, digits))
}

# key       the signed change; key.ci its interval, signed
# key.abs   the change without its sign; key.absci the interval turned the same
#           way, so that "lower by <abs> percent (<absci>)" reads correctly
change <- function(key, e, unit = percent, digits = 1L) {
  x <- c(unit(e$estimate), unit(e$lo), unit(e$hi))
  put(key, signed(x[1L], digits))
  put(paste0(key, ".ci"), range2(x[2L], x[3L], digits))
  put(
    paste0(key, ".cell"),
    sprintf("%s [%s, %s]", signed(x[1L], digits), signed(x[2L], digits), signed(x[3L], digits))
  )
  way <- if (x[1L] < 0) -1 else 1
  put(paste0(key, ".abs"), fixed(abs(x[1L]), digits))
  ends <- sort(way * x[2:3])
  one <- function(z) if (z < 0) signed(z, digits) else sub("^\\+", "", signed(z, digits))
  put(paste0(key, ".absci"), paste(one(ends[1L]), "to", one(ends[2L])))
}
pick <- function(problem, reading, arm, against = "default", length = 1L) {
  i <- which(
    d$problem == problem &
      d$reading == reading &
      d$arm == arm &
      d$against == against &
      d$length == length
  )
  stopifnot(length(i) == 1L)
  d[i, ]
}
value <- function(problem, reading, arm, length = 1L) {
  i <- which(
    v$problem == problem &
      v$reading == reading &
      v$arm == arm &
      v$length == length
  )
  stopifnot(length(i) == 1L)
  v[i, ]
}
points100 <- function(x) 100 * x

## ---------------------------------------------------------------- the design

real <- startsWith(fits$problem, "real.")
put("fits", big(nrow(fits)))
put("fits.sim", big(sum(!real)))
put("fits.real", big(sum(real)))
put("failed", big(sum(fits$status != "ok")))
put("sets.cont", length(unique(d$problem[d$outcome == "continuous"])))
put("sets.yesno", length(unique(d$problem[d$outcome == "yesno"])))
put("sets.real", length(unique(fits$problem[real])))
put("sets.sim", length(unique(fits$problem[!real])))
usable <- unique(d$problem[d$outcome == "yesno" & d$usable])
put("sets.yesno.used", length(usable))
rowsReal <- d$rows[nzchar(d$outcome)]
put("rows.min", big(min(rowsReal)))
put("rows.max", big(max(rowsReal)))
put("rows.max.yesno", big(max(d$rows[d$outcome == "yesno"])))
hours <- sum(fits$cpu, na.rm = TRUE) / 3600
put("hours.fits", fixed(hours, 1))
put("hours.timing", fixed((sum(timing$cpu) + sum(timing$predictCpu)) / 3600, 1))
line <- grep("^Intervals that exclude zero", registered, value = TRUE)
counts <- regmatches(line, gregexpr("[0-9]+", line))[[1L]]
put("count.out", counts[1L])
put("count.all", big(as.numeric(counts[2L])))
put("count.chance", round(0.05 * as.numeric(counts[2L])))
put("builds", length(unique(fits$build)))

## -------------------------------------------------------------- the real sets

for (arm in c("trees50", "trees100", "trees200", "chains10")) {
  change(paste0("cont.rmse.", arm), pick("over.continuous", "rmse", arm))
  change(paste0("cont.crps.", arm), pick("over.continuous", "crps", arm))
  change(
    paste0("cont.cover.", arm),
    pick("over.continuous", "cover", arm),
    points100
  )
  change(paste0("yesno.loss.", arm), pick("over.yesno", "logLoss", arm))
  change(paste0("yesno.brier.", arm), pick("over.yesno", "brier", arm))
  change(
    paste0("yesno.loss.all.", arm),
    pick("over.yesno.all", "logLoss", arm)
  )
}
change("cont.rmse.equal", pick("over.continuous", "rmse", "chains10", "trees200"))
change(
  "cont.cover.equal",
  pick("over.continuous", "cover", "chains10", "trees200"),
  points100
)
change("cont.crps.equal", pick("over.continuous", "crps", "chains10", "trees200"))
change("yesno.loss.equal", pick("over.yesno", "logLoss", "chains10", "trees200"))
sets <- unique(d$problem[d$outcome == "continuous"])
for (arm in c("default", "trees200", "chains10")) {
  x <- vapply(sets, function(s) value(s, "cover", arm)$value, 0)
  put(paste0("cont.covered.", arm), fixed(100 * mean(x), 1))
}
for (kind in c("continuous", "yesno")) {
  reading <- if (kind == "continuous") "rmse" else "logLoss"
  s <- d[
    d$outcome == kind &
      d$usable &
      d$reading == reading &
      d$arm == "trees200" &
      d$against == "default",
  ]
  put(paste0("tally.", kind, ".better"), sum(s$hi < 0))
  put(paste0("tally.", kind, ".worse"), sum(s$lo > 0))
  put(paste0("tally.", kind, ".open"), sum(s$lo <= 0 & s$hi >= 0))
  put(paste0("tally.", kind, ".lower"), sum(s$estimate < 0))
  put(paste0("extreme.", kind, ".gain"), fixed(-percent(min(s$estimate)), 1))
  put(paste0("extreme.", kind, ".loss"), fixed(percent(max(s$estimate)), 1))
}

## ---------------------------------------------------------------- the effects

for (name in c(
  "acic1k",
  "acic",
  "acicYesNo30",
  "acicYesNo05",
  "hahn250",
  "hahn500",
  "ihdpGrouped"
)) {
  change(paste0(name, ".ite"), pick(name, "ite.rmse", "trees200"))
  change(paste0(name, ".ate"), pick(name, "ate.error", "trees200"))
  change(paste0(name, ".itec"), pick(name, "ite.cover", "trees200"), points100)
  change(paste0(name, ".atec"), pick(name, "ate.cover", "trees200"), points100)
  change(
    paste0(name, ".width"),
    pick(name, "ite.width", "trees200"),
    function(x) {
      100 * x / value(name, "ite.width", "default")$value
    },
    0L
  )
  for (arm in c("default", "trees200")) {
    put(
      paste0(name, ".itec.", arm),
      fixed(100 * value(name, "ite.cover", arm)$value, 1)
    )
    put(
      paste0(name, ".atec.", arm),
      fixed(100 * value(name, "ate.cover", arm)$value, 1)
    )
  }
}
change("groups.rmse", pick("ihdpGrouped", "group.rmse", "trees200"))
for (name in c("acicYesNo30", "acicYesNo05")) {
  change(paste0(name, ".prob"), pick(name, "rmse", "trees200"))
  change(paste0(name, ".probc"), pick(name, "cover", "trees200"), points100)
  for (arm in c("default", "trees200")) {
    put(
      paste0(name, ".bias.", arm),
      signed(100 * value(name, "ate.bias", arm)$value, 1)
    )
  }
}
for (name in c("acic1k", "acicYesNo30", "hahn500")) {
  for (arm in c("trees50", "trees100", "chains25")) {
    change(paste0(name, ".ite.", arm), pick(name, "ite.rmse", arm))
    change(paste0(name, ".itec.", arm), pick(name, "ite.cover", arm), points100)
    change(paste0(name, ".ate.", arm), pick(name, "ate.error", arm))
  }
  change(
    paste0(name, ".ate.equal"),
    pick(name, "ate.error", "chains25", "trees200")
  )
  change(
    paste0(name, ".ite.equal"),
    pick(name, "ite.rmse", "chains25", "trees200")
  )
  change(
    paste0(name, ".itec.equal"),
    pick(name, "ite.cover", "chains25", "trees200"),
    points100
  )
  middle <- function(arm) {
    median(fits$cpu[fits$problem == name & fits$arm == arm])
  }
  put(
    paste0(name, ".timeratio"),
    fixed(middle("chains25") / middle("trees200"), 2)
  )
}
error <- settings[settings$panel == "acic: ite.rmse", ]
put("settings.lower.large", sum(error$estimate < 0))
error <- settings[settings$panel == "acic1k: ite.rmse", ]
put("settings.lower.small", sum(error$estimate < 0))
put("settings.count", nrow(error))
stopifnot(all(keys$verdict[keys$outcomes == "continuous"] != "worse"))
worse <- keys$outcomes == "yesno" & keys$verdict == "worse"
put("keys.yesno.worse", sum(worse))
better <- keys$outcomes == "continuous" & keys$verdict == "better"
put("keys.cont.better", sum(better))

## ------------------------------------------------- made-up functions, by size

known <- c(
  "friedman",
  "friedmanLow",
  "friedman100",
  "friedman10k",
  "friedman100k",
  "index500",
  "index1k",
  "index10k",
  "index100k",
  "trig500",
  "trig1k",
  "trig10k",
  "trig100k",
  "local10k",
  "local100k"
)
for (name in known) {
  change(paste0(name, ".rmse"), pick(name, "rmse", "trees200"))
  for (arm in c("default", "trees200")) {
    put(
      paste0(name, ".cover.", arm),
      fixed(100 * value(name, "cover", arm)$value, 1)
    )
  }
}
curve <- setdiff(known, c("friedman10k", "friedman100k", "local10k", "local100k"))
for (name in curve) {
  change(paste0(name, ".rmse.chains10"), pick(name, "rmse", "chains10"))
  change(
    paste0(name, ".rmse.equal"),
    pick(name, "rmse", "chains10", "trees200")
  )
  put(
    paste0(name, ".cover.chains10"),
    fixed(100 * value(name, "cover", "chains10")$value, 1)
  )
}
chainsLower <- vapply(
  curve,
  function(name) pick(name, "rmse", "chains10")$hi < 0,
  NA
)
stopifnot(all(chainsLower))
ends <- function(x, digits) {
  paste(unique(fixed(range(x), digits)), collapse = " to ")
}
contest <- v$problem %in% c("acic", "acic1k") & v$reading == "ate.cover" &
  v$arm %in% c("default", "trees200")
stopifnot(sum(contest) == 4L)
put("contest.atec.range", ends(100 * v$value[contest], 0L))
put(
  "effects.timeratio",
  ends(
    vapply(
      c("acic1k", "acicYesNo30", "hahn500"),
      function(p) {
        s <- fits[fits$problem == p, ]
        median(s$cpu[s$arm == "chains25"]) / median(s$cpu[s$arm == "trees200"])
      },
      0
    ),
    2L
  )
)
large <- c("friedman100k", "index100k", "trig100k", "local100k")
lower <- function(names) {
  sum(vapply(names, function(p) pick(p, "rmse", "trees200")$hi < 0, NA))
}
words <- c("none", "one", "two", "three", "four")
put("large.better", words[lower(large) + 1L])
middleSized <- c("friedman10k", "index10k", "trig10k", "local10k")
put("middle.better", words[lower(middleSized) + 1L])
covered <- v[v$problem == "acicYesNo30" & v$reading == "ite.cover" & v$length == 1L, ]
put("acicYesNo30.itec.best", fixed(100 * max(covered$value), 0))
for (name in c("acic1k", "acicYesNo30")) {
  put(
    paste0(name, ".itec.chains"),
    fixed(100 * value(name, "ite.cover", "chains25")$value, 1)
  )
}
put("chains.lower", sum(chainsLower))
put("chains.known", length(curve))
for (name in c("friedman", "friedmanLow", "friedman100")) {
  for (arm in c("trees10", "trees20", "trees500")) {
    change(paste0(name, ".rmse.", arm), pick(name, "rmse", arm))
  }
}
for (i in seq_len(nrow(sizes))) {
  change(paste0("size.", sizes$family[i]), sizes[i, ])
}

## ------------------------------------------------------------------ chains

short <- v[v$reading == "chains" & v$length == 1L, ]
short <- short[!grepl("long", short$arm), ]
a <- short[short$arm == "default", ]
b <- short[short$arm == "trees200", ]
b <- b[match(a$problem, b$problem), ]
put("rhat.lower", sum(b$value < a$value))
put("rhat.problems", nrow(a))
put("settled.default", big(sum(a$hi)))
put("settled.trees200", big(sum(b$hi)))
put("settled.fits", big(sum(a$fits)))
put("rhat.median.default", fixed(median(a$value), 2))
put("rhat.median.trees200", fixed(median(b$value), 2))
for (name in c("friedman", "friedmanLow", "hahn500", "acicYesNo30")) {
  reading <- if (startsWith(name, "friedman")) "rmse" else "ite.rmse"
  for (len in c(1L, 16L)) {
    change(
      paste0(name, ".long", len),
      pick(name, reading, "trees200.long", "default.long", len)
    )
  }
  for (arm in c("default", "trees200")) {
    put(
      paste0(name, ".settled.", arm),
      value(name, "chains", paste0(arm, ".long"), 16L)$hi
    )
  }
}

## -------------------------------------------------------------------- cost

middle <- function(column, rows, arm, threads = "1") {
  s <- timing$rows == rows & timing$arm == arm & timing$threads == threads
  stopifnot(sum(s) == 5L)
  median(timing[[column]][s])
}
allRows <- c(500, 1000, 10000, 100000)
ratios <- function(column, arm, threads = "1") {
  vapply(
    allRows,
    function(n) {
      middle(column, n, arm, threads) / middle(column, n, "default", threads)
    },
    0
  )
}
spread <- function(key, x, digits = 1L) {
  ends <- unique(fixed(range(x), digits))
  put(key, paste(ends, collapse = " to "))
}
spread("time.200", ratios("cpu", "trees200"))
spread("time.chains", ratios("cpu", "chains10"))
spread("wait.200", ratios("seconds", "trees200", "default"))
spread("wait.chains", ratios("seconds", "chains10", "default"))
spread("memory.200", ratios("peakBytes", "trees200"), 2L)
spread("memory.chains", ratios("peakBytes", "chains10"), 1L)
spread("predict.200", ratios("predictSeconds", "trees200", "default"))
spread("predict.chains", ratios("predictSeconds", "chains10", "default"))
spread("size.200", ratios("fitBytes", "trees200"))
spread("size.chains", ratios("fitBytes", "chains10"))
spread(
  "chains.to.200",
  vapply(
    allRows,
    function(n) middle("cpu", n, "chains10") / middle("cpu", n, "trees200"),
    0
  ),
  2L
)
seconds <- function(x) if (x < 9.95) fixed(x, if (x < 1) 2L else 1L) else fixed(x, 0L)
for (n in allRows) {
  for (arm in c("default", "trees200", "chains10")) {
    for (threads in c("1", "default")) {
      put(
        sprintf("sec.%s.%s.%s", format(n, scientific = FALSE), arm, threads),
        seconds(middle("seconds", n, arm, threads))
      )
    }
    put(
      sprintf("gb.%s.%s", format(n, scientific = FALSE), arm),
      fixed(middle("peakBytes", n, arm) / 2^30, 1L)
    )
  }
}

## ------------------------------------------------------- the appendix's tables

names1 <- c(
  acic1k = "Contest, 1,000 rows",
  acic = "Contest, 4,802 rows",
  acicYesNo30 = "Contest, yes/no, 30\\% yes",
  acicYesNo05 = "Contest, yes/no, 5\\% yes",
  ihdpGrouped = "Infant study, groups",
  hahn250 = "Hahn, 250 rows",
  hahn500 = "Hahn, 500 rows",
  index500 = "Single index, 500 rows",
  index1k = "Single index, 1,000",
  index10k = "Single index, 10,000",
  index100k = "Single index, 100,000",
  trig500 = "Trigonometric, 500 rows",
  trig1k = "Trigonometric, 1,000",
  trig10k = "Trigonometric, 10,000",
  trig100k = "Trigonometric, 100,000",
  friedman = "Friedman, 500 rows",
  friedmanLow = "Friedman, low noise",
  friedman100 = "Friedman, 100 predictors",
  friedman10k = "Friedman, 10,000",
  friedman100k = "Friedman, 100,000",
  local10k = "Local features, 10,000",
  local100k = "Local features, 100,000"
)
stopifnot(setequal(names(names1), unique(fits$problem[!real])))
armNames <- c(
  trees10 = "10 trees",
  trees20 = "20 trees",
  trees50 = "50 trees",
  default = "75 trees",
  trees100 = "100 trees",
  trees200 = "200 trees",
  trees500 = "500 trees",
  chains10 = "75, more chains",
  chains25 = "75, more chains"
)
table2 <- function(file, spec, header, body, caption, label, size = "footnotesize") {
  writeLines(
    c(
      sprintf("{\\%s\\setlength{\\tabcolsep}{3.3pt}", size),
      sprintf("\\begin{longtable}{%s}", spec),
      sprintf("\\caption{%s}\\label{%s}\\\\", caption, label),
      "\\toprule",
      header,
      "\\midrule\\endfirsthead",
      "\\toprule",
      header,
      "\\midrule\\endhead",
      "\\bottomrule\\endfoot",
      body,
      "\\end{longtable}}"
    ),
    at(file)
  )
}
cell <- function(e, unit = percent, digits = 1L) {
  sprintf(
    "%s [%s, %s]",
    signed(unit(e$estimate), digits),
    signed(unit(e$lo), digits),
    signed(unit(e$hi), digits)
  )
}
level <- function(x) {
  if (x >= 1000) big(x) else formatC(x, digits = 4, format = "g", flag = "#")
}
tidy <- function(x) {
  x <- gsub("_", " ", sub("^real\\.", "", x), fixed = TRUE)
  gsub("Another-Dataset-on-used-Fiat-500", "used Fiat 500", x, fixed = TRUE)
}

# The real sets: the values at 75, and the change with each other setting.
body <- character()
for (kind in c("continuous", "yesno")) {
  reading <- if (kind == "continuous") "rmse" else "logLoss"
  s <- unique(d[d$outcome == kind, c("problem", "rows")])
  s <- s[order(s$rows), ]
  body <- c(
    body,
    sprintf(
      "\\multicolumn{7}{l}{\\emph{%s}}\\\\",
      if (kind == "continuous") "Continuous, RMSE" else "Yes/no, log loss"
    )
  )
  for (i in seq_len(nrow(s))) {
    p <- s$problem[i]
    body <- c(
      body,
      paste0(
        paste(
          c(
            paste0(tidy(p), if (grepl("polish", p)) "\\textsuperscript{*}"),
            big(s$rows[i]),
            level(value(p, reading, "default")$value),
            vapply(
              c("trees50", "trees100", "trees200", "chains10"),
              function(a) cell(pick(p, reading, a)),
              ""
            )
          ),
          collapse = " & "
        ),
        "\\\\"
      )
    )
  }
  body <- c(
    body,
    paste0(
      paste(
        c(
          "\\textbf{Mean}",
          "",
          "",
          vapply(
            c("trees50", "trees100", "trees200", "chains10"),
            function(a) cell(pick(paste0("over.", kind), reading, a)),
            ""
          )
        ),
        collapse = " & "
      ),
      "\\\\"
    ),
    if (kind == "continuous") "\\addlinespace"
  )
}
table2(
  "tab-real.tex",
  "lrrllll",
  "Data set & Rows & 75 trees & 50 trees & 100 trees & 200 trees & 75, more chains\\\\",
  body,
  paste(
    "The public data sets. Rows are training rows. The third column is the test",
    "error at 75 trees; the others are its change in percent with the 95\\%",
    "interval over the set's splits. \\textsuperscript{*}Over 5\\% of the fits",
    "failed: shown, not in the mean."
  ),
  "tab:real",
  "scriptsize"
)

# The simulated problems: every setting's own values.
body <- character()
order1 <- c("trees10", "trees20", "trees50", "default", "trees100", "trees200", "trees500", "chains10", "chains25")
for (p in names(names1)) {
  effect <- any(v$problem == p & v$reading == "ite.rmse")
  armsHere <- order1[order1 %in% v$arm[v$problem == p & v$length == 1L]]
  for (a in armsHere) {
    get <- function(reading) {
      if (!any(v$problem == p & v$reading == reading)) {
        return(NULL)
      }
      value(p, reading, a)
    }
    num <- function(e, digits = 3) {
      if (is.null(e)) {
        return("")
      }
      sprintf("%s (%s)", formatC(e$value, digits = digits, format = "g", flag = "#"), formatC(e$error, digits = 2, format = "g"))
    }
    share <- function(e) if (is.null(e)) "" else sprintf("%s", fixed(100 * e$value, 1))
    chains <- value(p, "chains", a)
    body <- c(
      body,
      paste0(
        paste(
          c(
            if (a == armsHere[1L]) names1[[p]] else "",
            armNames[[a]],
            num(get(if (effect) "ite.rmse" else "rmse")),
            share(get(if (effect) "ite.cover" else "cover")),
            num(get(if (effect) "ite.width" else "width")),
            num(get(if (effect) "ite.bias" else "bias"), 2),
            num(get("ate.error")),
            share(get("ate.cover")),
            fixed(chains$value, 2),
            fixed(chains$lo, 0)
          ),
          collapse = " & "
        ),
        "\\\\"
      )
    )
  }
  body <- c(body, "\\addlinespace[2pt]")
}
table2(
  "tab-sim.tex",
  "llrrrrrrrr",
  paste(
    "& & \\multicolumn{4}{c}{Function, or individual effects} &",
    "\\multicolumn{2}{c}{Average effect} & \\multicolumn{2}{c}{Chains}\\\\",
    "\\cmidrule(lr){3-6}\\cmidrule(lr){7-8}\\cmidrule(lr){9-10}",
    "Problem & Setting & RMSE & Cov. & Width & Bias & RMSE & Cov. &",
    "$\\hat R$ & ESS\\\\"
  ),
  body,
  paste(
    "The simulated problems: each setting's own values, with Monte Carlo",
    "standard errors in parentheses. Coverage in percent of 95\\% intervals. The",
    "average effect's error is in standard deviations of the outcome. $\\hat R$",
    "and the bulk effective sample size are medians over data sets of the worst",
    "quantity followed."
  ),
  "tab:sim",
  "scriptsize"
)

# The same: the change against 75 trees.
body <- character()
for (p in names(names1)) {
  effect <- any(v$problem == p & v$reading == "ite.rmse")
  s <- d[d$problem == p & d$against == "default" & d$length == 1L, ]
  armsHere <- order1[order1 %in% s$arm]
  for (a in armsHere) {
    get <- function(reading, unit = percent) {
      if (!any(s$reading == reading)) {
        return("")
      }
      cell(pick(p, reading, a), unit)
    }
    body <- c(
      body,
      paste0(
        paste(
          c(
            if (a == armsHere[1L]) names1[[p]] else "",
            armNames[[a]],
            get(if (effect) "ite.rmse" else "rmse"),
            get(if (effect) "ite.cover" else "cover", points100),
            get("ate.error"),
            get("ate.cover", points100)
          ),
          collapse = " & "
        ),
        "\\\\"
      )
    )
  }
  body <- c(body, "\\addlinespace[2pt]")
}
table2(
  "tab-change.tex",
  "llllll",
  paste(
    "& & \\multicolumn{2}{c}{Function, or individual effects} &",
    "\\multicolumn{2}{c}{Average effect}\\\\",
    "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}",
    "Problem & Setting & Error, percent & Coverage, points & Error, percent &",
    "Coverage, points\\\\"
  ),
  body,
  paste(
    "The simulated problems: the change against 75 trees with the shipped",
    "chains, with 95\\% intervals. A dash: no interval, since no",
    "pair of fits differed in whether it covered. Those for the average effect's",
    "coverage are rough: few data sets differ."
  ),
  "tab:change",
  "scriptsize"
)

# The effect problems' other measures, 200 against 75.
otherNames <- c(
  "rmse" = "Probability, RMSE",
  "cover" = "Probability, coverage",
  "group.rmse" = "Group effects, RMSE",
  "group.cover" = "Group effects, coverage",
  "groupSd.rmse" = "Spread of groups, RMSE",
  "groupSd.cover" = "Spread of groups, coverage",
  "ate.bias" = "Average effect, bias",
  "ate.length" = "Average effect, interval length",
  "ate.coverTails" = "Average effect, coverage of quantile intervals",
  "ite.width" = "Individual effects, interval length",
  "pate.error" = "Population average effect, RMSE",
  "pate.cover" = "Population average effect, coverage"
)
body <- character()
for (p in names(names1)) {
  if (!any(v$problem == p & v$reading == "ite.rmse")) {
    next
  }
  first <- TRUE
  for (r in names(otherNames)) {
    if (!any(v$problem == p & v$reading == r)) {
      next
    }
    e <- pick(p, r, "trees200")
    a <- value(p, r, "default")$value
    b <- value(p, r, "trees200")$value
    isCover <- grepl("over", r, fixed = TRUE)
    isRatio <- grepl("rmse|error", r)
    show <- function(x) {
      if (isCover) fixed(100 * x, 1) else sub("^-", "$-$", formatC(x, digits = 3, format = "g", flag = "#"))
    }
    three <- function(x) {
      sub("^-", "$-$", formatC(x, digits = 2, format = "g", flag = "#"))
    }
    body <- c(
      body,
      paste0(
        paste(
          c(
            if (first) names1[[p]] else "",
            otherNames[[r]],
            show(a),
            show(b),
            if (isCover) {
              paste(cell(e, points100), "points")
            } else if (isRatio) {
              paste(cell(e), "percent")
            } else {
              sprintf("%s [%s, %s]", three(e$estimate), three(e$lo), three(e$hi))
            }
          ),
          collapse = " & "
        ),
        "\\\\"
      )
    )
    first <- FALSE
  }
  body <- c(body, "\\addlinespace[2pt]")
}
table2(
  "tab-other.tex",
  "llrrl",
  "Problem & Measure & 75 trees & 200 trees & Change, 200 against 75\\\\",
  body,
  paste(
    "The other measures of the effect problems, 200 trees against 75, with",
    "95\\% intervals. The average effect's bias and interval length are in",
    "standard deviations of the outcome."
  ),
  "tab:other",
  "scriptsize"
)

# The key measures, with the adjusted p values.
readingNames <- c(
  ate.error = "average effect, error",
  ate.cover = "average effect, coverage",
  ite.rmse = "individual effects, error",
  ite.cover = "individual effects, coverage",
  cover = "probability, coverage"
)
body <- character()
for (i in seq_len(nrow(keys))) {
  k <- keys[i, ]
  isError <- k$how %in% c("root", "error")
  p <- function(x) if (x < 0.001) "$<$0.001" else fixed(x, 3)
  body <- c(
    body,
    if (i > 1L && k$outcomes != keys$outcomes[i - 1L]) "\\addlinespace",
    paste0(
      paste(
        c(
          names1[[k$problem]],
          readingNames[[k$reading]],
          paste(cell(k, if (isError) percent else points100), if (isError) "percent" else "points"),
          p(k$p),
          p(k$adjusted),
          k$verdict
        ),
        collapse = " & "
      ),
      "\\\\"
    )
  )
}
table2(
  "tab-keys.tex",
  "llllll",
  "Problem & Measure & 200 trees against 75 & $p$ & Adjusted & Reading for 200\\\\",
  body,
  paste(
    "The key measures: 95\\% intervals are not adjusted; the $p$ values are",
    "adjusted by Holm's method within each kind of outcome."
  ),
  "tab:keys",
  "scriptsize"
)

# Over the real sets: every measure, with the two checks the registered report
# prints beside the interval. The yes/no rows there are over all 20 sets.
heads <- grep("^[A-Za-z]+( \\*)?, [a-z0-9]+ against [a-z0-9]+$", registered)
overs <- grep("^  over [0-9]+ sets", registered)
measure <- c(
  rmse = "RMSE",
  crps = "CRPS",
  cover = "Coverage",
  logLoss = "Log loss",
  brier = "Brier score",
  auc = "Area under the curve"
)
readingAt <- vapply(
  overs,
  function(i) sub(" .*|,.*", "", registered[max(heads[heads < i])]),
  ""
)
body <- character()
last <- ""
for (i in overs[order(match(readingAt, names(measure)))]) {
  h <- registered[max(heads[heads < i])]
  reading <- sub(" .*|,.*", "", h)
  if (!reading %in% names(measure)) {
    next
  }
  arm <- sub(".*, ([a-z0-9]+) against.*", "\\1", h)
  against <- sub(".* against ", "", h)
  isPoints <- reading %in% c("cover", "auc")
  shown <- sub(", Wilcoxon.*", "", registered[i])
  x <- as.numeric(regmatches(shown, gregexpr("[+-][0-9.]+", shown))[[1L]])
  stopifnot(length(x) == 5L)
  kind <- if (reading %in% c("rmse", "crps", "cover")) "continuous" else "yesno"
  own <- pick(paste0("over.", kind, ".all"), reading, arm, against)
  stopifnot(abs(own$estimate - x[1L]) < 6e-5)
  unit <- if (isPoints) points100 else percent
  digits <- 2L
  used <- pick(paste0("over.", kind), reading, arm, against)
  body <- c(
    body,
    if (nzchar(last) && last != reading) "\\addlinespace[2pt]",
    paste0(
      paste(
        c(
          if (last == reading) "" else measure[[reading]],
          armNames[[arm]],
          armNames[[against]],
          cell(used, unit, digits),
          sprintf("[%s, %s]", signed(unit(x[4L]), digits), signed(unit(x[5L]), digits)),
          sub(".*Wilcoxon p ([0-9.e-]+).*", "\\1", registered[i])
        ),
        collapse = " & "
      ),
      "\\\\"
    )
  )
  last <- reading
}
table2(
  "tab-over.tex",
  "llllll",
  "Measure & Setting & Against & Mean change, 95\\% interval & Resampled & Wilcoxon $p$\\\\",
  body,
  paste(
    "The public data sets, each counted once: mean change in percent, or in",
    "points for coverage. The interval leaves out",
    "the set with failed fits; the two checks beside it, for yes/no outcomes,",
    "keep it."
  ),
  "tab:over"
)
main <- grep("^rmse \\*, trees200 against default$", registered)
put("wilcoxon.cont", sub(".*Wilcoxon p ([0-9.e-]+).*", "\\1", registered[min(overs[overs > main])]))

# Clean timings.
body <- character()
order2 <- c("trees10", "trees20", "trees50", "default", "trees100", "trees200", "trees500", "chains10")
for (n in allRows) {
  for (a in order2) {
    body <- c(
      body,
      paste0(
        paste(
          c(
            if (a == order2[1L]) big(n) else "",
            armNames[[a]],
            seconds(middle("seconds", n, a, "1")),
            seconds(middle("seconds", n, a, "default")),
            seconds(middle("predictSeconds", n, a, "1")),
            seconds(middle("predictSeconds", n, a, "default")),
            fixed(middle("peakBytes", n, a) / 2^30, 2),
            fixed(middle("fitBytes", n, a) / 2^20, 0)
          ),
          collapse = " & "
        ),
        "\\\\"
      )
    )
  }
  body <- c(body, "\\addlinespace[2pt]")
}
table2(
  "tab-time.tex",
  "rlrrrrrr",
  paste(
    "& & \\multicolumn{2}{c}{Fit, seconds} & \\multicolumn{2}{c}{Predict 10,000",
    "rows, s} & Peak & Saved fit\\\\",
    "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}",
    "Rows & Setting & 1 thread & default & 1 thread & default & GB & MB\\\\"
  ),
  body,
  paste(
    "Clean timings on Friedman's function with 10 predictors: medians of five",
    "runs, the trees kept. 500 to 10,000 rows on an 8-core AMD Ryzen 7 3700X,",
    "100,000 rows on a 4-core Intel i3-14100."
  ),
  "tab:time",
  "scriptsize"
)
writeLines(lines, at("numbers.tex"))
cat(length(lines), "numbers\n")
