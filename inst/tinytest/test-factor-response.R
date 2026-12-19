# family = "auto" response-type detection and categorical-response routing:
# the formula path no longer hard-errors on a factor response, auto detects the
# response type at every entry point, logical and character responses coerce,
# and a family that cannot fit a categorical response meets an informative
# error instead of silently fitting the integer level codes.

set.seed(101)
n <- 120L
x <- matrix(runif(n * 3L), n, 3L)
colnames(x) <- c("x1", "x2", "x3")
lin <- 2 * (x[, 1L] - 0.5) + (x[, 2L] - x[, 3L])
yb <- rbinom(n, 1L, plogis(lin))
yf2 <- factor(ifelse(yb == 1L, "yes", "no"), levels = c("no", "yes"))
ylog <- yb == 1L
ychar <- as.character(yf2)
y3 <- factor(sample(c("a", "b", "c"), n, replace = TRUE))
df <- data.frame(
  x,
  yf2 = yf2,
  y3 = y3,
  ychar = ychar,
  stringsAsFactors = FALSE
)

controlFactorResponse <- function() {
  dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    updateState = FALSE
  )
}

# --- dbarts formula + 2-level factor fits probit, matching x/y bit for
# bit at the same seed (formerly "range not meaningful for factors") ---
set.seed(7)
s.form <- suppressMessages(dbarts(
  yf2 ~ x1 + x2 + x3,
  df,
  control = controlFactorResponse(),
  n.trees = 25L
))
expect_equal(s.form$model@family, "probit")
expect_true(s.form$control@binary)
set.seed(7)
s.xy <- suppressMessages(dbarts(
  x,
  yf2,
  control = controlFactorResponse(),
  n.trees = 25L
))
expect_equal(s.xy$model@family, "probit")
expect_identical(s.form$run(30L, 30L)$train, s.xy$run(30L, 30L)$train)

# the verdict names the detected type and resolved family; dbarts()'s own
# default verbose is FALSE, so the message needs an explicit opt-in, and
# verbose = FALSE (the default) stays silent
expect_message(
  dbarts(
    x,
    yf2,
    verbose = TRUE,
    control = controlFactorResponse(),
    n.trees = 25L
  ),
  "2-level factor response detected, fitting family = \"probit\""
)
expect_silent(dbarts(x, yf2, control = controlFactorResponse(), n.trees = 25L))

# --- logical response == 0/1-numeric probit, bit for bit ---
set.seed(8)
s.log <- suppressMessages(dbarts(
  x,
  ylog,
  control = controlFactorResponse(),
  n.trees = 25L
))
set.seed(8)
s.num <- dbarts(
  x,
  as.double(yb),
  control = controlFactorResponse(),
  n.trees = 25L
)
expect_equal(s.log$model@family, "probit")
expect_equal(s.num$model@family, "probit")
expect_identical(s.log$run(30L, 30L)$train, s.num$run(30L, 30L)$train)

# --- a two-value character response is refused, at every door and in both
# --- forms: its sort order, which depends on the locale, would pick the
# --- success. The message names both values and writes both factor() calls
# --- and 0/1; the values and the order come from the data, not the locale.
charMessage <- paste0(
  "the response must be binary, and a character response does not say ",
  "which value is the success: write factor(%1$s, levels = c(\"yes\", ",
  "\"no\")) if \"no\" is the success, or factor(%1$s, levels = c(\"no\", ",
  "\"yes\")) if \"yes\" is, or 0/1"
)
charMessageFor <- function(label) sprintf(charMessage, label)
expect_error(
  dbarts(x, ychar, control = controlFactorResponse(), n.trees = 25L),
  charMessageFor("ychar"),
  fixed = TRUE
)
expect_error(
  dbarts(ychar ~ x1 + x2 + x3, df, control = controlFactorResponse()),
  charMessageFor("ychar"),
  fixed = TRUE
)
expect_error(
  dbarts(
    ychar ~ x1 + x2 + x3,
    df,
    family = "logistic",
    control = controlFactorResponse()
  ),
  charMessageFor("ychar"),
  fixed = TRUE
)
expect_error(
  dbarts(
    ychar ~ x1 + x2 + x3,
    df,
    family = "probit",
    control = controlFactorResponse()
  ),
  charMessageFor("ychar"),
  fixed = TRUE
)
expect_error(
  dbarts(
    toupper(ychar) ~ x1 + x2 + x3,
    df,
    control = controlFactorResponse()
  ),
  "factor(toupper(ychar), levels = c(\"NO\", \"YES\")) if \"YES\" is",
  fixed = TRUE
)
expect_error(
  dbartsSpec(dbartsData(ychar ~ x1 + x2 + x3, df)),
  charMessageFor("y"),
  fixed = TRUE
)
expect_error(
  bart(
    ychar ~ x1 + x2 + x3,
    df,
    n.samples = 10L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  ),
  charMessageFor("ychar"),
  fixed = TRUE
)
expect_error(
  bart(
    x,
    ychar,
    n.samples = 10L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  ),
  "a character response does not say which value is the success",
  fixed = TRUE
)
expect_error(
  suppressWarnings(rbart_vi(
    ychar ~ x1 + x2 + x3,
    df,
    group.by = rep(1:3, length.out = n),
    n.samples = 10L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  )),
  "a character response does not say which value is the success",
  fixed = TRUE
)
expect_error(
  xbart(ychar ~ x1 + x2 + x3, df, n.reps = 1L, n.trees = 5L, n.samples = 5L),
  charMessageFor("ychar"),
  fixed = TRUE
)
expect_error(
  xbart(x, ychar, n.reps = 1L, n.trees = 5L, n.samples = 5L),
  charMessageFor("ychar"),
  fixed = TRUE
)
# --- family = "ordinal" refuses text whatever its number of values (its
# --- categories have no order; the sort order, which depends on the locale,
# --- would make one) and writes the factor() call from the data's values
ordMessage <- function(label, values) {
  paste0(
    label,
    " is text, so its categories have no order. For an ordinal fit, make it ",
    "a factor with the levels from lowest to highest: factor(",
    label,
    ", levels = c(",
    paste0("\"", values, "\"", collapse = ", "),
    ")), reordered as needed."
  )
}
ord3 <- c("high", "low", "Mid")[sample(3L, n, TRUE)]
ordNum <- as.character(sample(1:5, n, TRUE))
df$ord3 <- ord3
df$ordNum <- ordNum
ordArgs <- list(
  n.samples = 10L,
  n.burn = 5L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
)
for (case in list(
  list(response = "ychar", values = c("no", "yes")),
  list(response = "ord3", values = c("Mid", "high", "low")),
  list(response = "ordNum", values = as.character(1:5))
)) {
  label <- case$response
  want <- ordMessage(label, case$values)
  frm <- as.formula(paste(label, "~ x1 + x2 + x3"))
  expect_error(
    dbarts(
      frm,
      df,
      family = "ordinal",
      control = controlFactorResponse(),
      n.trees = 5L
    ),
    want,
    fixed = TRUE
  )
  expect_error(
    do.call(bart, c(list(frm, df, family = "ordinal"), ordArgs)),
    want,
    fixed = TRUE
  )
  expect_error(
    dbartsSpec(dbartsData(frm, df), family = "ordinal"),
    ordMessage("y", case$values),
    fixed = TRUE
  )
  expect_error(
    dbarts(
      x,
      df[[label]],
      family = "ordinal",
      control = controlFactorResponse(),
      n.trees = 5L
    ),
    "is text, so its categories have no order",
    fixed = TRUE
  )
  expect_error(
    do.call(bart, c(list(x, df[[label]], family = "ordinal"), ordArgs)),
    ordMessage("y", case$values),
    fixed = TRUE
  )
}
# many values: five are listed, then "..."
expect_error(
  dbarts(
    x,
    letters[sample(9L, n, TRUE)],
    family = "ordinal",
    control = controlFactorResponse(),
    n.trees = 5L
  ),
  "levels = c(\"a\", \"b\", \"c\", \"d\", \"e\", ...)), with all 9 values,",
  fixed = TRUE
)
# an unordered factor stays accepted, with its note
expect_message(
  dbarts(
    y3 ~ x1 + x2 + x3,
    df,
    family = "ordinal",
    control = controlFactorResponse(),
    n.trees = 5L
  ),
  "category order is taken from the level order",
  fixed = TRUE
)
# multinomial keeps taking text
expect_silent(suppressMessages(
  do.call(bart, c(list(x, ord3, family = "multinomial"), ordArgs))
))

# --- setData: a data object built from text is refused by a binary sampler
# --- (a 0/1 one and a factor one) and by an ordinal one, and a multinomial
# --- sampler still takes three-value text
sampler01 <- suppressMessages(dbarts(
  x,
  yb,
  control = controlFactorResponse(),
  n.trees = 5L
))
samplerFac <- suppressMessages(dbarts(
  x,
  yf2,
  control = controlFactorResponse(),
  n.trees = 5L
))
charData <- dbartsData(ychar ~ x1 + x2 + x3, df)
for (s in list(sampler01, samplerFac)) {
  expect_error(
    s$setData(charData),
    charMessageFor("y"),
    fixed = TRUE
  )
}
ordFit <- suppressMessages(dbarts(
  ordered(sample(c("a", "b", "c"), n, TRUE)) ~ x1 + x2 + x3,
  df,
  family = "ordinal",
  control = controlFactorResponse(),
  n.trees = 5L
))
expect_error(
  ordFit$setData(dbartsData(ychar ~ x1 + x2 + x3, df)),
  ordMessage("y", c("no", "yes")),
  fixed = TRUE
)
expect_error(
  ordFit$setData(dbartsData(ord3 ~ x1 + x2 + x3, df)),
  ordMessage("y", c("Mid", "high", "low")),
  fixed = TRUE
)
multiSampler <- suppressMessages(dbarts(
  x,
  ord3,
  family = "multinomial",
  control = controlFactorResponse(),
  n.trees = 5L
))
expect_silent(multiSampler$setData(dbartsData(ord3 ~ x1 + x2 + x3, df)))
# any other family says what its creation says
samplerGaussian <- suppressMessages(dbarts(
  x,
  rnorm(n),
  control = controlFactorResponse(),
  n.trees = 5L
))
expect_error(
  samplerGaussian$setData(dbartsData(ychar ~ x1 + x2 + x3, df)),
  tryCatch(
    dbarts(ychar ~ x1 + x2 + x3, df, family = "gaussian", n.trees = 5L),
    error = conditionMessage
  ),
  fixed = TRUE
)
expect_error(
  samplerGaussian$setData(dbartsData(ychar ~ x1 + x2 + x3, df)),
  "family \"gaussian\" cannot fit a character response; for a binary fit, make it a factor or 0/1",
  fixed = TRUE
)
expect_error(
  samplerGaussian$setData(dbartsData(ord3 ~ x1 + x2 + x3, df)),
  tryCatch(
    dbarts(ord3 ~ x1 + x2 + x3, df, family = "gaussian", n.trees = 5L),
    error = conditionMessage
  ),
  fixed = TRUE
)
# a 2-level factor keeps its sentence about family = "auto"
expect_error(
  dbarts(yf2 ~ x1 + x2 + x3, df, family = "gaussian", n.trees = 5L),
  "cannot fit a factor response; a 2-level factor is a binary classification (family = \"auto\" fits probit)",
  fixed = TRUE
)
# a survival sampler needs survival times, as at creation
if (requireNamespace("survival", quietly = TRUE)) {
  df$time <- rexp(n)
  df$status <- rbinom(n, 1L, 0.7)
  for (fam in c("aft", "hazard")) {
    surv <- suppressMessages(dbarts(
      survival::Surv(time, status) ~ x1 + x2 + x3,
      df,
      family = fam,
      control = controlFactorResponse(),
      n.trees = 5L
    ))
    expect_error(
      surv$setData(dbartsData(ychar ~ x1 + x2 + x3, df)),
      paste0(
        "family \"",
        fam,
        "\" needs a survival::Surv or two-column (time, status) response"
      ),
      fixed = TRUE
    )
  }
}
# setResponse of text on an ordinal sampler: the ordinal message
expect_error(
  ordFit$setResponse(ord3),
  ordMessage("y", c("Mid", "high", "low")),
  fixed = TRUE
)
# a name that is not syntactic is written with backticks
names(df)[names(df) == "ychar"] <- "my y"
expect_error(
  dbarts(`my y` ~ x1 + x2 + x3, df, family = "ordinal", n.trees = 5L),
  "factor(`my y`, levels = c(\"no\", \"yes\"))",
  fixed = TRUE
)
# three-value text into a probit sampler says what creation says
expect_error(
  sampler01$setData(dbartsData(ord3 ~ x1 + x2 + x3, df)),
  "family \"probit\" cannot fit a 3-level character response; a 3+-level character is multinomial",
  fixed = TRUE
)
# the refused sampler is as it was, and 0/1 data still go in
expect_silent(sampler01$setData(dbartsData(yb ~ x1 + x2 + x3, df)))

# the values are the data's: another pair, and NA, which is no value
expect_error(
  dbarts(x, ifelse(yb == 1L, "Zed", "alpha")[c(NA, seq_len(n - 1L))]),
  ", levels = c(\"Zed\", \"alpha\")) if \"alpha\" is, or 0/1",
  fixed = TRUE
)
# one value or three keep their own messages
expect_silent(suppressWarnings(dbarts(x, rep("a", n))))
expect_error(
  dbarts(x, sample(c("a", "b", "c"), n, TRUE)),
  "3-level character response",
  fixed = TRUE
)
# a factor, a logical and 0/1 are accepted, and the factor's second level is
# the success
set.seed(7)
s.fac <- suppressMessages(dbarts(
  x,
  yf2,
  control = controlFactorResponse(),
  n.trees = 25L
))
set.seed(7)
s.chr01 <- suppressMessages(dbarts(
  x,
  yb,
  control = controlFactorResponse(),
  n.trees = 25L
))
expect_identical(s.fac$run(30L, 30L)$train, s.chr01$run(30L, 30L)$train)

# --- 2-level ordered factor: binary, so probit (a 3+-level ordered factor
# --- auto-dispatches to ordinal instead; test-ordinal.R covers that) ---
expect_message(
  dbarts(
    x,
    ordered(yf2),
    verbose = TRUE,
    control = controlFactorResponse(),
    n.trees = 25L
  ),
  "2-level ordered factor response detected, fitting family = \"probit\""
)
expect_silent(dbarts(
  x,
  ordered(yf2),
  control = controlFactorResponse(),
  n.trees = 25L
))

# --- an explicit family that contradicts a factor response errors ---
expect_error(
  dbarts(
    x,
    yf2,
    family = "gaussian",
    control = controlFactorResponse(),
    n.trees = 25L
  ),
  "cannot fit a factor response"
)

# --- a 3+-level factor errors informatively in the single-forest
# entry points (never a silent gaussian on the integer level codes) ---
expect_error(
  dbarts(x, y3, control = controlFactorResponse(), n.trees = 25L),
  "multinomial"
)
expect_error(
  dbarts(
    y3 ~ x1 + x2 + x3,
    df,
    control = controlFactorResponse(),
    n.trees = 25L
  ),
  "multinomial"
)
expect_error(
  bartBT(
    x,
    y3,
    ndpost = 5L,
    nskip = 5L,
    ntree = 10L,
    nchain = 1L,
    nthread = 1L,
    verbose = FALSE
  ),
  "multinomial"
)
# xbart resolves an EXPLICIT family, so it refuses under its
# own caller-naming text rather than the family = "auto" arm's
expect_error(
  xbart(
    x,
    y3,
    n.samples = 5L,
    n.reps = 1L,
    n.trees = 10L,
    k = 2,
    n.threads = 1L
  ),
  "xbart does not fit a 3-level factor response"
)
# --- bart: formula + 2-level factor probit matches x/y bit for bit ---
b.args <- list(
  n.trees = 20L,
  n.chains = 1L,
  n.threads = 1L,
  n.burn = 15L,
  n.samples = 15L,
  verbose = FALSE,
  keepTrees = TRUE
)
set.seed(9)
b.form <- suppressMessages(
  do.call(bart, c(list(yf2 ~ x1 + x2 + x3, data = df), b.args))
)
set.seed(9)
b.xy <- suppressMessages(do.call(bart, c(list(x, yf2), b.args)))
expect_equal(b.form$family, "probit")
expect_identical(unname(b.form$yhat.train), b.xy$yhat.train)

# --- bart: auto 3-level factor -> multinomial == explicit, with verdict ---
# bart()'s own default verbose is TRUE (contrast dbarts()'s FALSE above), so
# the message fires without asking; verbose = FALSE silences it
m.args <- list(
  n.trees = 20L,
  n.chains = 1L,
  n.threads = 1L,
  n.burn = 12L,
  n.samples = 12L
)
set.seed(11)
expect_message(
  m.auto <- do.call(bart, c(list(x, y3), m.args)),
  "3-level factor response detected, fitting family = \"multinomial\""
)
set.seed(11)
m.exp <- do.call(bart, c(list(x, y3, family = "multinomial"), m.args))
expect_inherits(m.auto, "bartMultinomial")
expect_identical(m.auto$yhat.train, m.exp$yhat.train)

set.seed(11)
expect_silent(
  m.autoQuiet <- do.call(bart, c(list(x, y3, verbose = FALSE), m.args))
)
expect_identical(m.autoQuiet$yhat.train, m.auto$yhat.train)
rm(m.autoQuiet)
