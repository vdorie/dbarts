# A hazard fit refuses no row count: before its person-period rows are built
# it projects its peak memory, and when that exceeds the machine's physical
# memory it warns once per session (dbartsMemoryWarning) and runs. The
# unexported option dbarts.physicalMemory stands in for the machine's figure,
# NA for one that cannot be read, and dbarts.cgroupRoot a fake file tree for the
# cgroup limit on the process.

memoryKey <- "hazardMemory"
onceState <- dbarts:::onceWarnState
resetKey <- function() onceState[[memoryKey]] <- NULL
emptyRoot <- tempfile("cgroup-none")
dir.create(emptyRoot)
oldOptions <- options(
  dbarts.physicalMemory = NULL,
  dbarts.cgroupRoot = emptyRoot
)

# ---- the projection's arithmetic ----
hazardFitBytes <- dbarts:::hazardFitBytes
hazardRunSettings <- dbarts:::hazardRunSettings
defaults <- hazardRunSettings(
  dbartsControl(n.chains = 4L, n.threads = 1L, n.samples = 500L),
  75L
)
# bart()'s defaults: 200 + 34 * 3 shared, 20 + 8 * 75 a chain, and 16 bytes a
# kept draw at the peak, 4 x 500 of them a training row
expect_equal(hazardFitBytes(1, 0, 3L, defaults), 34782)
expect_equal(
  hazardFitBytes(1e7, 0, 3L, defaults),
  1e7 * (200 + 34 * 3 + 4 * (20 + 8 * 75) + 16 * 4 * 500)
)
# a held-out row: 30 + 36 a predictor column, 4 a tree a chain and every kept
# draw
expect_equal(
  hazardFitBytes(0, 1, 3L, defaults),
  30 + 36 * 3 + 4 * 4 * 75 + 16 * 2000
)
expect_equal(
  hazardFitBytes(2, 5, 10L, defaults),
  2 *
    hazardFitBytes(1, 0, 10L, defaults) +
    5 * hazardFitBytes(0, 1, 10L, defaults)
)
# keepTrainingFits = FALSE drops the training rows' kept draws only
noTraining <- hazardRunSettings(
  dbartsControl(
    n.chains = 4L,
    n.threads = 1L,
    n.samples = 500L,
    keepTrainingFits = FALSE
  ),
  75L
)
expect_equal(hazardFitBytes(1, 0, 3L, noTraining), 2782)
expect_equal(
  hazardFitBytes(0, 1, 3L, noTraining),
  30 + 36 * 3 + 4 * 4 * 75 + 16 * 2000
)
# keepFits = FALSE drops every row's
noFits <- hazardRunSettings(
  dbartsControl(
    n.chains = 4L,
    n.threads = 1L,
    n.samples = 500L,
    keepFits = FALSE
  ),
  75L
)
expect_equal(
  hazardFitBytes(1, 1, 3L, noFits),
  2782 + 30 + 36 * 3 + 4 * 4 * 75
)
# a row count past the integer range is projected in double precision
expect_equal(hazardFitBytes(3e9, 0, 3L, defaults), 3e9 * 34782)

# ---- the machine's memory, read in C ----
options(dbarts.physicalMemory = NULL)
machine <- dbarts:::physicalMemory()
expect_true(is.double(machine) && length(machine) == 1L)
if (Sys.info()[["sysname"]] %in% c("Darwin", "Linux", "Windows")) {
  expect_true(is.finite(machine) && machine > 0 && machine == round(machine))
}

# ---- the warning, once per session, and the fit runs ----
set.seed(3L)
numSubjects <- 60L
x <- matrix(rnorm(numSubjects * 2L), numSubjects, 2L)
time <- rexp(numSubjects)
status <- rbinom(numSubjects, 1L, 0.7)
xTest <- matrix(rnorm(10L * 2L), 10L, 2L)
fitHazard <- function(...) {
  dbarts::bart(
    x,
    cbind(time, status),
    family = "hazard",
    n.trees = 5L,
    n.samples = 10L,
    n.burn = 5L,
    n.chains = 2L,
    n.threads = 1L,
    verbose = FALSE,
    ...
  )
}
collect <- function(expr) {
  memory <- list()
  value <- withCallingHandlers(expr, dbartsMemoryWarning = function(w) {
    memory[[length(memory) + 1L]] <<- w
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = memory)
}

# a quarter of a megabyte, which every fit below exceeds
options(dbarts.physicalMemory = 2^18)
resetKey()
first <- collect(fitHazard(test = xTest))
expect_equal(length(first$warnings), 1L)
expect_inherits(first$warnings[[1L]], "dbartsWarning")
# no refusal: the fit runs whatever the projection says
expect_inherits(first$value, "bart")
rows <- length(first$value$y)
testRows <- 10L * length(first$value$periods)
# distinct times: subject i of the sorted times is at risk i periods
expect_equal(rows, numSubjects * (numSubjects + 1L) / 2L)
projected <- hazardFitBytes(
  rows,
  testRows,
  2L,
  hazardRunSettings(
    dbartsControl(n.chains = 2L, n.threads = 1L, n.samples = 10L),
    5L
  )
)
expect_equal(
  conditionMessage(first$warnings[[1L]]),
  paste0(
    "the hazard fit expands to ",
    rows,
    " person-period rows and ",
    testRows,
    " test rows; at 2 chains keeping 10 draws a chain of the training fits ",
    "it needs about ",
    dbarts:::formatBytes(projected),
    " at its peak, and this machine has 0.25 MB; coarsen the grid with ",
    "hazard(breaks = ), set keepTrainingFits = FALSE, or run fewer chains. ",
    "This warning does not stop the fit and is shown once per session"
  )
)
# once per session
expect_equal(length(collect(fitHazard(test = xTest))$warnings), 0L)
# the trigger is the projection itself: a machine of exactly that memory is
# not warned, and one a byte smaller is
options(dbarts.physicalMemory = projected)
resetKey()
expect_equal(length(collect(fitHazard(test = xTest))$warnings), 0L)
options(dbarts.physicalMemory = projected - 1)
expect_equal(length(collect(fitHazard(test = xTest))$warnings), 1L)
# and the fit is the one an unwarned session makes
options(dbarts.physicalMemory = NA)
unwarned <- fitHazard(test = xTest, seed = 2L)
options(dbarts.physicalMemory = 2^18)
resetKey()
warned <- collect(fitHazard(test = xTest, seed = 2L))
expect_equal(length(warned$warnings), 1L)
expect_identical(warned$value$yhat.train, unwarned$yhat.train)
expect_identical(warned$value$yhat.test, unwarned$yhat.test)

# the formula door warns from the same projection, and names only the levers
# the run has: no kept training fits, one chain
frame <- data.frame(x1 = x[, 1L], x2 = x[, 2L], time = time, status = status)
resetKey()
formulaFit <- collect(dbarts::dbarts(
  survival::Surv(time, status) ~ x1 + x2,
  frame,
  frame[1:4, ],
  family = "hazard",
  n.trees = 5L,
  control = dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    n.samples = 10L,
    keepTrainingFits = FALSE
  )
))
formulaWarnings <- formulaFit$warnings
expect_equal(length(formulaWarnings), 1L)
expect_true(grepl(
  paste0(
    " and ",
    4L * length(formulaFit$value$model@hazard.periods),
    " test rows; at 1 chain keeping 10 draws a chain of the test fits it ",
    "needs about .*; coarsen the grid with hazard\\(breaks = \\)\\. This"
  ),
  conditionMessage(formulaWarnings[[1L]])
))

# no warning where the machine's memory cannot be read, nor below it
for (memory in list(NA_real_, 1e15)) {
  options(dbarts.physicalMemory = memory)
  resetKey()
  expect_equal(length(collect(fitHazard())$warnings), 0L)
  expect_null(onceState[[memoryKey]])
}

# ---- $setData warns from the sampler's own projection ----
form <- survival::Surv(time, status) ~ x1 + x2
newFrame <- frame[1:30, ]
newTest <- frame[1:3, c("x1", "x2")]
# one warning a session whichever door gives it: a sampler created over its
# memory warns, and its $setData then does not
options(dbarts.physicalMemory = 2^18)
resetKey()
created <- collect(dbarts::dbarts(
  form,
  frame,
  family = "hazard",
  n.trees = 5L,
  control = dbartsControl(n.chains = 2L, n.threads = 1L, n.samples = 10L)
))
expect_equal(length(created$warnings), 1L)
sampler <- created$value
expect_equal(
  length(collect(sampler$copy()$setData(dbartsData(form, newFrame)))$warnings),
  0L
)
# with the key unspent, $setData warns, counting its test subjects at every
# period, and names only what an existing sampler can do
resetKey()
swapped <- sampler$copy()
swapWarnings <- collect(swapped$setData(dbartsData(
  form,
  newFrame,
  newTest
)))$warnings
expect_equal(length(swapWarnings), 1L)
swapRows <- nrow(dbarts:::dataPredictors(swapped$data))
swapTestRows <- 3L * length(sampler$model@hazard.periods)
expect_equal(nrow(swapped$data@x.test), swapTestRows)
expect_equal(
  vapply(swapWarnings, conditionMessage, ""),
  paste0(
    "$setData: the hazard fit expands to ",
    swapRows,
    " person-period rows and ",
    swapTestRows,
    " test rows on the sampler's periods; at 2 chains keeping 10 ",
    "draws a chain of the training fits it needs about ",
    dbarts:::formatBytes(hazardFitBytes(
      swapRows,
      swapTestRows,
      2L,
      hazardRunSettings(sampler$control, 5L)
    )),
    " at its peak, and this machine has 0.25 MB; hand over fewer ",
    "subjects, set keepTrainingFits = FALSE, or make a new sampler with ",
    "hazard(breaks = ) or fewer chains. This warning does not stop the fit ",
    "and is shown once per session"
  )
)
# what it names can be done there: keepTrainingFits is taken, the chain count
# is not
expect_silent(swapped$copy()$setControl(dbartsControl(
  n.chains = 2L,
  n.threads = 1L,
  n.samples = 10L,
  keepTrainingFits = FALSE
)))
expect_error(
  swapped$copy()$setControl(dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    n.samples = 10L
  )),
  "n.chains"
)
# the data are taken
expect_equal(
  swapRows,
  sum(
    findInterval(
      newFrame$time,
      sampler$model@hazard.periods,
      left.open = TRUE
    ) +
      1L
  )
)

# ---- max.rows is gone, refused as any unknown hazard() argument is ----
unknown <- function(expr) tryCatch(expr, error = conditionMessage)
expect_true(startsWith(
  unknown(dbartsFamilies$hazard(max.rows = 1e7)),
  "unused argument"
))
expect_true(startsWith(
  unknown(dbartsFamilies$hazard(cap = 1e7)),
  "unused argument"
))
# inside a fitting function's 'family', where hazard() resolves by bare name
expect_identical(
  unknown(dbarts::bart(
    x,
    cbind(time, status),
    family = hazard(max.rows = 10),
    verbose = FALSE
  )),
  "unused argument (max.rows = 10)"
)
expect_identical(
  unknown(dbarts::bart(
    x,
    cbind(time, status),
    family = hazard(cap = 10),
    verbose = FALSE
  )),
  "unused argument (cap = 10)"
)
expect_identical(names(dbartsFamilies$hazard()@settings), "breaks")

# ---- a cgroup limit on the process, read from a fake tree ----
cgroupLimit <- dbarts:::cgroupMemoryLimit
makeTree <- function(proc, files) {
  root <- tempfile("cgroup")
  dir.create(file.path(root, "proc/self"), recursive = TRUE)
  writeLines(proc, file.path(root, "proc/self/cgroup"))
  for (name in names(files)) {
    path <- file.path(root, "sys/fs/cgroup", name)
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    writeLines(files[[name]], path)
  }
  root
}
# no tree, and a tree with no limit files
options(dbarts.cgroupRoot = emptyRoot)
expect_true(is.na(cgroupLimit()))
options(dbarts.cgroupRoot = makeTree("0::/a/b", list()))
expect_true(is.na(cgroupLimit()))
# reading missing limit files leaves no connection open
openConnections <- function() nrow(showConnections(all = TRUE))
before <- openConnections()
for (i in 1:20) {
  cgroupLimit()
}
options(dbarts.cgroupRoot = emptyRoot)
for (i in 1:20) {
  cgroupLimit()
}
expect_identical(openConnections(), before)
# version 2: the smallest of the process's cgroup and its parents; "max" is none
options(
  dbarts.cgroupRoot = makeTree(
    "0::/a/b",
    list(
      "a/memory.max" = "4194304",
      "a/b/memory.max" = "max",
      "memory.max" = "8388608"
    )
  )
)
expect_equal(cgroupLimit(), 4194304)
options(
  dbarts.cgroupRoot = makeTree(
    "0::/a/b",
    list("a/memory.max" = "4194304", "a/b/memory.max" = "1048576")
  )
)
expect_equal(cgroupLimit(), 1048576)
options(dbarts.cgroupRoot = makeTree("0::/a", list("a/memory.max" = "max")))
expect_true(is.na(cgroupLimit()))
# a container's namespace shows its own cgroup at the mount's top
options(
  dbarts.cgroupRoot = makeTree("0::/", list("memory.max" = "2097152"))
)
expect_equal(cgroupLimit(), 2097152)
# version 1: the memory controller's cgroup; an unlimited figure is none
options(
  dbarts.cgroupRoot = makeTree(
    c("12:cpu,cpuacct:/x", "4:memory:/x/y"),
    list(
      "memory/x/y/memory.limit_in_bytes" = "3145728",
      "memory/memory.limit_in_bytes" = "9223372036854771712",
      "cpu/x/memory.limit_in_bytes" = "1"
    )
  )
)
expect_equal(cgroupLimit(), 3145728)
options(
  dbarts.cgroupRoot = makeTree(
    "4:memory:/x",
    list("memory/x/memory.limit_in_bytes" = "9223372036854771712")
  )
)
expect_true(is.na(cgroupLimit()))

# the message names the process where the limit is the smaller figure, and
# the machine where it is not
options(dbarts.cgroupRoot = makeTree("0::/a", list("a/memory.max" = "262144")))
options(dbarts.physicalMemory = 2^30)
resetKey()
limited <- collect(fitHazard())$warnings
expect_equal(length(limited), 1L)
expect_true(grepl(
  "at its peak, and this process may use 0.25 MB; ",
  conditionMessage(limited[[1L]]),
  fixed = TRUE
))
# a limit above the installed memory is not the smaller figure
options(
  dbarts.cgroupRoot = makeTree("0::/a", list("a/memory.max" = "1073741824")),
  dbarts.physicalMemory = 2^18
)
resetKey()
above <- collect(fitHazard())$warnings
expect_equal(length(above), 1L)
expect_true(grepl(
  "at its peak, and this machine has 0.25 MB; ",
  conditionMessage(above[[1L]]),
  fixed = TRUE
))
# installed memory that cannot be read leaves the limit as the figure
options(
  dbarts.cgroupRoot = makeTree("0::/a", list("a/memory.max" = "262144")),
  dbarts.physicalMemory = NA_real_
)
resetKey()
unreadable <- collect(fitHazard())$warnings
expect_equal(length(unreadable), 1L)
expect_true(grepl(
  "at its peak, and this process may use 0.25 MB; ",
  conditionMessage(unreadable[[1L]]),
  fixed = TRUE
))
options(dbarts.physicalMemory = 2^18)
# no limit file: the machine's figure
options(dbarts.cgroupRoot = emptyRoot)
resetKey()
expect_true(grepl(
  "this machine has 0.25 MB; ",
  conditionMessage(collect(fitHazard())$warnings[[1L]]),
  fixed = TRUE
))

# a figure prints as a user states it, to three digits and never short of a
# whole number: megabytes below two gigabytes, gigabytes above
formatBytes <- dbarts:::formatBytes
expect_equal(formatBytes(2^18), "0.25 MB")
expect_equal(formatBytes(512 * 2^20), "512 MB")
expect_equal(formatBytes(1536 * 2^20), "1536 MB")
expect_equal(formatBytes(2 * 2^30), "2 GB")
expect_equal(formatBytes(24 * 2^30), "24 GB")
expect_equal(formatBytes(15.5 * 2^30), "15.5 GB")
expect_equal(formatBytes(1000 * 2^20 + 2^19), "1000 MB")
expect_equal(formatBytes(1234567890), "1177 MB")
expect_equal(formatBytes(7.123456 * 2^30), "7.12 GB")
expect_equal(formatBytes(1024 * 2^30), "1024 GB")

# both figures of the message, the projection and a limit of 512m
options(
  dbarts.cgroupRoot = makeTree(
    "0::/a",
    list("a/memory.max" = as.character(512 * 2^20))
  ),
  dbarts.physicalMemory = 24 * 2^30
)
resetKey()
bigRun <- hazardRunSettings(
  dbartsControl(n.chains = 2L, n.threads = 1L, n.samples = 10L),
  5L
)
bigRows <- 6e6
bigMessage <- conditionMessage(collect(
  dbarts:::warnHazardMemory(bigRows, 0L, 2L, bigRun)
)$warnings[[1L]])
expect_true(grepl(
  paste0(
    "it needs about ",
    formatBytes(hazardFitBytes(bigRows, 0L, 2L, bigRun)),
    " at its peak, and this process may use 512 MB; "
  ),
  bigMessage,
  fixed = TRUE
))
expect_true(grepl("it needs about [0-9.]+ (MB|GB) at", bigMessage))

options(oldOptions)
resetKey()
