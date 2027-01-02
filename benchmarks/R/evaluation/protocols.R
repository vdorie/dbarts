## -------------------------------------------- the lists for choosing a version

# The two lists on which versions of a model are compared with the default, on one
# runner. Of each:
#   name, called  in the log and the protocols; in a message
#   kind, sizes   of its problems; its sizes in the runner
#   problems, simulated, real  its problems, and the names of a study's settings,
#                 the last two of what the study cuts
#   cuts          what a study may cut for its cost, in the order it must
#   yardsticks    shown and never compared
#   without       by yardstick, the problems it is not run on: the truth is not
#                 known of a real set, and the additive model of noise takes 35
#                 minutes a split on the superconductors' 81 predictors
#   standIn       the arm whose scores a failed fit gets
#   report, timing  what is printed of a study, and of one fit of each setting
accuracyLists <- list(
  counts = list(
    name = countList,
    called = "the count list",
    kind = "counts",
    sizes = countSizes,
    problems = function() countProblems,
    simulated = function(cut = character()) simulatedSettings(cut),
    real = function(cut = character()) realSettings(cut),
    cuts = c("real", "motor"),
    yardsticks = c("rate", "linear", "additive"),
    standIn = "rate",
    report = function(...) countsReport(...),
    timing = function(results) timingOfCounts(results)
  ),
  noise = list(
    name = noiseList,
    called = "the noise list",
    kind = "noise",
    sizes = noiseSizes,
    problems = function() noiseProblems,
    simulated = function(cut = character()) simulatedNoise(cut),
    real = function(cut = character()) realNoise(cut),
    cuts = c("real", "both-5000"),
    yardsticks = c("oneNormal", "constantNoise", "additiveNoise", "truth"),
    without = list(
      truth = realNoiseNames(),
      additiveNoise = grep("-46961$", realNoiseNames(), value = TRUE)
    ),
    standIn = "oneNormal",
    report = function(...) noiseReport(...),
    timing = function(results) timingOfNoise(results)
  )
)

# The list that a size or a protocol is of, NULL for none.
listOf <- function(size) {
  Find(function(l) size %in% l$sizes, accuracyLists)
}
listOfProtocol <- function(protocol) {
  Find(function(l) identical(l$name, protocol$list), accuracyLists)
}

# The problems of both by name; none has the name of another.
listedProblems <- function() {
  do.call(c, unname(lapply(accuracyLists, function(l) l$problems())))
}

# A full study on a list, `of`: every candidate and the default on the same
# data sets of the same settings. Its entry in `protocols` is written with this
# function and is committed, with its page, before its first fit. What is
# compared in a pair is fixed by the list; the entry names only the pairs.
#
#   candidates  the arms set against the default, each named before a result of
#               the study is seen
#   among       whether the study also chooses among the candidates, which then
#               are compared with each other as well
#   hours       the core-hours expected, from a run of the size `timing`
#   would       what would be recommended if a candidate did `better`, `worse`,
#               better in some settings and worse in others (`mixed`), or no
#               difference is detected (`none`); of `several` that did better,
#               which
#   page        its document, by its path in the repository
#   cut         what is left out for the cost, in the list's order. Of counts:
#               "real", the real sets' training rows to 5,000, then "motor", its own
#               to 5,000. Of noise: "real", those of its real sets to 2,500, then
#               "both-5000", its own to 2,500
#   yardsticks  whether the familiar models run beside it, once a release
countProtocol <- function(
  candidates,
  hours,
  would,
  page,
  among = FALSE,
  cut = character(),
  yardsticks = FALSE,
  of = "counts"
) {
  of <- accuracyLists[[of]]
  outcomes <- c("better", "worse", "mixed", "none")
  outcomes <- c(outcomes, if (length(candidates) > 1L) "several")
  if (!setequal(names(would), outcomes)) {
    stop("`would` says what follows from each of: ", toString(outcomes))
  }
  if (!identical(cut, of$cuts[seq_along(cut)])) {
    stop("a study cuts the real sets' rows first, then those of ", of$cuts[2L])
  }
  wrong <- vapply(
    candidates,
    function(a) {
      is.null(arms[[a]]) || !of$kind %in% arms[[a]]$kinds || arms[[a]]$long
    },
    NA
  )
  familiar <- of$yardsticks
  wrong <- wrong | candidates %in% c("default", familiar)
  if (length(candidates) == 0L || any(wrong)) {
    stop("no candidates for ", of$called, ": ", toString(candidates[wrong]))
  }
  names <- c("default", candidates, if (yardsticks) familiar)
  planned <- lapply(names, function(a) {
    setdiff(c(of$simulated(cut), of$real(cut)), of$without[[a]])
  })
  names(planned) <- names
  list(
    list = of$name,
    arms = planned,
    candidates = candidates,
    among = among,
    hours = hours,
    would = would,
    page = page,
    cut = cut
  )
}

noiseProtocol <- function(...) countProtocol(..., of = "noise")

isCountProtocol <- function(protocol) identical(protocol$list, countList)

# The pairs a study compares, all of them held together: each candidate with the
# default and, where it also chooses among them, with each other.
countPairs <- function(candidates, among = FALSE) {
  pairs <- data.frame(arm = candidates, against = "default")
  if (among && length(candidates) > 1L) {
    two <- utils::combn(candidates, 2L)
    pairs <- rbind(pairs, data.frame(arm = two[1L, ], against = two[2L, ]))
  }
  pairs
}

## --------------------------------------------------------- the questions

# The protocols of the full size: for each question, the arms and the problems
# each runs on, fixed before its first run. run.R runs nothing at the full size
# that is not here, and compares nothing until all of it is there.
#
#   arms   one line an arm: its problems, "real" standing for every listed real
#          set. All arms on the real sets are run by one command.
#   main   the arm whose difference from its reference is the main comparison:
#          the two that an extension is decided by and gives more data sets, in
#          the order of the arm's problems
#   fixed  the problems that are never extended
#   key    by kind of outcome, the readings of the main comparison whose p
#          values are adjusted together, one line a problem
#   rows   the problems that differ in their training rows alone, from the fewest
#          to the most, one line a plot. The real sets have two of their own.
protocols <- list(
  `n-trees` = local({
    contest <- c("acic1k", "acic")
    yesno <- c("acicYesNo30", "acicYesNo05")
    hahn <- c("hahn250", "hahn500")
    index <- c("index500", "index1k", "index10k", "index100k")
    trig <- c("trig500", "trig1k", "trig10k", "trig100k")
    friedmans <- c("friedman", "friedmanLow", "friedman100")
    larger <- c("friedman10k", "friedman100k")
    local <- c("local10k", "local100k")
    curve <- c("acic1k", "acicYesNo30", "hahn500", index, trig, friedmans)
    every <- c(
      contest,
      yesno,
      "ihdpGrouped",
      hahn,
      index,
      trig,
      friedmans,
      larger,
      local
    )
    list(
      arms = list(
        default = c(every, "real"),
        trees200 = c(every, "real"),
        trees50 = c(curve, "real"),
        trees100 = c(curve, "real"),
        chains10 = c(index, trig, friedmans, "real"),
        chains25 = c("acic1k", "acicYesNo30", "hahn500"),
        trees10 = friedmans,
        trees20 = friedmans,
        trees500 = friedmans,
        default.long = longProblems,
        trees200.long = longProblems
      ),
      main = "trees200",
      fixed = c("index100k", "trig100k", "friedman100k", "local100k"),
      key = list(
        continuous = list(
          acic1k = c("ate.error", "ate.cover", "ite.rmse", "ite.cover"),
          acic = c("ate.error", "ate.cover", "ite.rmse", "ite.cover")
        ),
        yesno = list(
          acicYesNo30 = c(
            "ate.error",
            "ate.cover",
            "ite.rmse",
            "ite.cover",
            "cover"
          ),
          acicYesNo05 = c(
            "ate.error",
            "ate.cover",
            "ite.rmse",
            "ite.cover",
            "cover"
          )
        )
      ),
      rows = list(
        index = index,
        trig = trig,
        friedman = c("friedman", larger),
        local = local,
        contest = contest
      )
    )
  }),
  # the default prior of a variance forest: six spreads by four centers, today's the
  # default, and three values of k under two of them
  `noise-prior` = local({
    study <- noiseProtocol(
      names(noisePriorArms),
      hours = 86,
      would = c(
        better = "named as better on a mean and worse nowhere, with its numbers",
        worse = "by how much and where",
        mixed = "both amounts side by side and where each arises",
        none = "that none was detected, with what the intervals still allow",
        several = "all of them, in the order of the grid, without a ranking"
      ),
      page = "docs/plans/noise-prior-study.md",
      yardsticks = TRUE
    )
    # shown beside the versions and never compared with them
    study$arms$`default-from-sdy` <- study$arms$default
    study
  })
)

protocolOf <- function(question) {
  p <- protocols[[question]]
  if (is.null(p)) {
    stop(
      "the full size needs a protocol, and protocols.R has none for '",
      question,
      "'"
    )
  }
  p
}

mainPair <- function(protocol) c(arms[[protocol$main]]$against, protocol$main)
