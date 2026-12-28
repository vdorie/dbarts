## ------------------------------------------------------- the count list's own

# A full study on the count list: every candidate and the default on the same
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
#   cut         what is left out for the cost, in this order: "real", the real
#               sets' training rows to 5,000, then "motor", its own to 5,000
#   yardsticks  whether the familiar models run beside it, once a release
countProtocol <- function(
  candidates,
  hours,
  would,
  page,
  among = FALSE,
  cut = character(),
  yardsticks = FALSE
) {
  outcomes <- c("better", "worse", "mixed", "none")
  outcomes <- c(outcomes, if (length(candidates) > 1L) "several")
  if (!setequal(names(would), outcomes)) {
    stop("`would` says what follows from each of: ", toString(outcomes))
  }
  if (!list(cut) %in% list(character(), "real", c("real", "motor"))) {
    stop("a study cuts the real sets' rows first, then those of motor")
  }
  wrong <- vapply(
    candidates,
    function(a) {
      is.null(arms[[a]]) || !"counts" %in% arms[[a]]$kinds || arms[[a]]$long
    },
    NA
  )
  familiar <- c("rate", "linear", "additive")
  wrong <- wrong | candidates %in% c("default", familiar)
  if (length(candidates) == 0L || any(wrong)) {
    stop("no candidates for the count list: ", toString(candidates[wrong]))
  }
  names <- c("default", candidates, if (yardsticks) familiar)
  settings <- countSettings(cut)
  planned <- lapply(names, function(a) settings)
  names(planned) <- names
  list(
    list = countList,
    arms = planned,
    candidates = candidates,
    among = among,
    hours = hours,
    would = would,
    page = page,
    cut = cut
  )
}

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
