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
