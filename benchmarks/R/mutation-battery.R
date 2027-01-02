#!/usr/bin/env Rscript

# Repeatable package-scale mutation harness (docs/plans/release-candidate-
# review.md wave 3). Seeded from the July poison sweep (docs/plans/
# gate-blindspot-audit.md "## Status", POISON SWEEP table) and its follow-up
# gates (docs/plans/gate-hardening-1.0.md), extended to R/ and to the
# reader of a saved state. Every site
# below was RE-DERIVED against the current tree by symbol, not copied from
# the July file:line anchors, which are months stale.
#
# NEVER touches the working tree: each mutation is applied to a fresh
# `git archive HEAD` copy, built with a --preclean install into one lib
# shared across the run, verified fresh (tools/check-build-freshness.R, the
# wave-0 stale-install guard), run against its designated killer(s), then
# discarded. KILL_EXPECTED entries must be caught by at least one killer;
# SURVIVE_DOCUMENTED entries must be caught by none (they document a real,
# currently-untested gap rather than assert one that doesn't exist).
#
# Modes:
#   list                    print the inventory
#   verify-anchors          resolve every anchor against the CURRENT tree,
#                           no build - the cheap drift guard
#   run all|id[,id...]      apply, build, and gate the selected entries
#     --keep-going          keep processing entries after one comes back
#                           wrong or errors, instead of stopping there
#
# Scratch build dirs default to tempdir(); override with the
# MUTATION_BATTERY_SCRATCH_DIR env var. MUTATION_BATTERY_KILLER_LOGS names a
# directory that gets each killer's whole output, <id>-killer<k>.log; the run's
# own log keeps the last 15 lines. Equivalence killers scope to one
# scenario via EQUIVALENCE_SCENARIOS so a mutation run stays minutes, not the
# full battery of scenarios equivalence.R carries.

`%||%` <- function(a, b) if (is.null(a)) b else a

scriptDir <- dirname(sub(
  "--file=",
  "",
  grep("--file=", commandArgs(), value = TRUE)
))
repoRoot <- normalizePath(file.path(scriptDir, "..", ".."))
# kEquiv's compare stays statistical (no --bitwise): the battery installs the
# shipped build, which owes the reference-build baselines only the
# statistical match, and its equivalence killers catch a posterior shift.
equivBaseline <- "benchmarks/baselines/equivalence-18a92b39.rds"

## ---- mutation-list constructors -------------------------------------------

# `text` serves both as the drift-detection anchor and the exact span
# replaced by `mutant`; keeping them the same string is what makes
# verify-anchors a faithful preflight for run's own substitution.
mk <- function(id, file, text, mutant, class, killers, note) {
  list(
    id = id,
    file = file,
    anchor = text,
    original = text,
    mutant = mutant,
    class = class,
    killers = killers,
    note = note
  )
}
kScript <- function(path, args = character(0), env = NULL) {
  list(list(argv = c("Rscript", path, args), cwd = ".", env = env))
}
kEquiv <- function(scenario) {
  list(list(
    argv = c("Rscript", "benchmarks/R/equivalence.R", "compare", equivBaseline),
    cwd = ".",
    env = paste0("EQUIVALENCE_SCENARIOS=", scenario)
  ))
}
kCpp <- function() {
  list(list(
    argv = c("sh", "-c", "export MAKEFLAGS=-j4; make && ./test_bartcore"),
    cwd = "tests/cpp"
  ))
}
# One tests/cpp suite, built at MUTATION_BATTERY_JOBS jobs (4 by default).
kCppSuite <- function(suite) {
  list(list(
    argv = c(
      "sh",
      "-c",
      paste0(
        "export MAKEFLAGS=-j${MUTATION_BATTERY_JOBS:-4}; ",
        "make && ./test_bartcore ",
        suite
      )
    ),
    cwd = "tests/cpp"
  ))
}
kTinytest <- function(testFile) {
  expr <- sprintf(
    'suppressPackageStartupMessages(library(dbarts));res<-tinytest::run_test_file("%s",verbose=0);q(status=if(length(res)>0 && all(as.logical(res))) 0L else 1L)',
    testFile
  )
  list(list(argv = c("Rscript", "-e", expr), cwd = "."))
}

## ---- the mutation list -----------------------------------------------------
## KILL_EXPECTED entries m01-m15 are the poisons of the July sweep whose code
## is still here (m16 went with the leaf it was in; every other site below was
## re-derived by symbol and still encodes the same semantic breakage, though
## several moved file or function under refactors - e.g. the BCF glue left
## chain.hpp for the new combiner.hpp). m17-m20 extend the battery to R/.
## m21 and m23 are the reader of a saved state. m24-m25 are the perturb kernel's
## two poisons and m26-m27 the rule_gibbs kernel's.

mutations <- list(
  mk(
    "m01",
    "src/bartcore/model.hpp",
    "return growthAtDepth(tree.depthOf(nodeIndex));",
    "return growthAtDepth(tree.depthOf(nodeIndex) + 1);",
    "KILL_EXPECTED",
    kScript("benchmarks/R/bd-balance.R"),
    "poison 1: CGM growth probability off-by-one on depth (was model.hpp:1398)"
  ),

  mk(
    "m02",
    "src/bartcore/moves.hpp",
    paste0(
      "    Node oldNode = tree.at(nodeToChange);\n",
      "    tree.orphanChildren(nodeToChange);\n",
      "\n",
      "    // the scores and the count run with the children orphaned, since the\n",
      "    // bound needs the merged leaf's score; a throw before the decision, an\n",
      "    // allocation failure, a cancel or a count's, reattaches them, as a\n",
      "    // rejection does, before it goes on\n",
      "    bool accept = false;\n",
      "    [[maybe_unused]] double logNormalizer = 0.0;\n",
      "    double priorRatio = 1.0, transitionRatio = 1.0;\n",
      "    double oldLogLikelihood = 0.0, newLogLikelihood = 0.0;\n",
      "#ifdef BARTCORE_MOVE_CENSUS\n",
      "    census::NormalizerRecord record;\n",
      "#endif\n",
      "    try {\n",
      "      const index_t* newRows = nullptr;\n",
      "      if constexpr (!scoresFromSums<L>) newRows = rows.split(ctx.data, tree);\n",
      "      BranchScore newScore = logLikelihoodForBranch(\n",
      "        ctx, leaf, tree, nodeToChange, newRows, y, sigma);\n",
      "      double transitionProbabilityOfBirthStepReverse =\n",
      "        probabilityOfBirthStep(ctx, tree, true);\n",
      "      double reverseTransitionProbabilityOfSelectingNodeForBirth =\n",
      "        probabilityOfSelectingNodeForBirth(ctx, tree);"
    ),
    paste0(
      "    Node oldNode = tree.at(nodeToChange);\n",
      "    double reverseTransitionProbabilityOfSelectingNodeForBirth =\n",
      "      probabilityOfSelectingNodeForBirth(ctx, tree);\n",
      "    tree.orphanChildren(nodeToChange);\n",
      "\n",
      "    bool accept = false;\n",
      "    [[maybe_unused]] double logNormalizer = 0.0;\n",
      "    double priorRatio = 1.0, transitionRatio = 1.0;\n",
      "    double oldLogLikelihood = 0.0, newLogLikelihood = 0.0;\n",
      "#ifdef BARTCORE_MOVE_CENSUS\n",
      "    census::NormalizerRecord record;\n",
      "#endif\n",
      "    try {\n",
      "      const index_t* newRows = nullptr;\n",
      "      if constexpr (!scoresFromSums<L>) newRows = rows.split(ctx.data, tree);\n",
      "      BranchScore newScore = logLikelihoodForBranch(\n",
      "        ctx, leaf, tree, nodeToChange, newRows, y, sigma);\n",
      "      double transitionProbabilityOfBirthStepReverse =\n",
      "        probabilityOfBirthStep(ctx, tree, true);"
    ),
    "KILL_EXPECTED",
    kScript("benchmarks/R/bd-balance.R"),
    "poison 2: death's reverse node-selection count moved onto the pre-death tree (was moves.hpp ~245); gate-hardening-1.0 sub-item 5 added bd-balance.R for exactly this"
  ),

  mk(
    "m03",
    "src/bartcore/moves.hpp",
    paste0(
      "  } else if (!newIsCategorical) {\n",
      "    logProposalCorrection = std::log(forwardValid) - std::log(forwardInterval);\n",
      "  } else if (!oldIsCategorical) {"
    ),
    paste0(
      "  } else if (!newIsCategorical) {\n",
      "    logProposalCorrection = 0.0;\n",
      "  } else if (!oldIsCategorical) {"
    ),
    "KILL_EXPECTED",
    kScript("benchmarks/R/change-balance.R"),
    paste0(
      "poison 3: change move's forward (new-side) proposal correction ",
      "dropped (was moves.hpp ~459); MIXED arm only visits this single-",
      "sided branch, not the both-ordinal one MAIN/CONTROL use - full mode ",
      "(quick's MCse leaves |z| 3.6, under threshold)"
    )
  ),

  mk(
    "m04",
    "src/bartcore/moves.hpp",
    paste0(
      "  if (!newIsCategorical && !oldIsCategorical) {\n",
      "    logProposalCorrection =\n",
      "      std::log(reverseInterval) - std::log(forwardInterval) +\n",
      "      std::log(forwardValid) - std::log(reverseValid);"
    ),
    paste0(
      "  if (!newIsCategorical && !oldIsCategorical) {\n",
      "    logProposalCorrection =\n",
      "      std::log(forwardValid) - std::log(forwardInterval);"
    ),
    "KILL_EXPECTED",
    kScript("benchmarks/R/change-balance.R", "quick"),
    "poison 4: change move's reverse (old-side) proposal correction dropped (was moves.hpp ~474)"
  ),

  mk(
    "m05",
    "src/bartcore/moves.hpp",
    paste0(
      "    swapIsSensible = ruleIsValid(ctx, tree, parent, childRule.variableIndex);\n",
      "    if (childRule.variableIndex != parentRule.variableIndex && swapIsSensible)\n",
      "      swapIsSensible = ruleIsValid(ctx, tree, parent, parentRule.variableIndex);\n",
      "    // interaction is a WHOLE-subtree, all-variables property the per-variable\n",
      "    // ruleIsValid checks above cannot see (the swap sibling-strand break): a\n",
      "    // swap that lifts x2 above x3 co-occurs a forbidden pair with neither\n",
      "    // swapped variable equal to x3. Score it the -1.0 no-op (pi(T') = 0).\n",
      "    if (swapIsSensible) swapIsSensible = tree.interactionSubtreeIsValid(parent);"
    ),
    "    swapIsSensible = true;",
    "KILL_EXPECTED",
    kCpp(),
    "poison 5: swap move's descendant-validity walk skipped outright (was moves.hpp ~634; July's cpp arm caught this as a crash)"
  ),

  mk(
    "m06",
    "src/bartcore/model.hpp",
    "    double posteriorDegreesOfFreedom = degreesOfFreedom + rowCount;",
    "    double posteriorDegreesOfFreedom =\n      degreesOfFreedom + static_cast<double>(numObservations);",
    "KILL_EXPECTED",
    kEquiv("zeroweights"),
    "poison 6: sigma posterior df counts zero-weight rows too (was model.hpp:1756)"
  ),

  mk(
    "m07",
    "src/bartcore/model.hpp",
    paste0(
      "    double sumOfSquaredResiduals = weights == nullptr\n",
      "      ? misc_computeSumOfSquaredResiduals(y, numObservations, totalFits)\n",
      "      : misc_computeWeightedSumOfSquaredResiduals(y, numObservations, weights,\n",
      "                                                  totalFits);"
    ),
    "    double sumOfSquaredResiduals =\n      misc_computeSumOfSquaredResiduals(y, numObservations, totalFits);",
    "KILL_EXPECTED",
    kEquiv("weighted"),
    "poison 7: sigma posterior SSR drops the per-row weight (was model.hpp:1751)"
  ),

  mk(
    "m08",
    "src/bartcore/model.hpp",
    "    double shape = 0.5 * (totalNumLeaves + degreesOfFreedom);",
    "    double shape = 0.5 * (totalNumLeaves + 2.0 * degreesOfFreedom - 1.0);",
    "KILL_EXPECTED",
    kEquiv("chik2"),
    "poison 8: chi-k hyperprior shape mislabeled (was model.hpp:1729); gate-hardening-1.0 added the chik2 scenario and its disjoint-seed-range channel for exactly this"
  ),

  mk(
    "m09",
    "src/bartcore/model.hpp",
    "    double rate = 0.5 * sumSquaredParams / (leafScale * leafScale);",
    "    double rate = 0.5 * sumSquaredParams;",
    "KILL_EXPECTED",
    kEquiv("chik"),
    "poison 9: chi-k hyperprior rate drops the /leafScale^2 term (was model.hpp:1731)"
  ),

  mk(
    "m10",
    "src/bartcore/model.hpp",
    "        drawLogGamma(rng, kappa + static_cast<double>(counts[j])) -",
    "        drawLogGamma(rng, kappa + static_cast<double>(counts[j]) + 1.0) -",
    "KILL_EXPECTED",
    kEquiv("dart"),
    "poison 10: the gamma shape of each of DART's split weights adds a spurious +1 to the split count"
  ),

  mk(
    "m11",
    "src/bartcore/model.hpp",
    "    omega_[i] = omega;\n    if (!precisions_.empty()) precisions_[i] = omega;",
    "    omega_[i] = omega * omega;\n    if (!precisions_.empty()) precisions_[i] = omega;",
    "KILL_EXPECTED",
    kEquiv("logistic"),
    "poison 11: logistic response reports omega^2 as its working weight, though the working response itself still divides by the true omega (was model.hpp:2180)"
  ),

  # m12 retired, id left unassigned rather than reused: it targeted the
  # grouped-intercept precision accumulation in GroupedResponse, which is
  # deleted. No surviving site carries the same defect.

  mk(
    "m13",
    "src/bartcore/combiner.hpp",
    "    double priorPrecision = 1.0 / glue_.prior[f].variance;",
    "    double priorPrecision = 0.0;",
    "KILL_EXPECTED",
    kScript("benchmarks/R/bcf-exact-weak.R"),
    "poison 13: the amplitude full conditional drops its prior precision (was chain.hpp:2049, then combiner.hpp's two-scalar a-glue draw; retargeted to drawForestAmplitude's prior seed when that specialized path was deleted, which is the same defect at every forest rather than at a alone); gate-hardening-1.0 sub-item 1 added bcf-exact-weak.R for exactly this"
  ),

  mk(
    "m14",
    "src/bartcore/combiner.hpp",
    "          crossproduct[j * q + k] += wi * row[j] * row[k] * invSigmaSq;",
    "          crossproduct[j * q + k] += wi * row[j] * invSigmaSq;",
    "KILL_EXPECTED",
    kScript("benchmarks/R/bcf-exact.R", "quick"),
    "poison 14: the amplitude precision accumulates w*x instead of w*x^2 (was chain.hpp:2022, then combiner.hpp's two-scalar a-glue draw; retargeted to drawForestAmplitude's crossproduct when that specialized path was deleted)"
  ),

  mk(
    "m15",
    "src/bartcore/model.hpp",
    "    if (scoresZero(crossproduct, rho0)) return 0.0;\n    const double ridge = ridgeOf(k, residualVariance);",
    "    if (scoresZero(crossproduct, rho0)) return 0.0;\n    const double ridge = ridgeOf(k, 1.0);",
    "KILL_EXPECTED",
    kScript("benchmarks/R/linear-exact.R"),
    "poison 15: linear leaf's branch marginal (score side only) drops sigma^2 from the ridge (was model.hpp:304, then anchored on the zero-weight guard until the leaf gained its Cholesky switch); gate-hardening-1.0 sub-item 4 added linear-exact.R for exactly this"
  ),

  mk(
    "m17",
    "R/validateComposition.R",
    "  agrees <- is.null(reference) ||\n    (length(value) == length(reference) &&\n      identical(names(value), names(reference)))",
    "  agrees <- is.null(reference) ||\n    length(value) == length(reference)",
    "KILL_EXPECTED",
    kTinytest("inst/tinytest/test-validate-composition.R"),
    "R/: compositionFunctionals stops checking that a renamed functional is still the ranked one, only its length"
  ),

  mk(
    "m18",
    "R/validateComposition.R",
    "  whole <- is.numeric(x) && length(x) == 1L && is.finite(x) && x == round(x)\n  if (!whole || x < minimum) {",
    "  whole <- is.numeric(x) && length(x) == 1L && is.finite(x) && x == round(x)\n  if (!whole) {",
    "KILL_EXPECTED",
    kTinytest("inst/tinytest/test-validate-composition.R"),
    "R/: compositionCount stops enforcing its per-argument minimum (n.replications >= 2, n.thin >= 1, n.burn >= 0)"
  ),

  # m19 retired, id left unassigned rather than reused: it targeted
  # rejectUnknownDotsArgs, which refused a typo'd or retired bart2/
  # rbart_vi argument name by checking it against the family's known
  # formals. Both that function and bart2/rbart_vi's own '...' formal are
  # gone; an unrecognized name now hits R's own base "unused argument"
  # error, which is interpreter behavior, not source this harness can
  # plant a mutation in. No other site is checked by the same gate, so
  # there is nothing live to repoint m19 at.

  # m20 retired, id left unassigned rather than reused: it targeted
  # checkMissingPolicy, which refused new missing values on a data object
  # whose missing slot was "error". That mode and the code that read it are
  # gone (na.action = na.fail is the one way to refuse missing values), so
  # there is no live site to repoint m20 at.

  # m21 and m23 are the reader of a saved state. m22 retired, id left
  # unassigned rather than reused: it took the sign check off one count, and
  # every count a state holds is now judged by isCount, which m21 mutates.

  mk(
    "m21",
    "src/R_interface_bartcore.cpp",
    paste0(
      "  return Rf_isInteger(countExpr) && Rf_xlength(countExpr) == 1 &&\n",
      "         INTEGER(countExpr)[0] >= 0;"
    ),
    "  return Rf_isInteger(countExpr) && Rf_xlength(countExpr) == 1;",
    "KILL_EXPECTED",
    kTinytest("inst/tinytest/test-state-reader.R"),
    "state reader: a negative sample number, draw count or dart.updates.skipped is no longer refused and wraps to a huge size_t"
  ),

  mk(
    "m23",
    "src/R_interface_bartcore.cpp",
    "    if (!Rf_isReal(blockExpr) || Rf_xlength(blockExpr) != 1)\n",
    "    if (!Rf_isReal(blockExpr))\n",
    "KILL_EXPECTED",
    kTinytest("inst/tinytest/test-state-reader.R"),
    "state reader: a block of one number, as k, holding more is silently read as its first instead of refused"
  ),

  ## m24-m25 are the perturb kernel's two poisons: the whole Hastings term of a
  ## cut displacement is the window ratio, which fires only at the ends of the
  ## descendant-valid interval, so both defects are invisible in the middle of
  ## it and only the cut-distribution gate reads them.

  mk(
    "m24",
    "src/bartcore/moves.hpp",
    paste0(
      "  int32_t reverseCount = std::min(upper, target + width) -\n",
      "                         std::max(lower, target - width);\n",
      "  double logProposalCorrection =\n",
      "    std::log(static_cast<double>(forwardCount)) -\n",
      "    std::log(static_cast<double>(reverseCount));"
    ),
    "  double logProposalCorrection = 0.0;",
    "KILL_EXPECTED",
    kScript("benchmarks/R/perturb-balance.R"),
    "poison 24: perturb move's window proposal correction dropped; the uncorrected chain is reversible for pi(c)|W(c)| and the boundary cuts starve"
  ),

  mk(
    "m25",
    "src/bartcore/moves.hpp",
    "  int32_t forwardLow = std::max(lower, current - width);",
    "  int32_t forwardLow = current;",
    "KILL_EXPECTED",
    kScript("benchmarks/R/perturb-balance.R"),
    "poison 25: perturb move's window made one-sided (+w only), so every proposal is c -> c+1 and the cut is absorbed at the top of the interval"
  ),

  mk(
    "m26",
    "src/bartcore/moves.hpp",
    paste0(
      "          double below =\n",
      "            ctx.treePrior.growth(tree, data, leftChild).logComplement +\n",
      "            ctx.treePrior.growth(tree, data, leftChild + 1).logComplement;"
    ),
    "          double below = 0.0;",
    "KILL_EXPECTED",
    kScript("benchmarks/R/rule-gibbs-balance.R"),
    "poison 26: rule_gibbs neighborhood weights lose the two log(1 - growth(child)) terms, so a candidate that strands a grandchild is no longer favored"
  ),

  mk(
    "m27",
    "src/bartcore/moves.hpp",
    paste0(
      "      double logRulePrior = -std::log(data.cutIntervalMass(j, low, high)) -\n",
      "                            (doubled ? std::log(2.0) : 0.0);"
    ),
    "      double logRulePrior = (doubled ? -std::log(2.0) : 0.0);",
    "KILL_EXPECTED",
    kScript("benchmarks/R/rule-gibbs-balance.R"),
    "poison 27: rule_gibbs neighborhood weights lose the 1/|SI_v| rule factor, the low-cardinality bias change-balance.R's own gate repaired"
  )
)

## ---- third review: code changed since 7ad0bbea ----------------------------
## m28-m91 are one-token defects in what landed after the second review: the
## monotone engine, the multi-forest leaf-prior writer, the survival, hurdle,
## zero-trial, nbinom, t and ordinal families, predictor-mutation rollback,
## data ingestion, the bridge's validation, and the generics. Killers are the
## tinytest files, tests/cpp and quick exact gates that own each site.
## Of the thirteen that first survived the full tinytest suite, tests/cpp and
## the cheap quick gates, twelve (m38, m42, m59, m63, m67, m71, m74, m76, m78,
## m79, m84, m87) each have a killing test now and are KILL_EXPECTED; r3s stays
## for the next gap found. m80 (mapFactorColumnsToTrainingLevels coding a test
## factor against its own levels) is equivalent: every validateXTest path then
## builds a container that alignContainerFactorLevels re-codes by label, and
## the unseen-level refusal it would skip raises there with the same message.
## Ids left
## unassigned: m36 (monotoneMovePair flip) and m55 (aft setSurvivalStatus
## restoring logT_) are equivalent on every reachable path - a split on a
## constrained axis keeps its children in one component, where the ratio is
## symmetric, and setResponse overwrites logT_ right after the status
## install; m40 (redrawAfterBirth's pair floor) rides on drawPairUpper's
## inversion, which 8e7a3d19 rewrote.

kTests <- function(...) {
  do.call(
    c,
    lapply(c(...), function(f) kTinytest(file.path("inst/tinytest", f)))
  )
}
kGate <- function(name) kScript(file.path("benchmarks/R", name), "quick")
# a gate's arms of rows of large totals
kLarge <- function(name, arms = character(0)) {
  kScript(file.path("benchmarks/R", name), c("quick", "large", arms))
}
r3 <- function(id, file, text, mutant, killers, note) {
  mk(id, file, text, mutant, "KILL_EXPECTED", killers, note)
}
r3s <- function(id, file, text, mutant, killers, note) {
  mk(id, file, text, mutant, "SURVIVE_DOCUMENTED", killers, note)
}
kMonotone <- c(
  kTests("test-monotone.R"),
  kCpp(),
  kGate("monotone-reference.R")
)
mh <- "src/bartcore/model.hpp"

mutations <- c(
  mutations,
  list(
    r3(
      "m28",
      mh,
      "bool rightAbove = hi[il] + 1 == lo[ir];",
      "bool rightAbove = hi[il] == lo[ir];",
      kMonotone,
      "monotone geometry: the adjacency test along an ordered axis loses its +1"
    ),
    r3(
      "m29",
      mh,
      "return std::max(lo[il], lo[ir]) <= std::min(hi[il], hi[ir]) ||",
      "return std::max(lo[il], lo[ir]) < std::min(hi[il], hi[ir]) ||",
      kMonotone,
      "monotone geometry: two leaves sharing one cut cell no longer share the axis"
    ),
    r3(
      "m30",
      mh,
      "if (tree.ruleMissingGoesRight(data, rule) != isRight) leafMissing[a] = 0;",
      "if (tree.ruleMissingGoesRight(data, rule) == isRight) leafMissing[a] = 0;",
      c(kMonotone, kTests("test-data-missing.R")),
      "monotone geometry on a missing axis: the reaches-missing flag clears on the wrong side"
    ),
    r3(
      "m31",
      mh,
      "if ((wl[w] & wr[w]) != 0) return true;",
      "if ((wl[w] & wr[w]) == 0) return true;",
      c(kMonotone, kTests("test-data-categorical.R")),
      "monotone geometry on a factor axis: level-set overlap inverted"
    ),
    r3(
      "m32",
      mh,
      "next.forward[monotoneLayerInsert(next, s.key.data(), words)] += count;",
      "next.forward[monotoneLayerInsert(next, s.key.data(), words)] = count;",
      c(kMonotone, kGate("monotone-successive-conditional.R")),
      "monotone order count: the down-set DP overwrites rather than sums its forward counts"
    ),
    r3(
      "m33",
      mh,
      "up.backwardExponent) * std::numbers::ln2 -",
      "0) * std::numbers::ln2 -",
      c(kMonotone, kGate("monotone-successive-conditional.R")),
      "monotone position distribution drops the backward counts' binary exponent (matters once a layer rescales)"
    ),
    r3(
      "m34",
      mh,
      "return firstDist[i - 1] + secondDist[j - 1] + logChoose(i + j - 2, i - 1) +",
      "return firstDist[i - 1] + secondDist[j - 1] + logChoose(i + j - 1, i - 1) +",
      c(kMonotone, kGate("monotone-successive-conditional.R")),
      "monotone two-component ratio: interleaving binomial off by one"
    ),
    r3(
      "m35",
      mh,
      "result = std::log(static_cast<double>(first.size + second.size)) +",
      "result = std::log(static_cast<double>(first.size)) +",
      c(kMonotone, kGate("monotone-successive-conditional.R")),
      "monotone two-component ratio: m loses the second component's size"
    ),
    r3(
      "m37",
      "src/bartcore/moves.hpp",
      "*ratio *= std::exp(birth ? logRatio : -logRatio);",
      "*ratio *= std::exp(birth ? -logRatio : logRatio);",
      c(kMonotone, kGate("monotone-successive-conditional.R")),
      "monotone leaf prior: Z_T ratio applied with the wrong sign on both moves"
    ),
    r3(
      "m38",
      mh,
      "drawn[next++] = freeSd * ext_rng_simulateStandardNormal(rng);",
      "drawn[next++] = constrainedSd * ext_rng_simulateStandardNormal(rng);",
      kMonotone,
      "monotone prior leaf draw: an isolated leaf takes the c-inflated sd; killed by test_monotone.cpp's exact prior draw, whose leaf variances now match rejection sampling"
    ),
    r3(
      "m39",
      mh,
      "return (constrained ? cInflation : 1.0) * scale / k;",
      "return (constrained ? 1.0 : cInflation) * scale / k;",
      c(kMonotone, kGate("monotone-successive-conditional.R")),
      "monotone prior sd: c-inflation applied to the free leaves instead of the constrained"
    ),
    r3(
      "m41",
      mh,
      "mu[lower] = drawTruncatedNormal(rng, mL, sL, aL, std::min(bL, muUpper));",
      "mu[lower] = drawTruncatedNormal(rng, mL, sL, aL, bL);",
      kMonotone,
      "monotone birth redraw: the lower child is not capped by its drawn sibling"
    ),
    r3(
      "m42",
      mh,
      "if (lower > upper) return false;",
      "if (lower < upper) return false;",
      c(kMonotone, kGate("monotone-successive-conditional.R")),
      "monotone joint prior: the structure draw's cone test inverted; equivalent in the tree distribution (negated iid draws of one sd map the cone onto its reverse), killed by test_monotone.cpp's accept-is-cone-test check against the point oracle's pairs"
    ),
    r3(
      "m43",
      "src/bartcore/chain.hpp",
      "forest.leaf.prior = options.monotonePrior == 1 ? MonotonePrior::joint",
      "forest.leaf.prior = options.monotonePrior == 0 ? MonotonePrior::joint",
      c(kMonotone, kGate("monotone-successive-conditional.R")),
      "monotone prior switch: joint and leaf exchanged at creation"
    ),
    r3(
      "m44",
      "src/bartcore/chain.hpp",
      "if (forest.leaf.prior == MonotonePrior::joint &&",
      "if (forest.leaf.prior != MonotonePrior::joint &&",
      c(kMonotone, kTests("test-calibration-prior-draws.R")),
      "monotone prior tree draw: the joint prior's accept step runs under leaf instead"
    ),
    r3(
      "m45",
      "src/bartcore/chain.hpp",
      paste0(
        "      sharers_.erase(std::find(sharers_.begin(), sharers_.end(), f));\n",
        "    }\n",
        "    forests_[f].leaf.scale = mapLeafScale(f);\n"
      ),
      paste0(
        "      sharers_.erase(std::find(sharers_.begin(), sharers_.end(), f));\n",
        "    }\n"
      ),
      kTests(
        "test-multiforest-leaf-prior-writer.R",
        "test-calibration-midchain.R",
        "test-forest-basis-r5.R"
      ),
      "leaf-prior writer: forest(sd = ) on a fixed-variance map forest records the entry but never re-derives the leaf scale"
    ),
    r3(
      "m46",
      "R/forestDoor.R",
      ".Call(C_dbarts_bartcore_setForestSd, ptr, index - 1L, changed$sd)",
      ".Call(C_dbarts_bartcore_setForestSd, ptr, index, changed$sd)",
      kTests(
        "test-forest-door.R",
        "test-multiforest-leaf-prior-writer.R",
        "test-calibration-midchain.R",
        "test-forest-basis-r5.R"
      ),
      "leaf-prior writer: forest index passed 1-based to the engine"
    ),
    r3(
      "m47",
      "R/forestDoor.R",
      "model@forests[[index]]@sd <- sd",
      "model@forests[[index]]@sd <- model@forests[[index]]@sd",
      kTests(
        "test-forest-door.R",
        "test-multiforest-leaf-prior-writer.R",
        "test-calibration-midchain.R",
        "test-forest-basis-r5.R"
      ),
      "leaf-prior writer: the forest record keeps the creation sd, so a re-creation restates it"
    ),
    r3(
      "m48",
      "src/bartcore/chain.hpp",
      "if (k != forests_[f].k) forests_[f].k = k;",
      "if (k == forests_[f].k) forests_[f].k = k;",
      kTests(
        "test-multiforest-leaf-prior-writer.R",
        "test-multinomial-r5-surface.R"
      ),
      "leaf-prior writer: a multinomial normal(k = ) restatement never writes k"
    ),
    r3(
      "m49",
      "R/dbarts.R",
      "findInterval(time, periods, left.open = TRUE) + 1L,",
      "findInterval(time, periods, left.open = FALSE) + 1L,",
      c(
        kTests("test-hazard.R", "test-hazard-factors.R"),
        kGate("hazard-exact.R"),
        kGate("hazard-reduction.R")
      ),
      "hazard grid: a time on a grid point lands in the next period"
    ),
    r3(
      "m50",
      "R/dbarts.R",
      "result$offset <- offset[subjectOf]",
      "result$offset <- offset[periodOf]",
      c(
        kTests(
          "test-hazard.R",
          "test-hazard-factors.R",
          "test-family-offset.R",
          "test-family-mutation-parity.R"
        ),
        kGate("hazard-reduction.R")
      ),
      "hazard expansion: offsets replicated by period instead of subject"
    ),
    r3(
      "m51",
      "R/bart.R",
      "numBefore <- vapply(times, function(t) sum(periods <= t), 0L)",
      "numBefore <- vapply(times, function(t) sum(periods < t), 0L)",
      c(
        kTests(
          "test-hazard-grid-horizon.R",
          "test-hazard.R",
          "test-hazard-factors.R",
          "test-predict-na-action.R"
        ),
        kGate("hazard-exact.R")
      ),
      "hazard type = \"survival\": a horizon on a grid point excludes its own period; test-hazard-grid-horizon.R pins S(t) on and off the grid against the (1 - hazard) product"
    ),
    r3(
      "m52",
      "R/dbarts.R",
      "rep(seq_len(K), each = n)",
      "rep(seq_len(K), times = n)",
      kTests(
        "test-hazard.R",
        "test-hazard-factors.R",
        "test-predict-na-action.R"
      ),
      "hazard rows repeated over the periods (test rows and newdata): period column misaligned with the period-major rows"
    ),
    r3(
      "m53",
      "R/generics.R",
      "ev = piVec * exp(fVec + 0.5 * sigmaVec^2),",
      "ev = piVec * exp(fVec + sigmaVec^2),",
      c(
        kTests("test-hurdle.R", "test-hurdle-surface.R"),
        kGate("hurdle-exact.R")
      ),
      "hurdle ev: lognormal mean loses the 1/2 on sigma^2"
    ),
    r3(
      "m54",
      "R/generics.R",
      "    ) -\n    log(yRep[positive])",
      "    ) +\n    log(yRep[positive])",
      kTests(
        "test-hurdle.R",
        "test-hurdle-surface.R",
        "test-pointwise-loglik.R"
      ),
      "hurdle loglik: lognormal Jacobian added instead of subtracted"
    ),
    r3(
      "m56",
      mh,
      "variance_ != nullptr ? std::sqrt(variance_[i]) * scale : sd;",
      "variance_ != nullptr ? variance_[i] * scale : sd;",
      c(kTests("test-aft-heteroscedastic.R"), kGate("aft-exact.R")),
      "heteroscedastic aft: censored redraw uses the variance as the sd"
    ),
    r3(
      "m57",
      "src/bartcore/combiner.hpp",
      "const double shape = weight * trials_[i];",
      "const double shape = weight * trials_[i] + 1.0;",
      c(
        kTests(
          "test-multinomial-counts-mutation.R",
          "test-multinomial-surface.R"
        ),
        kGate("multinomial-exact.R")
      ),
      "multinomial counts: one trial too many in each row's Polya-Gamma shape"
    ),
    r3(
      "m58",
      "src/bartcore/combiner.hpp",
      "    while (i < n && !out(i)) ++i;\n    if (i == n) return;",
      "    while (i < n && !out(i)) ++i;\n    if (i != n) return;",
      kTests(
        "test-multinomial-zero-trials.R",
        "test-multinomial-counts-mutation.R"
      ),
      "multinomial zero-trial rows never composed into the effective mask"
    ),
    r3(
      "m59",
      "R/data.R",
      "  if (!is.factor(y)) {\n    stop(multinomialResponseMessage)\n  }",
      "  if (!is.factor(y) && !is.numeric(y)) {\n    stop(multinomialResponseMessage)\n  }",
      kTests("test-multinomial-numeric-codes.R"),
      "multinomial numeric response reaches the coding instead of the refusal"
    ),
    r3(
      "m60",
      "R/generics.R",
      "logCoef <- lgamma(n + 1) - rowSums(lgamma(counts + 1))",
      "logCoef <- lgamma(n + 1)",
      kTests(
        "test-multinomial-generics.R",
        "test-multinomial-zero-trials.R",
        "test-pointwise-loglik.R"
      ),
      "multinomial loglik: count-matrix multinomial coefficient loses its denominator"
    ),
    r3(
      "m61",
      mh,
      "      if (y[i] > 0.0 && (active == nullptr || active[i] != 0.0) &&",
      "      if (y[i] > 0.0 &&",
      c(kTests("test-nbinom.R", "test-active-rows-pins.R"), kCpp()),
      "nbinom shape step: the tally of counts ignores the active-row mask"
    ),
    r3(
      "m62",
      mh,
      paste0(
        "    composeRowsIn();\n",
        "    tallyCounts();\n",
        "  }\n\n",
        "  /// New counts: the rows they leave out"
      ),
      paste0(
        "    composeRowsIn();\n",
        "  }\n\n",
        "  /// New counts: the rows they leave out"
      ),
      c(kTests("test-nbinom.R", "test-active-rows-pins.R"), kCpp()),
      "nbinom setActiveRows: the counts not tallied over the subsample"
    ),
    r3(
      "m63",
      mh,
      "y * logOnePlusExp(-psi) - r_ * logOnePlusExp(psi);",
      "y * logOnePlusExp(psi) - r_ * logOnePlusExp(psi);",
      c(kTests("test-nbinom.R", "test-pointwise-loglik.R"), kCpp()),
      "nbinom pointwise loglik: log p sign flipped (re-pointed to the log-mean form, psi = log mu - log r); killed by test_model.cpp's nb log-mean anchor, which checks it against dnbinom at mu"
    ),
    r3(
      "m64",
      "R/generics.R",
      "    rep(y, each = n.draws),\n    size = disp,",
      "    rep(y, times = n.draws),\n    size = disp,",
      kTests("test-nbinom.R", "test-pointwise-loglik.R"),
      "nbinom R loglik: response replicated in the wrong layout"
    ),
    r3(
      "m65",
      mh,
      "ext_rng_simulateGamma(rng, shape, 2.0 / (nu_ + w * r * r / sigmaSq));",
      "ext_rng_simulateGamma(rng, shape, 2.0 / (nu_ + r * r / sigmaSq));",
      c(kTests("test-bart-weights-parity.R"), kGate("t-exact.R"), kCpp()),
      "student t: lambda draw ignores the user weight"
    ),
    r3(
      "m66",
      mh,
      "if (w * a > 0.0) {",
      "if (w > 0.0) {",
      c(kTests("test-active-rows-pins.R"), kGate("t-exact.R"), kCpp()),
      "student t: nu statistics count masked rows"
    ),
    r3(
      "m67",
      mh,
      "? sigmaOriginal / std::sqrt(userWeights_[i])",
      "? sigmaOriginal / userWeights_[i]",
      c(
        kTests("test-pointwise-loglik.R", "test-bart-weights-parity.R"),
        kCpp()
      ),
      "student t loglik: weighted scale divides by w rather than sqrt(w); killed by test_model.cpp's weighted t log-likelihood against the closed-form dt"
    ),
    r3(
      "m68",
      mh,
      "if (s < numCategories_ - 1)  // finite upper gap only below the top cutpoint",
      "if (s <= numCategories_ - 1)  // finite upper gap only below the top cutpoint",
      c(kTests("test-ordinal.R"), kGate("ordinal-exact.R"), kCpp()),
      "ordinal cutpoint MH: top cutpoint scored against an infinite upper gap"
    ),
    r3(
      "m69",
      mh,
      "    membership_.setMask(active);\n    groupRows();\n",
      "    membership_.setMask(active);\n    computeScales();\n",
      c(kTests("test-ordinal.R", "test-active-rows-pins.R"), kCpp()),
      "ordinal: masked rows stay in their categories' groups"
    ),
    r3(
      "m70",
      "R/generics.R",
      "  idx <- rep(seq_len(nObs), each = n.draws)\n  result <- log(",
      "  idx <- rep(seq_len(nObs), times = n.draws)\n  result <- log(",
      kTests("test-ordinal.R", "test-pointwise-loglik.R"),
      "ordinal R loglik: observation index replicated in the wrong layout"
    ),
    r3(
      "m71",
      "src/bartcore/sampler.hpp",
      "      data_.gatheredRawValues = std::move(oldGatheredRaw);\n",
      "",
      c(
        kTests(
          "test-linear-leaves.R",
          "test-composition-sequences.R"
        ),
        kCpp()
      ),
      "predictor rollback: leaf-covariate raw copies not restored; killed by test-linear-leaves.R's refused replacement against a twin that never attempted it"
    ),
    r3(
      "m72",
      "src/bartcore/sampler.hpp",
      "        Chain<L, ResidT>::undoSplitMoves(state);\n",
      "        (void) state;\n",
      kCpp(),
      "predictor rollback: splits left where the refused grid had moved them"
    ),
    r3(
      "m73",
      "src/bartcore/sampler.hpp",
      "if ((updateCutPoints || data_.isFactor(j)) &&",
      "if (updateCutPoints &&",
      c(
        kTests("test-data-categorical.R", "test-data-categorical-declared.R"),
        kCpp()
      ),
      "predictor mutation: factor level-code precheck skipped without a cut refresh"
    ),
    r3(
      "m74",
      "src/bartcore/sampler.hpp",
      "        data.hasMissing[j] = oldHasMissing[k];\n",
      "",
      c(kTests("test-data-missing.R", "test-sampler-predictors.R"), kCpp()),
      "subset predictor rollback: missingness flags not restored; killed by test_sampler.cpp's subset rollback missingness"
    ),
    r3(
      "m75",
      "src/bartcore/data.hpp",
      "value < static_cast<double>(categoryCounts[variable]) &&",
      "value <= static_cast<double>(categoryCounts[variable]) &&",
      c(
        kTests("test-data-categorical.R", "test-data-categorical-declared.R"),
        kCpp()
      ),
      "factor ingestion: a code one past the level table is accepted"
    ),
    r3(
      "m76",
      "src/bartcore/data.hpp",
      "splitsBySubset(j) && source.slice.numNonzero < numObservations",
      "source.slice.numNonzero < numObservations",
      c(kTests("test-sparse-factor.R", "test-data-sparse.R"), kCpp()),
      "sparse ingestion: an ordered factor's reference folds into its level count; killed by test_data.cpp's undeclared CSC ordered factor (unreachable from R, which declares K or passes reference 0)"
    ),
    r3(
      "m77",
      "src/bartcore/data.hpp",
      paste0(
        "    return nzCodes[wordRanks[i >> 6] +\n",
        "                   static_cast<size_t>(countBits(word & (bit - 1u)))];"
      ),
      paste0(
        "    return nzCodes[wordRanks[i >> 6] +\n",
        "                   static_cast<size_t>(countBits(word & ((bit << 1) - 1u)))];"
      ),
      c(kTests("test-data-sparse.R", "test-sparse-factor.R"), kCpp()),
      "sparse rank storage: a row's nonzero rank counts its own bit"
    ),
    r3(
      "m78",
      "R/data.R",
      "rows[x@i[missingEntries] + 1L] <- TRUE",
      "rows[x@i[missingEntries]] <- TRUE",
      kTests(
        "test-na-action-sparse.R",
        "test-sparse-factor-na.R",
        "test-predict-na-action.R",
        "test-na-action.R"
      ),
      "sparse missing rows: 0-based row index used as 1-based"
    ),
    r3(
      "m79",
      "R/data.R",
      "rows <- rows | rowsWithMissingPredictors(x$sparse)",
      "rows <- rowsWithMissingPredictors(x$sparse)",
      kTests(
        "test-na-action-sparse.R",
        "test-sparse-factor-na.R",
        "test-predict-na-action.R",
        "test-na-action.R"
      ),
      "mixed container missing rows: dense-column NA rows dropped when a sparse block is present"
    ),
    r3(
      "m81",
      "R/utility.R",
      "referenceTaken <- length(column@i) < column@length",
      "referenceTaken <- length(column@i) <= column@length",
      kTests(
        "test-sparse-factor.R",
        "test-sparse-factor-frames.R",
        "test-predict-sparse.R",
        "test-sparse-factor-na.R"
      ),
      "sparseFactor test remap: a fully stored column still demands its reference be a training level"
    ),
    r3(
      "m82",
      "src/bridge_core.cpp",
      "y[i] != std::floor(y[i]) || y[i] < 1.0 ||",
      "y[i] != std::floor(y[i]) || y[i] < 0.0 ||",
      kTests("test-ordinal.R", "test-sampler-bridge-errors.R"),
      "bridge: ordinal response category 0 accepted"
    ),
    r3(
      "m83",
      "src/bridge_core.cpp",
      "if (!std::isfinite(y[i]) || y[i] < 0.0 || y[i] != std::floor(y[i]))",
      "if (!std::isfinite(y[i]) || y[i] < 0.0)",
      kTests("test-nbinom.R", "test-sampler-bridge-errors.R"),
      "bridge: nbinom fractional counts accepted"
    ),
    r3(
      "m84",
      "src/bridge_core.cpp",
      "if (active[i] != 0.0 && active[i] != 1.0)",
      "if (active[i] != 0.0 && active[i] > 1.0)",
      kTests("test-active-rows-pins.R", "test-sampler-bridge-errors.R"),
      "bridge: fractional active-row mask accepted (the R method refuses first, so the killer calls the bridge directly)"
    ),
    r3(
      "m85",
      "src/R_interface_bartcore.cpp",
      "      static_cast<size_t>(INTEGER(dimsExpr)[1]) != K)\n    Rf_error(\"%s: requires a real matrix",
      "      static_cast<size_t>(INTEGER(dimsExpr)[0]) != K)\n    Rf_error(\"%s: requires a real matrix",
      kTests(
        "test-multinomial-category-offset.R",
        "test-multinomial-test-offset.R"
      ),
      "bridge: category offset column count checked against the row dim"
    ),
    r3(
      "m86",
      "src/R_interface_bartcore.cpp",
      "numSamples = kept ? static_cast<int>(shape.numSavedDraws) : 1;",
      "numSamples = kept ? static_cast<int>(shape.savedTreeCapacity) : 1;",
      kTests(
        "test-predict-forest.R",
        "test-tree-store-order.R",
        "test-bartcore-keepfits.R"
      ),
      "bridge predict: draw axis sized to capacity, not recorded draws"
    ),
    r3(
      "m87",
      "R/generics.R",
      "probs <- c((1 - ci.level) / 2, 1 - (1 - ci.level) / 2)",
      "probs <- c((1 - ci.level) / 2, 1 - (1 - ci.level))",
      kTests("test-generics-intervals.R", "test-hurdle.R", "test-ordinal.R"),
      "posteriorInterval: upper quantile loses the /2"
    ),
    r3(
      "m88",
      "R/generics.R",
      "if (combine) as.vector(t(x)) else x",
      "if (combine) as.vector(x) else x",
      kTests(
        "test-one-chain-dimension.R",
        "test-nbinom.R",
        "test-utility-chains.R",
        "test-convergence-diagnostics.R"
      ),
      "reshapeScalarChannel: a split scalar channel combined sample-major"
    ),
    r3(
      "m89",
      "R/data.R",
      "    codes <- as.integer(dataResponse(data)) + if (held) 0L else 1L",
      "    codes <- as.integer(dataResponse(data)) + 0L",
      kTests("test-ordinal.R"),
      "ordinal R ingestion: 0-based factor codes handed to the engine (control: the bridge refuses)"
    ),
    r3(
      "m90",
      "src/bartcore/tree.hpp",
      "bool leafIsEmpty(int32_t i) const { return at(i).numObservations == 0; }",
      "bool leafIsEmpty(int32_t i) const { return at(i).sumWeights <= 0.0; }",
      kScript("benchmarks/R/mask-redraw-exact.R", c("quick", "gaussian")),
      "membership rule: the moves' empty-leaf test reads weight, so a leaf of only switched-off rows is vetoed; killed by the mask-redraw gate's gaussian arm"
    ),
    r3(
      "m91",
      "src/bartcore/model.hpp",
      paste0(
        "      double mean = totalFits[i] + (offset_ != nullptr ? offset_[i] : 0.0);\n",
        "      double sign = 2.0 * y_[i] - 1.0;"
      ),
      paste0(
        "      double mean = 0.0 + (offset_ != nullptr ? offset_[i] : 0.0);\n",
        "      double sign = 2.0 * y_[i] - 1.0;"
      ),
      kScript("benchmarks/R/mask-redraw-exact.R", c("quick", "probit")),
      "membership rule: blunt: the sweep-opening probit latent refresh is handed a zero fit, guarding that it uses the fit and not reactivation as such; killed by the mask-redraw gate's probit arm"
    ),
    r3(
      "m92",
      "src/bartcore/chain.hpp",
      paste0(
        "    for (std::size_t i = 0; i < kept.count; ++i) {\n",
        "      std::size_t slot = (kept.first + i) % capacity;"
      ),
      paste0(
        "    for (std::size_t i = 0; i < 0 * kept.count; ++i) {\n",
        "      std::size_t slot = (kept.first + i) % capacity;"
      ),
      kCpp(),
      "missing-value completion: a state's kept draws keep the directions they lack while its live trees draw theirs; killed by the mutation fuzzer's arrival check (its kept draws) and by testStateMissingRecord"
    ),
    ## m102 and m103: the Polya-Gamma rule's broken builds: sums of pieces that
    ## are not a row's draw.
    r3(
      "m102",
      "src/bartcore/pgdraw.hpp",
      "for (double left = part; left > 0.0;) {",
      "for (double left = part > piece ? part - piece : part; left > 0.0;) {",
      kCppSuite("pgdraw"),
      "per-row rule: a row drawn in pieces leaves one out"
    ),
    r3(
      "m103",
      "src/bartcore/pgdraw.hpp",
      "const double shape = std::min(piece, left);",
      "const double shape = b > 1.0 && std::isfinite(piece) ? piece : left;",
      kCppSuite("pgdraw"),
      "per-row rule: the last piece of a row is a whole one where less is left"
    ),
    r3(
      "m105",
      "src/bartcore/gammarows.hpp",
      "const double a = centralShape(m);",
      paste0(
        "const double a = std::max(centralShape(m), 1.5 * totals.total() / ",
        "(1.0 + std::exp(-sign * psi)));"
      ),
      kCppSuite("gammarows"),
      "rows of large totals: the center of a row's latent follows the fit it is drawn at; killed by the chains of one row against quadrature"
    ),
    r3(
      "m106",
      "src/bartcore/chain.hpp",
      paste0(
        "            forest.direction =\n",
        "              backward ? SweepDirection::forward : SweepDirection::backward;\n"
      ),
      "",
      c(
        kLarge("logistic-reference.R"),
        kLarge("multinomial-exact.R"),
        kCppSuite("gammablock")
      ),
      "rows of large totals: a refused sweep does not turn the order of the trees"
    ),
    r3(
      "m107",
      "src/bartcore/gammarows.hpp",
      "    return isKept;",
      "    return true;",
      c(kLarge("negbin-exact.R"), kGate("linear-exact.R")),
      "rows of large totals: a block that is to be refused is kept"
    ),
    r3(
      "m108",
      "src/bartcore/chain.hpp",
      paste0(
        "      forest_.kSumSquaredParams = 0.0;\n",
        "      forest_.kNumLeaves = 0.0;\n"
      ),
      "",
      c(
        kLarge("probit-k-scale-exact.R", "mixed"),
        kCppSuite("gammablock")
      ),
      "rows of large totals: k is drawn from the leaves that were refused beside those that stand"
    ),
    r3(
      "m109",
      "src/bartcore/chain.hpp",
      "      std::swap(forest_.totalFits, start_.totalFits);",
      "",
      c(kLarge("negbin-exact.R"), kCppSuite("gammablock")),
      "rows of large totals: a refusal leaves the refused trees' total fits"
    ),
    r3(
      "m110",
      "src/bartcore/model.hpp",
      paste0(
        "      if (!isActive(i)) continue;\n",
        "      const double shape = polyaGammaShape(i);"
      ),
      "      const double shape = polyaGammaShape(i);",
      c(
        kLarge("probit-k-scale-exact.R", "mask"),
        kCppSuite("gammablock")
      ),
      "rows of large totals: a row the mask leaves out is in the ratio that decides a block"
    ),
    r3(
      "m111",
      "src/bartcore/chain.hpp",
      "      if (isOpen_) undo();",
      "",
      kCppSuite("gammablock"),
      "rows of large totals: a sweep stopped inside its block keeps the trees drawn so far"
    ),
    r3(
      "m112",
      "src/bartcore/chain.hpp",
      "          constexpr bool leavesTakeTurns = TreeDrawLeafModel<L>;",
      "          constexpr bool leavesTakeTurns = false;",
      kGate("monotone-reference.R"),
      "rows of large totals: in a sweep back a monotone tree moves first and then draws its leaves in their forward order"
    ),
    r3(
      "m113",
      "src/bartcore/chain.hpp",
      "        if (reversed) std::reverse(bottoms.begin(), bottoms.end());",
      "",
      kGate("monotone-reference.R"),
      "rows of large totals: in a sweep back a monotone tree's leaves are drawn in their forward order"
    ),
    # an even number of refusals so far is the direction of the first sweep
    r3(
      "m114",
      "src/bartcore/gammarows.hpp",
      "      rule_.draw(totals, overallOdds, longestMove_, fit + anchor, rng, latent);",
      "      rule_.draw(totals, counts_.refused % 2 == 0 ? 1e-9 : 1e9, longestMove_, fit + anchor, rng, latent);",
      kLarge("negbin-exact.R"),
      "rows of large totals: whether a row goes up or down is chosen by the direction of the sweep"
    ),
    r3(
      "m115",
      "src/bartcore/gammarows.hpp",
      "const double change = proposed - logRatio_;",
      "const double change = proposed;",
      kLarge("logistic-reference.R"),
      "rows of large totals: the ratio leaves out the block's start"
    ),
    r3(
      "m116",
      "src/bartcore/gammarows.hpp",
      "    return -rootA() * kSd -\n",
      "    return -\n",
      kCppSuite("gammarows"),
      "rows of large totals: to the left of the table a row's normal is drawn as if all of them had one weight"
    ),
    r3s(
      "m117",
      "src/bartcore/gammarows.hpp",
      "    if (empty()) longestMove_ = GammaRows::drawLongestMove(rng);",
      "    if (empty()) longestMove_ = kLongestMoves[counts_.refused % 2];",
      kLarge("negbin-exact.R"),
      "rows of large totals: how far a row may move is chosen by the direction of the sweep; what it does to the means is under their errors of 0.005 to 0.02 sds in every arm, so reading the code is what holds it"
    ),
    r3(
      "m118",
      "src/bartcore/chain.hpp",
      paste0(
        "        if (block) {\n",
        "          const double* fits = combiner_ ? combiner_->gammaRowFits(f, forests_)\n",
        "                                         : forest.totalFits.data();\n",
        "          if (gammaRows->keepsBlock(fits, startsAtZeroByForest_[f] != 0,\n",
        "                                    rng_)) {\n",
        "            block->keep();\n",
        "          } else {\n",
        "            block->undo();\n",
        "            forest.direction =\n",
        "              backward ? SweepDirection::forward : SweepDirection::backward;\n",
        "            if (sumsTrees) rebuildForestTotalFits(forest);\n",
        "          }\n",
        "        }\n",
        "\n",
        "        // The trees and leaf values stand from here on: a coupling moves the\n",
        "        // values only once every forest is drawn.\n",
        "        if (record && forest.savedTreeCapacity > 0) {\n",
        "          const size_t slot =\n",
        "            (forest.savedSlotBase + sampleNum) % forest.savedTreeCapacity;\n",
        "          for (size_t t = 0; t < forest.numTrees; ++t)\n",
        "            storeSavedTreeRecord(forest, t, slot);\n",
        "        }"
      ),
      paste0(
        "        if (record && forest.savedTreeCapacity > 0) {\n",
        "          const size_t slot =\n",
        "            (forest.savedSlotBase + sampleNum) % forest.savedTreeCapacity;\n",
        "          for (size_t t = 0; t < forest.numTrees; ++t)\n",
        "            storeSavedTreeRecord(forest, t, slot);\n",
        "        }\n",
        "\n",
        "        if (block) {\n",
        "          const double* fits = combiner_ ? combiner_->gammaRowFits(f, forests_)\n",
        "                                         : forest.totalFits.data();\n",
        "          if (gammaRows->keepsBlock(fits, startsAtZeroByForest_[f] != 0,\n",
        "                                    rng_)) {\n",
        "            block->keep();\n",
        "          } else {\n",
        "            block->undo();\n",
        "            forest.direction =\n",
        "              backward ? SweepDirection::forward : SweepDirection::backward;\n",
        "            if (sumsTrees) rebuildForestTotalFits(forest);\n",
        "          }\n",
        "        }"
      ),
      kTinytest("inst/tinytest/test-large-totals.R"),
      "rows of large totals: the trees are saved before their block is kept or refused"
    ),
    r3(
      "m119",
      "src/bartcore/chain.hpp",
      paste0(
        "            forest.direction =\n",
        "              backward ? SweepDirection::forward : SweepDirection::backward;\n"
      ),
      paste0(
        "            forests_[(f + 1) % forests_.size()].direction =\n",
        "              backward ? SweepDirection::forward : SweepDirection::backward;\n"
      ),
      kCppSuite("gammablock"),
      "rows of large totals: a refusal in one forest turns the order of another's trees"
    ),
    r3(
      "m120",
      "src/bartcore/gammarows.hpp",
      "      logRatio_ = proposed;\n",
      "      ;\n",
      c(kLarge("bcf-latent-exact.R"), kCppSuite("gammablock")),
      "rows of large totals: a block's ratio is taken from the fits the rows were drawn at, not from those the last block left"
    ),
    r3(
      "m121",
      "src/bartcore/chain.hpp",
      "std::all_of(s, s + n, [](double value) { return value == 1.0; });",
      "std::all_of(s, s + n, [](double value) { return value == 1.0 || value == 0.0; });",
      c(kCppSuite("gammablock"), kTests("test-large-totals.R")),
      "rows of large totals: forest weights of 0 and 1 leave the rows their gamma latents"
    ),
    r3(
      "m122",
      "src/bartcore/combiner.hpp",
      paste0(
        "      if (!prior.update) continue;\n",
        "      std::size_t q = glue_.numAmplitudes(f);\n",
        "      double* amplitude = glue_.amplitudesOf(f);\n",
        "      if (areBlocks) glue_.standing.assign(amplitude, amplitude + q);\n",
        "      drawForestAmplitude(f, rng, invSigmaSq, y, w, forests);\n",
        "      // a start at 0 needs no word here as the leaves' does: the multipliers'\n",
        "      // variance, held or drawn, is proper there, and no k follows them\n",
        "      if (areBlocks &&\n",
        "          !gammaRows->keepsBlock(combinedFits(forests), false, rng))\n",
        "        std::copy_n(glue_.standing.data(), q, amplitude);\n"
      ),
      paste0(
        "      if (f == 0) {\n",
        "        glue_.standing = glue_.amplitudes;\n",
        "        for (std::size_t g = 0; g < forests.size(); ++g)\n",
        "          if (glue_.prior[g].update)\n",
        "            drawForestAmplitude(g, rng, invSigmaSq, y, w, forests);\n",
        "        if (areBlocks &&\n",
        "            !gammaRows->keepsBlock(combinedFits(forests), false, rng))\n",
        "          glue_.amplitudes = glue_.standing;\n",
        "      }\n",
        "      if (!prior.update) continue;\n",
        "      std::size_t q = glue_.numAmplitudes(f);\n",
        "      double* amplitude = glue_.amplitudesOf(f);\n"
      ),
      c(kLarge("bcf-latent-exact.R"), kCppSuite("gammablock")),
      "rows of large totals: one step decides the amplitudes of every forest"
    ),
    r3(
      "m123",
      "src/bartcore/combiner.hpp",
      "    return RowTotals::ofTrials(weight * count, weight * (trials_[i] - count));",
      "    return RowTotals::ofTrials(count, trials_[i] - count);",
      kTests("test-large-totals.R"),
      "rows of large totals: a multinomial row's gamma latents leave out its weight"
    ),
    r3(
      "m124",
      "src/bartcore/chain.hpp",
      "          finalizeTotalFits(forest, previous, forestY);",
      "          finalizeTotalFits(forest, forest.numTrees - 1, forestY);",
      kCppSuite("gammablock"),
      "rows of large totals: a sweep back sums its fits as if it had ended at the last tree"
    ),
    r3(
      "m125",
      "src/bartcore/chain.hpp",
      "      fs.direction = forest.direction;",
      "",
      kCppSuite("gammablock"),
      "rows of large totals: a state leaves out the order that a forest's next sweep takes its trees in"
    ),
    r3(
      "m126",
      "src/bartcore/model.hpp",
      "totalFits[i] + anchor(i), beside.get(),",
      "totalFits[i] + anchor(i), const_cast<ext_rng*>(rng),",
      kCppSuite("gammablock"),
      "rows of large totals: a read of the latents draws them by the chain's own next numbers"
    ),
    r3(
      "m128",
      "src/bartcore/model.hpp",
      "    if (weighsByNormals_) composePrecisions();\n",
      "",
      kTests("test-state-empty-leaf-merge.R"),
      "rows of large totals: a merge of leaves weighs them by the last sweep's normals"
    ),
    r3s(
      "m129",
      "src/bartcore/combiner.hpp",
      paste0(
        "        std::copy_n(glue_.standing.data(), q, amplitude);\n",
        "      if (!(prior.mixtureScale > 0.0)) continue;\n",
        "      double squaredNorm = amplitude[0] * amplitude[0];\n",
        "      for (std::size_t j = 1; j < q; ++j)\n",
        "        squaredNorm += amplitude[j] * amplitude[j];\n"
      ),
      paste0(
        "        std::swap_ranges(amplitude, amplitude + q, glue_.standing.data());\n",
        "      else\n",
        "        glue_.standing.assign(amplitude, amplitude + q);\n",
        "      if (!(prior.mixtureScale > 0.0)) continue;\n",
        "      double squaredNorm = 0.0;\n",
        "      for (std::size_t j = 0; j < q; ++j)\n",
        "        squaredNorm += glue_.standing[j] * glue_.standing[j];\n"
      ),
      c(kLarge("bcf-latent-exact.R"), kCppSuite("gammablock")),
      "rows of large totals: a forest's prior variance is drawn from the amplitudes proposed though they are refused; those lie near the ones that stand, so that a statistic made for it moved by its standard error, 2 percent, and reading the code is what holds it"
    ),
    r3s(
      "m130",
      "src/bartcore/model.hpp",
      "                       : std::isnan(omega_[i]) ? restingLatent(i)\n",
      "                       : std::isnan(omega_[i]) ? 1.0\n",
      c(
        kCppSuite("gammablock"),
        kTests("test-state-empty-leaf-merge.R", "test-large-totals.R")
      ),
      "rows of large totals: a merge of leaves weighs a row that holds no latent by 1 and not by a quarter of its total; the values it merges are a start and not a draw, so no posterior turns on it, and a sampler and its copy merge alike"
    ),
    r3(
      "m131",
      "src/bartcore/model.hpp",
      "      omega_.swap(previousOmega_);\n",
      "",
      kCppSuite("sampler"),
      "a canceled refresh that drew the shape leaves its latents beside the shape put back"
    ),
    r3(
      "m132",
      "src/bartcore/gammarows.hpp",
      "      (fromZero && !std::isnan(change));\n",
      "      false;\n",
      kCppSuite("gammablock"),
      "rows of large totals: a block that begins with every leaf value at 0 is judged by its ratio, so that a fit can stay at its start while k is drawn with nothing to go by"
    ),
    r3(
      "m133",
      "src/bartcore/scan.hpp",
      "const bool bothOccupied = count(left) > 0.0 && count(right) > 0.0;",
      "const bool bothOccupied = true;",
      kCppSuite("moves"),
      "cut scan: the row counts are not read, so a cut that leaves a child no row is a candidate"
    ),
    r3(
      "m134",
      mh,
      "    return logIntegratedLikelihood(slot[0], slot[1]);\n",
      paste0(
        "    double priorScale = degreesOfFreedom * scale;\n",
        "    return logIntegratedLikelihood(slot[0], slot[1]) -\n",
        "           (slot[0] == 0.0 ? 0.0\n",
        "              : 0.5 * degreesOfFreedom * std::log(0.5 * priorScale) -\n",
        "                  misc_logGamma(0.5 * degreesOfFreedom));\n"
      ),
      kCppSuite("moves"),
      "cut scan on variance leaves: the score's terms free of the data are left off, which favors the cuts that leave a child only masked rows; the other cuts all lose the same"
    ),
    r3(
      "m135",
      mh,
      paste0(
        "      return pinsCoefficientsAtZero((k / leaf.scale) *\n",
        "                                    std::sqrt(residualVariance)) ||\n",
        "             relativeRidgeIsAtLeast(minSlotRelativeRidge, total + p, p,\n",
        "                                    leaf.ridgeOf(k, residualVariance));\n",
        "    }\n",
        "  };\n",
        "  Slots slots() const { return {*this}; }\n",
        "\n",
        "  /// The score of \\p slot by Cholesky, at any ridge: the scan asks\n",
        "  /// Slots::suffice() first.\n",
        "  double scoreSlot(const double* slot, double k, double residualVariance) const {\n"
      ),
      paste0(
        "      (void)total, (void)k, (void)residualVariance, (void)p;\n",
        "      return true;\n",
        "    }\n",
        "  };\n",
        "  Slots slots() const { return {*this}; }\n",
        "  double scoreSlot(const double* slot, double k, double residualVariance) const {\n",
        "    if (!pinsCoefficientsAtZero((k / scale) * std::sqrt(residualVariance)) &&\n",
        "        !relativeRidgeIsAtLeast(minSlotRelativeRidge, slot + numParams(),\n",
        "                                numParams(), ridgeOf(k, residualVariance)))\n",
        "      return -std::numeric_limits<double>::infinity();\n"
      ),
      kCppSuite("moves"),
      "cut scan on linear leaves: whether sums are accurate enough is asked of each side of a cut and not of the node, so a rule the node holds can be no candidate"
    ),
    r3(
      "m136",
      "src/bartcore/scan.hpp",
      "right[e] = total()[e] - left[e];",
      "right[e] = total()[e] - (e == 0 ? 0.0 : left[e]);",
      kCppSuite("moves"),
      "cut scan: the first sum of the right side, a linear leaf's of the weighted responses, is that of both sides"
    ),
    r3(
      "m137",
      mh,
      "    fillLowerTriangle(crossproductScratch_.data());\n",
      "",
      kCppSuite("moves"),
      "cut scan on linear leaves: U'WU is read below its diagonal, where a slot holds 0"
    ),
    r3(
      "m138",
      mh,
      "    return scoreAboveSwitch(ridgeOf(k, residualVariance), residualVariance);\n",
      paste0(
        "    for (std::size_t a = 0; a < p; ++a)\n",
        "      crossproductScratch_[a * p + a] += ridgeOf(k, residualVariance);\n",
        "    return scoreAboveSwitch(ridgeOf(k, residualVariance), residualVariance);\n"
      ),
      kCppSuite("moves"),
      "cut scan on linear leaves: the ridge is in the slots and added again by the score"
    ),
    r3(
      "m139",
      "src/bartcore/scan.hpp",
      "      setSum(joined, side, missing());",
      paste0(
        "      forEachNumber([&](std::size_t e) {\n",
        "        joined[e] = side[e] + (e + 1 < slotSize() ? 0.0 : missing()[e]);\n",
        "      });"
      ),
      kCppSuite("moves"),
      "cut scan: the rows with a missing value are counted on the side they go to and not summed"
    )
  )
)
names(mutations) <- vapply(mutations, `[[`, character(1), "id")

## ---- shared plumbing --------------------------------------------------

countOccurrences <- function(text, needle) {
  m <- gregexpr(needle, text, fixed = TRUE)[[1]]
  if (identical(as.vector(m), -1L)) 0L else length(m)
}
readWhole <- function(path) {
  paste(readLines(path, warn = FALSE), collapse = "\n")
}

verifyOne <- function(mut, root) {
  path <- file.path(root, mut$file)
  if (!file.exists(path)) {
    return(list(ok = FALSE, msg = "file missing"))
  }
  n <- countOccurrences(readWhole(path), mut$anchor)
  if (n == 1L) {
    list(ok = TRUE, msg = "OK")
  } else {
    list(ok = FALSE, msg = sprintf("%d hits (expected 1)", n))
  }
}

applyMutation <- function(mut, root) {
  path <- file.path(root, mut$file)
  content <- readWhole(path)
  n <- countOccurrences(content, mut$original)
  if (n != 1L) {
    stop(sprintf(
      "[%s] anchor %s in %s: expected 1 hit, found %d - drifted, refusing to mutate blind",
      mut$id,
      if (n == 0L) "absent" else "ambiguous",
      mut$file,
      n
    ))
  }
  writeLines(sub(mut$original, mut$mutant, content, fixed = TRUE), path)
}

archiveHeadInto <- function(dest) {
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  tarPath <- tempfile(fileext = ".tar")
  on.exit(unlink(tarPath))
  if (
    system2("git", c("-C", repoRoot, "archive", "HEAD", "-o", tarPath)) != 0L
  ) {
    stop("git archive HEAD failed")
  }
  if (system2("tar", c("-x", "-f", tarPath, "-C", dest)) != 0L) {
    stop("tar extraction failed")
  }
}

# Runs one non-killer build step (install, freshness guard); ok is TRUE iff
# it exited 0.
runStep <- function(cmd, args) {
  out <- system2(cmd, args, stdout = TRUE, stderr = TRUE)
  list(ok = (attr(out, "status") %||% 0L) == 0L, output = out)
}
installBuild <- function(root, lib) {
  dir.create(lib, recursive = TRUE, showWarnings = FALSE)
  runStep("R", c("CMD", "INSTALL", "--preclean", "-l", lib, root))
}
checkFreshness <- function(root, lib) {
  runStep(
    "Rscript",
    c(file.path(root, "tools", "check-build-freshness.R"), lib, root)
  )
}

# One killer's verdict. `pass` is the KILLER SCRIPT's own exit status
# (0 = it saw nothing wrong, nonzero = it caught something) - the caller
# maps that onto CAUGHT/CLEAN against the entry's class. A shared, heavily-
# loaded dev machine occasionally fails to even fork/exec the subprocess
# ("error in running command", no exit status at all, not the killer script
# saying anything) - that is an infrastructure hiccup, not a verdict, so it
# gets a few retries before being reported as a genuine harness error.
runKillerOne <- function(killer, root, lib, retries = 3L) {
  oldwd <- setwd(file.path(root, killer$cwd %||% "."))
  on.exit(setwd(oldwd))
  env <- c(paste0("R_LIBS=", lib), killer$env)
  # system2() does not itself quote `args` before handing the assembled line
  # to the shell env forces it through - an unquoted arg containing shell
  # metacharacters (every -e expression here) corrupts the command line, so
  # every arg is quoted explicitly (the command itself must stay bare: a
  # quoted command is looked up literally, quote marks and all, and fails).
  run <- function() {
    tryCatch(
      list(
        errored = FALSE,
        out = suppressWarnings(system2(
          killer$argv[1],
          shQuote(killer$argv[-1]),
          env = env,
          stdout = TRUE,
          stderr = TRUE
        ))
      ),
      error = function(e) list(errored = TRUE, out = conditionMessage(e))
    )
  }
  result <- run()
  for (attempt in seq_len(retries - 1L)) {
    if (!result$errored) {
      break
    }
    Sys.sleep(5)
    result <- run()
  }
  out <- if (result$errored) {
    structure(paste("harness error:", result$out), status = 1L)
  } else {
    result$out
  }
  status <- attr(out, "status") %||% 0L
  list(pass = status == 0L, argv = killer$argv, output = out)
}

runEntry <- function(mut, root, lib) {
  killerResults <- lapply(mut$killers, runKillerOne, root = root, lib = lib)
  caught <- !vapply(killerResults, `[[`, logical(1), "pass")
  anyCaught <- any(caught)
  good <- if (mut$class == "KILL_EXPECTED") anyCaught else !anyCaught
  list(killerResults = killerResults, anyCaught = anyCaught, good = good)
}

## ---- modes -------------------------------------------------------------

modeList <- function(muts) {
  for (mut in muts) {
    cat(sprintf(
      "%-4s %-18s %-14s %s\n",
      mut$id,
      mut$class,
      basename(mut$file),
      mut$note
    ))
  }
  invisible(0L)
}

modeVerifyAnchors <- function(muts) {
  ok <- TRUE
  for (mut in muts) {
    v <- verifyOne(mut, repoRoot)
    cat(sprintf(
      "%-4s %-4s %s (%s)\n",
      mut$id,
      if (v$ok) "OK" else "FAIL",
      mut$file,
      v$msg
    ))
    ok <- ok && v$ok
  }
  if (ok) {
    cat("\nverify-anchors: all anchors resolve cleanly\n")
  } else {
    cat("\nverify-anchors: DRIFT DETECTED (see FAIL lines above)\n")
  }
  if (ok) 0L else 1L
}

modeRun <- function(muts, keepGoing) {
  scratchRoot <- Sys.getenv("MUTATION_BATTERY_SCRATCH_DIR", tempdir())
  killerLogDir <- Sys.getenv("MUTATION_BATTERY_KILLER_LOGS", "")
  if (nzchar(killerLogDir)) {
    dir.create(killerLogDir, showWarnings = FALSE, recursive = TRUE)
  }
  lib <- file.path(scratchRoot, "mutation-battery-lib")
  overallOk <- TRUE
  for (mut in muts) {
    cat(sprintf("\n==== %s [%s] %s ====\n", mut$id, mut$class, mut$note))
    root <- tempfile(
      pattern = paste0("mutation-battery-", mut$id, "-"),
      tmpdir = scratchRoot
    )
    entryOk <- tryCatch(
      {
        archiveHeadInto(root)
        applyMutation(mut, root)
        cat(sprintf("[%s] mutated %s, installing...\n", mut$id, mut$file))
        inst <- installBuild(root, lib)
        if (!inst$ok) {
          cat(paste(inst$output, collapse = "\n"), "\n")
          stop(sprintf("[%s] R CMD INSTALL --preclean failed", mut$id))
        }
        fresh <- checkFreshness(root, lib)
        if (!fresh$ok) {
          cat(paste(fresh$output, collapse = "\n"), "\n")
          stop(sprintf(
            "[%s] build-freshness guard failed - stale install",
            mut$id
          ))
        }
        result <- runEntry(mut, root, lib)
        for (k in seq_along(result$killerResults)) {
          kr <- result$killerResults[[k]]
          how <- if (kr$pass) "clean (exit 0)" else "CAUGHT (nonzero exit)"
          cat(sprintf(
            "[%s] killer %s: %s\n",
            mut$id,
            paste(kr$argv, collapse = " "),
            how
          ))
          cat(paste(" ", tail(kr$output, 15L)), sep = "\n")
          if (nzchar(killerLogDir)) {
            writeLines(
              c(paste(kr$argv, collapse = " "), how, kr$output),
              file.path(killerLogDir, sprintf("%s-killer%d.log", mut$id, k))
            )
          }
        }
        verdict <- if (result$anyCaught) "KILLED" else "SURVIVED"
        tag <- if (result$good) {
          "(as expected)"
        } else {
          "<- UNEXPECTED, this is news"
        }
        cat(sprintf("[%s] %s: %s %s\n", mut$id, mut$class, verdict, tag))
        result$good
      },
      error = function(e) {
        cat(sprintf("[%s] ERROR: %s\n", mut$id, conditionMessage(e)))
        FALSE
      }
    )
    unlink(root, recursive = TRUE, force = TRUE)
    overallOk <- overallOk && entryOk
    if (!entryOk && !keepGoing) {
      cat(sprintf("\nstopping at %s (no --keep-going)\n", mut$id))
      break
    }
  }
  cat(sprintf("\nmutation-battery: %s\n", if (overallOk) "PASS" else "FAIL"))
  if (overallOk) 0L else 1L
}

## ---- entry point ---------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
keepGoing <- "--keep-going" %in% args
args <- setdiff(args, "--keep-going")
mode <- if (length(args) >= 1L) args[[1L]] else ""

status <- if (mode == "list") {
  modeList(mutations)
} else if (mode == "verify-anchors") {
  modeVerifyAnchors(mutations)
} else if (mode == "run") {
  selector <- if (length(args) >= 2L) args[[2L]] else "all"
  ids <- if (identical(selector, "all")) {
    names(mutations)
  } else {
    strsplit(selector, ",", fixed = TRUE)[[1L]]
  }
  unknown <- setdiff(ids, names(mutations))
  if (length(unknown) > 0L) {
    stop("unknown mutation id(s): ", paste(unknown, collapse = ", "))
  }
  modeRun(mutations[ids], keepGoing)
} else {
  cat(
    "usage: mutation-battery.R list | verify-anchors | run all|id[,id...] [--keep-going]\n"
  )
  2L
}
quit(status = as.integer(status))
