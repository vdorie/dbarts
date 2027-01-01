#!/bin/sh
# What an agent runs on the laptop, once, on the commit it reports:
#
#   tools/local-checks.sh <library>
#
# Checks first that the R files are formatted (air), that those the branch
# changed have no lint (lintr), that each planted fault of the mutation battery
# still finds its line (anchors), that the engine's sources hold what makes a
# second loop only where they may (shapes), that the documents' links and
# citations hold (docs) and that the help pages list the arguments the functions
# take, each once (rd), and stops at the first that fails.
# Then installs the package into <library>, an absolute path, and runs the whole
# R suite and, when their code differs from where the branch left origin/main,
# the C++ tests as cpp-tests.yaml has them, side by side. Each part's output is
# in <library>-<part>.log, that of the first six on the terminal. The last line
# names the parts that ran in parentheses: "local-checks PASS <sha> (air, lintr,
# anchors, shapes, docs, rd, suite, cpp)", exit 0, or "local-checks FAIL <sha>
# (air, lintr, anchors, shapes, docs, rd, suite): <what failed>", exit 1. Exit 2
# is a refusal to start.

refuse() { echo "local-checks: $1" >&2; exit 2; }
state() { git rev-parse HEAD; git status --porcelain; }

case $1 in
  *:*) refuse "R cannot use a library with a colon in its path" ;;
  /*) lib=$1 ;;
  *) refuse "give the library as an absolute path" ;;
esac
cd "$(dirname "$0")/.." || exit 2
sha=$(git rev-parse HEAD) && base=$(git merge-base origin/main HEAD) || exit 2
[ "$(state)" = "$sha" ] || refuse "commit your changes first"
mkdir -p "$lib" || exit 2
R_LIBS= Rscript -e 'q(status = normalizePath(commandArgs(TRUE)) %in% .libPaths())' "$lib" ||
  refuse "$lib is R's own or the user library"

for part in install suite cpp; do : > "$lib-$part.log"; done
export MAKEFLAGS=-j2
failed=
suite=
ran=
# checks that take seconds, four of them lint.yaml's
if command -v air > /dev/null; then
  ran=air
  air format --check . >&2 || {
    echo "local-checks FAIL $sha ($ran): air, run 'air format .'"; exit 1; }
else
  echo "local-checks: air is not installed, so the R files' format was not checked"
fi
if Rscript -e 'q(status = !requireNamespace("lintr", quietly = TRUE))'; then
  ran="${ran:+$ran, }lintr"
  # the directories lint_package() reads. The lint that resolves names reads the
  # installed package, which here is not this tree's, so it is left to GitHub
  Rscript -e '
    files <- system2("git", c("diff", "--name-only", "--diff-filter=d",
      commandArgs(TRUE), "HEAD", "--", shQuote(paste0(c("R", "inst", "tests"), "/*.R"))),
      stdout = TRUE)
    lints <- unlist(lapply(files, lintr::lint), recursive = FALSE)
    lints <- Filter(function(l) l$linter != "object_usage_linter", lints)
    for (l in lints) cat(l$filename, ":", l$line_number, ": ", l$message, "\n", sep = "")
    q(status = length(lints) > 0L)' "$base" >&2 || {
    echo "local-checks FAIL $sha ($ran): lintr"; exit 1; }
else
  echo "local-checks: lintr is not installed, so the R files were not linted"
fi
ran="${ran:+$ran, }anchors"
Rscript benchmarks/R/mutation-battery.R verify-anchors > "$lib-anchors.log" 2>&1 || {
  grep -v ' OK ' "$lib-anchors.log" >&2
  echo "local-checks FAIL $sha ($ran): anchors"; exit 1; }
ran="$ran, shapes"
Rscript tools/check-engine-shapes.R . >&2 || {
  echo "local-checks FAIL $sha ($ran): shapes"; exit 1; }
ran="$ran, docs"
Rscript tools/check-doc-freshness.R . >&2 || {
  echo "local-checks FAIL $sha ($ran): docs"; exit 1; }
ran="$ran, rd"
# what R CMD check says of the help's usage and arguments
Rscript -e 'x <- tools::checkDocFiles(dir = "."); print(x)
  q(status = length(x) > 0L)' >&2 || {
  echo "local-checks FAIL $sha ($ran): rd"; exit 1; }
R CMD INSTALL --preclean -l "$lib" . > "$lib-install.log" 2>&1 || failed=" install"
# after a failed install the suite would test an older one
if [ -z "$failed" ]; then
  R_LIBS=$lib CI=true Rscript tests/tinytest.R > "$lib-suite.log" 2>&1 &
  suite=$!
  ran="${ran:+$ran, }suite"
fi
# configure writes headers that the C++ tests read
if ! git diff --quiet "$base" HEAD -- src inst/include standalone tests/cpp \
  configure configure.ac tools/m4 tools/build-aux; then
  ran="${ran:+$ran, }cpp"
  # one job, since the suite has the other core
  (export MAKEFLAGS=-j1; cd tests/cpp && make && ./test_bartcore 3 && ./test_bartcore cells && make launcher-check) > "$lib-cpp.log" 2>&1 || failed="$failed cpp"
fi
{ [ -n "$suite" ] && wait "$suite"; } || failed="$failed suite"
[ "$(state)" = "$sha" ] || failed="$failed tree-changed"

[ -z "$failed" ] || { echo "local-checks FAIL $sha (${ran:-no tests}):$failed"; exit 1; }
echo "local-checks PASS $sha ($ran)"
