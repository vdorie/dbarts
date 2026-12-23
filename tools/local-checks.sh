#!/bin/sh
# What an agent runs on the laptop, once, on the commit it reports:
#
#   tools/local-checks.sh <library>
#
# Installs the package into <library>, an absolute path, and runs the whole R
# suite and, when their code differs from where the branch left origin/main, the
# C++ tests as cpp-tests.yaml has them, side by side. Each part's output is in
# <library>-<part>.log. The last line names the parts that ran in parentheses:
# "local-checks PASS <sha> (suite, cpp)", exit 0, or "local-checks FAIL <sha>
# (suite): <what failed>", exit 1. Exit 2 is a refusal to start.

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
R CMD INSTALL --preclean -l "$lib" . > "$lib-install.log" 2>&1 || failed=" install"
# after a failed install the suite would test an older one
if [ -z "$failed" ]; then
  R_LIBS=$lib CI=true Rscript tests/tinytest.R > "$lib-suite.log" 2>&1 &
  suite=$!
  ran=suite
fi
# configure writes headers that the C++ tests read
if ! git diff --quiet "$base" HEAD -- src inst/include standalone tests/cpp \
  configure configure.ac tools/m4 tools/build-aux; then
  ran="${ran:+$ran, }cpp"
  # one job, since the suite has the other core
  (export MAKEFLAGS=-j1; cd tests/cpp && make && ./test_bartcore 3 && ./test_bartcore pgdensity &&
    make launcher-check) > "$lib-cpp.log" 2>&1 || failed="$failed cpp"
fi
{ [ -n "$suite" ] && wait "$suite"; } || failed="$failed suite"
[ "$(state)" = "$sha" ] || failed="$failed tree-changed"

[ -z "$failed" ] || { echo "local-checks FAIL $sha (${ran:-no tests}):$failed"; exit 1; }
echo "local-checks PASS $sha ($ran)"
