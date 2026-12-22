#!/usr/bin/env bash
# Whether this checkout draws what another commit draws, bit for bit, both
# built and run on this machine.
#
#   compare-draws.sh build <commit> <dir>   the reference builds of <commit>
#                                           and of HEAD, into <dir>
#   compare-draws.sh compare <dir>          the three equivalence harnesses on
#                                           both, and the verdict
#   compare-draws.sh baseline <harness>     the file this checkout's MANIFEST
#                                           calls current for a harness
#
# Bits differ between machines and compilers, so the recorded baselines, made on
# a Mac, decide only which scenarios may differ: those whose recorded values
# differ between the two commits. compare-draws.R holds the rules. Each build
# runs its own commit's harnesses, since a harness may use what only its own
# package has. equivalence.R takes the first 2 of its 20 seeds, at full length:
# of 13 planted changes 2 seeds caught 12, and the last got past 20 as well.
#
# Exit status: 0 no draws moved but where a baseline was recorded again; 1 they
# did, or a build or a run failed; 2 usage.

set -eu

usage() {
  echo "usage: compare-draws.sh build <commit> <dir> | compare <dir> | baseline <harness>" >&2
  exit 2
}

here=$(cd "$(dirname "$0")" && pwd)
harnesses="equivalence bcf-equivalence multinomial-equivalence"

# install <side>: the reference build of <dir>/<side> into <dir>/lib-<side>
install() {
  mkdir "$dir/lib-$1"
  R CMD INSTALL --preclean --configure-args=--enable-reference-build \
    --library="$dir/lib-$1" "$dir/$1"
  R_LIBS="$dir/lib-$1" Rscript -e '
    info <- dbarts:::buildInfo()
    str(info)
    stopifnot(info$mode == "reference", info$fp.contract == "on")
  '
}

# record <side> <harness> <out>: that commit's harness on its own build
record() {
  if [ "$2" = equivalence ]; then set -- "$@" --seeds=2; fi
  R_LIBS="$dir/lib-$1" Rscript "$dir/$1/benchmarks/R/$2.R" record \
    "$dir/$3.rds" "${@:4}"
}

# baseline <tree> <harness>: the file that tree's MANIFEST calls current
baseline() {
  file=$(awk -v h="$2" '$2 == "current" && $1 ~ "^" h "-[0-9a-f]+[.]rds$" {
    print $1; n++ } END { exit n != 1 }' "$1/benchmarks/baselines/MANIFEST") ||
    { echo "::error::$1: the MANIFEST does not name one current $2 file" >&2; exit 1; }
  echo "$1/benchmarks/baselines/$file"
}

case "${1-}" in
  build)
    [ $# -eq 3 ] || usage
    mkdir -p "$3"
    dir=$(cd "$3" && pwd)
    for side in base head; do
      commit=HEAD
      if [ $side = base ]; then commit=$2; fi
      echo "::group::$side: $(git log -1 --format='%h %s' "$commit")"
      mkdir "$dir/$side"
      git archive --format=tar "$commit" | tar -x -C "$dir/$side"
      install $side
      echo "::endgroup::"
    done
    ;;
  compare)
    [ $# -eq 2 ] || usage
    dir=$(cd "$2" && pwd)
    fail=0
    for h in $harnesses; do
      echo "::group::$h: runs"
      record base "$h" "$h-base"
      record head "$h" "$h-head"
      echo "::endgroup::"
      old=$(baseline "$dir/base" "$h")
      new=$(baseline "$dir/head" "$h")
      status=0
      Rscript "$here/compare-draws.R" "$dir/$h" "$old" "$new" || status=$?
      # 3: draws moved that should not have, unless the base cannot repeat
      # itself here, which a second run of it tells
      if [ $status -eq 3 ]; then
        echo "::group::$h: the base commit once more"
        record base "$h" "$h-again"
        echo "::endgroup::"
        Rscript "$here/compare-draws.R" "$dir/$h" "$old" "$new" \
          "$dir/$h-again.rds" || fail=1
      elif [ $status -ne 0 ]; then
        fail=1
      fi
    done
    exit $fail
    ;;
  baseline)
    [ $# -eq 2 ] || usage
    baseline . "$2"
    ;;
  *) usage ;;
esac
