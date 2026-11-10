#!/bin/sh
# Study A5 of study firming on a run machine (docs/plans/study-firming.md).
# Copy this file and study-firming-a5.R into one directory, then:
#
#   study-firming-a5-box.sh build <source tarball of main> <library>
#   SFA5_RUN=<run directory> R_LIBS=<library> Rscript study-firming-a5.R fetch
#   SFA5_RUN=<run directory> R_LIBS=<library> Rscript study-firming-a5.R check
#   SFA5_RUN=<run directory> R_LIBS=<library> Rscript study-firming-a5.R queue 1
#   study-firming-a5-box.sh worker <library> <run directory> <queue>
#
# with one worker a core (each single-threaded), started in parallel. A C3
# job peaks near 1.1 GB and the others near 0.5 GB, so a machine with 7 GB
# takes at most 4 workers while C3 runs. A smoke sets SFA5_SIZE=smoke on
# every line and finds its queue under <run directory>/smoke. build installs
# dbarts in shipped mode from a fresh tree of the tarball, the one library
# every arm runs on. Workers claim queue lines by an atomic mkdir, so several
# split one queue without running a job twice; a job whose fit exists is
# skipped.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
harness=$here/study-firming-a5.R

build() {
  tarball=$1
  lib=$2
  mkdir -p "$lib"
  tree=$(mktemp -d)
  tar -xzf "$tarball" -C "$tree"
  R CMD INSTALL --preclean -l "$lib" "$tree"
  R_LIBS=$lib Rscript -e 'stopifnot(dbarts:::buildInfo()$mode == "shipped")'
  echo "built; the source tree $tree is no longer needed"
}

worker() {
  lib=$1
  run=$2
  queue=$3
  # a smoke writes under <run directory>/smoke, as the harness does
  out=$run
  if [ "${SFA5_SIZE:-full}" = smoke ]; then
    out=$run/smoke
  fi
  mkdir -p "$out/logs" "$out/claims"
  while read -r action rest; do
    name=$(echo "$action $rest" | tr ' /' '--')
    mkdir "$out/claims/$name" 2>/dev/null || continue
    start=$(date +%s)
    status=0
    SFA5_RUN=$run R_LIBS=$lib Rscript "$harness" $action $rest \
      > "$out/logs/$name.log" 2>&1 || status=$?
    echo "$(date +%H:%M:%S) $name exit $status $(($(date +%s) - start)) s"
  done < "$queue"
  echo "worker done"
}

command=$1
shift
case "$command" in
  build) build "$@" ;;
  worker) worker "$@" ;;
  *)
    echo "unknown command $command" >&2
    exit 2
    ;;
esac
