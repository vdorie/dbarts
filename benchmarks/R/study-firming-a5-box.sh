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
# or, detached, start <library> <run directory> <queue> <C3 workers> <other
# workers>, and status <run directory> <queue> for its progress.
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

# Claims live under claims-<session>, so a run stopped part way resumes
# under a new session: every job without a fit is claimed again, and the
# harness skips a job whose fit exists. Nothing is deleted.
worker() {
  lib=$1
  run=$2
  queue=$3
  session=${SFA5_SESSION:-1}
  # a smoke writes under <run directory>/smoke, as the harness does
  out=$run
  if [ "${SFA5_SIZE:-full}" = smoke ]; then
    out=$run/smoke
  fi
  mkdir -p "$out/logs" "$out/claims-$session"
  while read -r action rest; do
    name=$(echo "$action $rest" | tr ' /' '--')
    mkdir "$out/claims-$session/$name" 2>/dev/null || continue
    start=$(date +%s)
    status=0
    SFA5_RUN=$run R_LIBS=$lib Rscript "$harness" $action $rest \
      > "$out/logs/$name.log" 2>&1 || status=$?
    echo "$(date +%H:%M:%S) $name exit $status $(($(date +%s) - start)) s"
  done < "$queue"
  echo "worker done"
}

# Runs one queue to its end with <first> workers that take its C3 jobs
# first (C3 holds about 1.1 GB a job, so their number bounds its memory)
# and <rest> workers that take the others; the C3 workers then join the
# rest. Start it detached; status.txt records each session's start and end.
start() {
  lib=$1
  run=$2
  queue=$3
  first=$4
  rest=$5
  session=$(date +%Y%m%d%H%M%S)
  base=$(basename "$queue" .txt)
  grep '^job C3 ' "$queue" > "$run/$base-c3.txt" || true
  grep -v '^job C3 ' "$queue" > "$run/$base-rest.txt" || true
  echo "session $session $base start $(date '+%F %T') workers $first + $rest" \
    >> "$run/status.txt"
  i=0
  while [ "$i" -lt "$first" ]; do
    (
      SFA5_SESSION=$session worker "$lib" "$run" "$run/$base-c3.txt"
      SFA5_SESSION=$session worker "$lib" "$run" "$run/$base-rest.txt"
    ) >> "$run/workers-$session.log" 2>&1 &
    i=$((i + 1))
  done
  i=0
  while [ "$i" -lt "$rest" ]; do
    SFA5_SESSION=$session worker "$lib" "$run" "$run/$base-rest.txt" \
      >> "$run/workers-$session.log" 2>&1 &
    i=$((i + 1))
  done
  wait
  echo "session $session $base end $(date '+%F %T')" >> "$run/status.txt"
}

# Fits present against a queue's jobs.
status() {
  run=$1
  queue=$2
  total=0
  found=0
  while read -r action component cell rep; do
    total=$((total + 1))
    fit=$(printf '%s/fits/%s/%s/rep-%03d.rds' "$run" "$component" "$cell" "$rep")
    if [ -f "$fit" ]; then
      found=$((found + 1))
    fi
  done < "$queue"
  echo "$(basename "$queue"): $found of $total fits"
}

command=$1
shift
case "$command" in
  build) build "$@" ;;
  worker) worker "$@" ;;
  start) start "$@" ;;
  status) status "$@" ;;
  *)
    echo "unknown command $command" >&2
    exit 2
    ;;
esac
