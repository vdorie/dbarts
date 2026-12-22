#!/usr/bin/env bash
# Runs a list of commands, as many at once as the machine has cores, starting
# them in the order listed (put the longest first).
#
#   bash .github/run-parallel.sh [-j <at once>] <list file>
#
# A line of the list is a name, a tab and a shell command; blank lines are
# skipped. Each command's output, both streams, is printed whole when it ends,
# grouped under its name, and a table of minutes follows at the end. Exits 0
# only when every command listed ran and exited 0: a failure, an end by a
# signal, a command that left no status and an empty list are each an
# ::error:: line and exit 1; a bad call exits 2.
#
# The commands share the checkout, so none may write a file another reads. Each
# gets a port of its own for parallel's worker processes, and an OpenBLAS that
# keeps to one thread, since the commands already fill the machine. A command
# runs in the background, where the shell has it ignore SIGINT, so a test that
# needs a real interrupt signal must not run under this script.

usage() {
  echo "usage: run-parallel.sh [-j <at once>] <list file>" >&2
  exit 2
}

jobs=$(nproc 2> /dev/null || sysctl -n hw.ncpu)
while getopts j: opt; do
  case $opt in
    j) jobs=$OPTARG ;;
    *) usage ;;
  esac
done
shift $((OPTIND - 1))
case $jobs in '' | *[!0-9]* | 0) usage ;; esac
[ $# -eq 1 ] && [ -r "$1" ] || usage

tab=$(printf '\t')
names=()
commands=()
while IFS= read -r line || [ -n "$line" ]; do
  case $line in
    "$tab"* | *"$tab") echo "::error::not a name, a tab and a command: $line"; exit 2 ;;
    *"$tab"*) ;;
    *[![:space:]]*) echo "::error::not a name, a tab and a command: $line"; exit 2 ;;
    *) continue ;;
  esac
  names+=("${line%%"$tab"*}")
  commands+=("${line#*"$tab"}")
done < "$1"
total=${#names[@]}
if [ "$total" -eq 0 ]; then
  echo "::error::no command listed, so nothing was checked"
  exit 1
fi

dir=$(mktemp -d) || exit 2
pids=()
started=()
verdicts=()
minutes=()
next=0
finished=0
failed=0

fail() {
  # GitHub reads %25 back as a percent sign
  echo "::error::${1//%/%25}"
  failed=$((failed + 1))
}

# a command's output, which may lack a last newline, under its name
show() {
  echo "::group::${names[$1]}: $2"
  cat "$dir/$1.log"
  echo
  echo "::endgroup::"
}

# the job hit its time limit: show how far the unfinished commands came
interrupted() {
  local i
  for ((i = 0; i < next; i++)); do
    if [ -z "${verdicts[$i]}" ]; then
      show "$i" "unfinished"
      fail "${names[$i]} was still running when the run was stopped"
    fi
  done
  exit 1
}
trap interrupted INT TERM

start() {
  local i=$1
  : > "$dir/$i.log"
  started[i]=$SECONDS
  verdicts[i]=
  echo "started ${names[$i]}"
  (
    trap - INT TERM
    OPENBLAS_NUM_THREADS=1 R_PARALLEL_PORT=$((11000 + i)) bash -c "${commands[$i]}" \
      < /dev/null > "$dir/$i.log" 2>&1
    # moved into place, so that a status is never read half written
    echo $? > "$dir/$i.new" && mv "$dir/$i.new" "$dir/$i.status"
  ) &
  pids[i]=$!
}

finish() {
  local i=$1 status verdict
  minutes[i]=$(awk -v s=$((SECONDS - started[i])) 'BEGIN { printf "%.1f", s / 60 }')
  status=$(cat "$dir/$i.status" 2> /dev/null)
  case $status in
    0) verdict=PASS ;;
    '') verdict="FAILED (left no status)" ;;
    127) verdict="FAILED (command not found, status 127)" ;;
    *)
      verdict="FAILED (status $status)"
      if [ "$status" -gt 128 ]; then
        verdict="FAILED (ended by signal $(kill -l $((status - 128)) 2> /dev/null), status $status)"
      fi
      ;;
  esac
  verdicts[i]=$verdict
  finished=$((finished + 1))
  show "$i" "$verdict"
  if [ "$verdict" = PASS ]; then
    echo "PASS ${names[$i]}"
  else
    fail "${names[$i]} $verdict"
  fi
}

echo "$total commands, $jobs at once"
while [ "$finished" -lt "$total" ]; do
  running=0
  for ((i = 0; i < next; i++)); do
    if [ -n "${verdicts[$i]}" ]; then continue; fi
    # a process that is gone wrote its status, if it was going to, before it
    # went: look for the process first
    if kill -0 "${pids[$i]}" 2> /dev/null && [ ! -e "$dir/$i.status" ]; then
      running=$((running + 1))
    else
      finish "$i"
    fi
  done
  while [ "$running" -lt "$jobs" ] && [ "$next" -lt "$total" ]; do
    start "$next"
    next=$((next + 1))
    running=$((running + 1))
  done
  sleep 1
done

echo
echo "minutes  result"
passed=0
for ((i = 0; i < total; i++)); do
  if [ "${verdicts[$i]:-}" = PASS ]; then passed=$((passed + 1)); fi
  printf '%7s  %s: %s\n' "${minutes[$i]:-}" "${names[$i]}" "${verdicts[$i]:-never ran}"
done
echo "$passed of $total passed in $((SECONDS / 60)) minutes"
if [ "$passed" -ne "$total" ] || [ "$failed" -ne 0 ]; then
  exit 1
fi
