#!/usr/bin/env bash
# Runs one shard of the test files under valgrind and checks its log:
#
#   LIST=<file or empty> bash .github/valgrind-shard.sh <shard> <shards>
#
# test-shard.R says what a shard is and reads LIST. Run from the checkout.

set -eo pipefail
export SHARD=$1 SHARDS=$2
log=valgrind-tests-$SHARD.log

# -d valgrind wraps the R binary itself, not the package under test.
# VALGRIND_OPTS replaces the image's (--track-origins=yes
# --leak-check=full) to count only definite and indirect leaks as
# errors: valgrind's default also counts possible ones, which forked
# workers (parallel's mclapply) report from R's own and glibc's
# allocations - thread-local storage, gettext, setenv. Every leak record
# is still printed, and memory errors (invalid reads and writes,
# uninitialized use, mismatched frees) count as before. A possible leak
# this package allocated is caught by the guard below instead: a
# possibly-lost record fails when its allocation site is package code.
# The allocation site is the first frame below the allocator that is
# neither a further allocator (ld.so's calloc, say) nor libstdc++
# template code inlined into its caller, so a block allocated inside
# glibc or R passes even with a package frame further up the stack
# (gettext's cache under the interrupt poll, a thread's TLS under
# pthread_create). --fullpath-after prints this package's sources as
# src/..., which tells a frame of ours from R's own src/main.
export VALGRIND_OPTS="--track-origins=yes --leak-check=full \
  --errors-for-leak-kinds=definite,indirect --fullpath-after=$PWD/"

# the script reaches R through a pipe: read from a file, by -e or
# -f alike, lines after a forked child's exit under valgrind ran
# again (a test of one mclapply printed its last line twice), and
# a pipe cannot be read twice
cat .github/test-shard.R | R -d valgrind --vanilla 2>&1 | tee "$log"

# a log valgrind never wrote to would pass every check below
if ! grep -q "ERROR SUMMARY:" "$log"; then
  echo "::error::the log holds no valgrind summary"; exit 1
fi
# a possibly-lost record allocated by package code (see above);
# records are per process, and a record ends at that process's
# blank line. awk exits 0 on a finding and 1 on none; any other
# status is a guard that did not run, and fails too
rc=0
awk '
  function finish(p) {
    if (pkg[p]) { print head[p]; found = 1 }
    open[p] = 0
  }
  { if (!match($0, /==[0-9]+==/)) next
    pid = substr($0, RSTART, RLENGTH) }
  /are possibly lost in loss record/ {
    open[pid] = 1; head[pid] = $0
    pkg[pid] = 0; frames[pid] = 0; decided[pid] = 0
    next
  }
  !open[pid] { next }
  $0 ~ (pid " *$") { finish(pid); next }
  !/ (at|by) 0x[0-9A-Fa-f]+: / || decided[pid] { next }
  # the first frame is the allocator valgrind replaces
  frames[pid]++ == 0 { next }
  /: (malloc|calloc|realloc|memalign|posix_memalign|aligned_alloc) [(]/ { next }
  /: operator new/ || /\/c[+][+]\// || /libstdc[+][+]/ { next }
  { decided[pid] = 1; pkg[pid] = /dbarts[.]so/ || /[(]src\// }
  END { for (p in open) if (open[p]) finish(p); exit !found }
' "$log" || rc=$?
if [ "$rc" -eq 0 ]; then
  echo "::error::a possibly-lost block was allocated by dbarts"; exit 1
elif [ "$rc" -ne 1 ]; then
  echo "::error::the possibly-lost guard did not run"; exit 1
fi
# --errors-for-leak-kinds folds definitely/indirectly-lost blocks
# into the error count, so a nonzero ERROR SUMMARY covers both
# memory-access errors and those leaks
if grep -Eq "ERROR SUMMARY: [1-9]" "$log"; then
  echo "::error::valgrind reported a finding"; exit 1
fi
