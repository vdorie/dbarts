#!/usr/bin/env bash
# What the leak job of cpp-tests.yaml runs at once, for run-parallel.sh: a
# process a line, its name, a tab and its command. Fails unless the lists below
# are the suites of the test program, each once but for the slow ones, which
# run only when named. The pull request's job runs it for that check alone,
# since the leak job itself runs at night.
#
#   cpp-leak-suites.sh <program>    suite-all, or test_bartcore

set -eu

program=$1

# The suites in `together` go on with the random stream the one before left, so
# they share a process; each of the others has a stream of its own. So every
# test draws what it draws in one run of them all. The longest start first.
together="data tree scan grow moves interaction model sampler shape capi state fuzz"
alone="pgdensity pgfreed ensemble pgdraw dart pgstep monotone alloc pgrows level_shift
  frequency marks capabilities sweep_check rowpass rowtest treefits leafmap
  bridge_core fit_draws response_facts nmath pgunit exponential normal gammarows
  gammablock tree_rows byte_scan"

# the program lists its suites when given a name that is no suite's
said=$("$program" none 2>&1 || true)
all=$(echo "$said" | sed -n 's/^the suites are: //p' | tr ' ' '\n' |
  sed '/^slow-/d; /^$/d' | sort)
if [ -z "$all" ]; then
  echo "$said" >&2
  echo "::error::the test program did not list its suites; what it printed is above" >&2
  exit 1
fi
listed=$(printf '%s\n' $together $alone | sort)
if [ "$listed" != "$all" ]; then
  echo "::error::$0 does not list each suite once; it is off by:" \
    $(printf '%s\n%s\n' "$listed" "$all" | sort | uniq -c | awk '$1 != 2 { print $2 }') >&2
  exit 1
fi

printf '%s\t%s 3 %s\n' "data to fuzz" "$program" "$together"
for suite in $alone; do printf '%s\t%s 3 %s\n' "$suite" "$program" "$suite"; done
