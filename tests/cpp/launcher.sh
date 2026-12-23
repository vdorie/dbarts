#!/bin/sh
# test_bartcore: compiles what the suite named needs, with the flags of the last
# make, then becomes the program that runs it. make decides what is out of date
# at each start. Exit code 2 where it does not compile or no suite has the name,
# otherwise the program's own.

here=$(dirname "$0")

# main.cpp takes a suite by the start of its name, and a suite's file is named
# after it. No name, one that several files share or a slow suite's, which is no
# file's, takes the program of every suite, as several names do. A name no suite
# has needs only main()'s refusal, so it takes a program that is quick to compile.
suite=
for argument; do
  case $argument in "" | *[!0-9]*) suite=${suite:+slow-}${argument:-none} ;; esac
done
file=$(cd "$here" && ls test_"$suite"*.cpp 2>/dev/null)
case $suite:$file in
  slow-* | *.cpp*.cpp) program=suite-all ;;
  *.cpp) program=${file#test_} program=suite-${program%.cpp} ;;
  *) program=suite-nmath ;;
esac

# one build here at a time, and no change of flags during one (the Makefile's
# build-flags). The lock must last as long as the compile, so make inherits the
# open file that holds it: a make left behind when this script is cut short
# still has it.
exec 9< "$here/launcher.sh" || exit 2
perl "$here/lock.pl" <&9 || exit 2
MAKEFLAGS=${MAKEFLAGS:--j2} make -C "$here" BUILT=1 $program >&2 || {
  echo "test_bartcore: $program did not compile; no test was run" >&2
  exit 2
}
exec 9<&-

exec "$here/$program" "$@"
