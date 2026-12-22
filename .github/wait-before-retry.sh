#!/usr/bin/env bash
# Run between a setup-r step that did not succeed and its retry, on a CI
# runner only: it ends processes and configures packages as root.
#
# A step that hits its time limit leaves its apt-get running, since that one
# runs as root; it keeps the package locks and the retry then stops at once.
# On Linux, give it two minutes to finish, end it if it has not, and repair
# what it left half installed. Always exits 0: a failure here would skip the
# retry.

echo "waiting 30 seconds before the retry"
sleep 30

if [ "${RUNNER_OS:-}" != "Linux" ]; then
  exit 0
fi

locks=(
  /var/lib/dpkg/lock-frontend
  /var/lib/dpkg/lock
  /var/lib/apt/lists/lock
  /var/cache/apt/archives/lock
)

# process ids holding a package lock, one per line
holders() {
  if command -v fuser > /dev/null; then
    sudo fuser "${locks[@]}" 2> /dev/null | tr -s ' ' '\n' | grep . | sort -u
  else
    pgrep -x 'apt-get|dpkg'
  fi
}

show() {
  local pid
  for pid in $1; do
    ps -o pid=,etime=,args= -p "$pid"
  done
}

waited=0
pids=$(holders)
while [ -n "$pids" ] && [ "$waited" -lt 120 ]; do
  echo "package lock still held after ${waited} seconds by:"
  show "$pids"
  sleep 10
  waited=$((waited + 10))
  pids=$(holders)
done

if [ -z "$pids" ]; then
  echo "package locks are free after ${waited} seconds"
else
  echo "package lock still held after ${waited} seconds; ending:"
  show "$pids"
  # shellcheck disable=SC2086 # one argument per process id
  sudo kill $pids
  sleep 10
  pids=$(holders)
  if [ -n "$pids" ]; then
    echo "still running; ending by force:"
    show "$pids"
    # shellcheck disable=SC2086
    sudo kill -9 $pids
    sleep 5
    pids=$(holders)
    if [ -n "$pids" ]; then
      echo "package lock still held; the retry is likely to fail:"
      show "$pids"
    fi
  fi
fi

echo "running dpkg --configure -a"
if sudo DEBIAN_FRONTEND=noninteractive timeout 180 dpkg --configure -a; then
  echo "dpkg --configure -a succeeded"
else
  echo "dpkg --configure -a failed with status $?; retrying anyway"
fi
exit 0
