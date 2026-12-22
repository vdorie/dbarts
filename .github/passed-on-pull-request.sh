#!/usr/bin/env bash
# Writes passed=true to $GITHUB_OUTPUT when the workflow this runs in already
# passed on a pull request at this exact commit, and passed=false otherwise.
#
# A push to main is a fast-forward to a pull request's head, so main already
# held no commit the head lacked, the merge commit the pull request tested had
# the head's own tree, and the head's results are main's. A commit made any
# other way (a squash, a merge) has an id no pull request ran on.
#
# It says true only for a run of this workflow file, on this commit, by the
# pull_request event, that ended in success. Anything else, an error or an
# answer it cannot read included, is false, and everything runs. Always exits 0.
#
# Reads GITHUB_WORKFLOW_REF, GITHUB_REPOSITORY and GITHUB_SHA, which GitHub
# sets, and GH_TOKEN.

answer() {
  echo "$2"
  echo "passed=$1" >> "${GITHUB_OUTPUT:-/dev/stdout}"
  exit 0
}

# owner/repo/.github/workflows/<file>@<ref>
file=${GITHUB_WORKFLOW_REF%%@*}
file=${file##*/}
case $file in
  *.yaml | *.yml) ;;
  *) answer false "cannot tell which workflow this is; everything runs" ;;
esac
case $GITHUB_SHA in
  '' | *[!0-9a-f]*) answer false "no commit id; everything runs" ;;
esac
if [ "${#GITHUB_SHA}" -ne 40 ]; then
  answer false "no full commit id; everything runs"
fi

# the filters are in the address and checked again on what comes back
found=$(gh api --method GET \
  "repos/$GITHUB_REPOSITORY/actions/workflows/$file/runs" \
  -f head_sha="$GITHUB_SHA" -f event=pull_request -f status=success \
  --jq "[.workflow_runs[] | select(.head_sha == \"$GITHUB_SHA\"
         and .event == \"pull_request\" and .status == \"completed\"
         and .conclusion == \"success\"
         and .path == \".github/workflows/$file\")][0].html_url // empty") ||
  answer false "GitHub did not answer; everything runs"

case $found in
  https://*) answer true "$file passed on this commit already: $found" ;;
  *) answer false "$file has not passed on this commit in a pull request; everything runs" ;;
esac
