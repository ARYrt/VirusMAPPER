#!/usr/bin/env bash
# Stop everything now: the same function the budget calls. ./start.sh undoes it.
# Runs in progress are cancelled and uploads are deleted.
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"
need aws
require_beta
answer=$(mktemp)
trap 'rm -f "$answer"' EXIT
if invoke_stop "$answer"; then
  cat "$answer"; echo
  echo "Stopped."
else
  cat "$answer" >&2; echo >&2
  die "the stop did not finish. Run it again; every step is safe to repeat."
fi
