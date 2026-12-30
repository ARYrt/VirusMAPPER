#!/bin/sh
# Opens VirusMAPPER's window on Linux and macOS:   sh start.sh
cd "$(dirname "$0")" || exit 1
if ! command -v python3 >/dev/null 2>&1; then
  echo "Python is not installed. Get it from https://www.python.org/downloads/ and start this again."
  exit 1
fi
exec python3 packaging/start.py "$@"
