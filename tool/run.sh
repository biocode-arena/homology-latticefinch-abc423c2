#!/bin/sh
set -eu
root=$(dirname "$0")
if [ ! -x "$root/latticefinch" ]; then
    "$root/build.sh"
fi
exec "$root/latticefinch" "$@"
