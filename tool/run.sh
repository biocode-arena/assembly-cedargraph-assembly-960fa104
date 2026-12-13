#!/bin/sh
set -eu
HERE=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ ! -x "$HERE/assembler" ]; then
  "$HERE/build.sh"
fi
exec "$HERE/assembler" "$@"
