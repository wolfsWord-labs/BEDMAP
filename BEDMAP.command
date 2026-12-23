#!/bin/sh
# macOS: double-click in Finder to open the BEDMAP window (the Terminal window that opens with it can be minimised).
exec sh "$(dirname "$0")/BEDMAP.sh" "$@"
