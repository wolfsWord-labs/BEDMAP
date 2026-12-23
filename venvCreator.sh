#!/bin/sh
# Sets up one virtual environment, .venv, in the folder that holds BEDMAP and BEDROCK side by side, with the packages
# of both; their starters find it there.  Run it again to update the packages.  Not needed with your own environment
# or a Python chosen in the window.  On macOS, venvCreator.command does the same from a double-click in Finder.
cd "$(dirname "$0")/.." || exit 1

PY=
for name in python3 python; do
    candidate=$(command -v "$name") || continue
    if "$candidate" -c 'import sys; sys.exit(sys.version_info < (3, 11))' 2>/dev/null; then PY=$candidate; break; fi
done
if [ -z "$PY" ]; then
    echo "No Python 3.11 or newer was found. Install it (https://www.python.org/downloads/) and run this again."
    exit 1
fi
if ! "$PY" -c 'import tkinter' >/dev/null 2>&1; then
    echo "$PY has no tkinter, which the windows need:"
    echo "  Debian/Ubuntu          : sudo apt install python3-tk"
    echo "  Fedora                 : sudo dnf install python3-tkinter"
    echo "  macOS, Homebrew Python : brew install python-tk"
    echo "  macOS, otherwise       : use the installer from python.org"
    exit 1
fi
if [ ! -x .venv/bin/python ]; then
    # Removed again on failure only if it is new: a .venv that was already there is left alone.
    made=; [ -e .venv ] || made=1
    echo "Creating the virtual environment $(pwd)/.venv"
    if ! "$PY" -m venv .venv; then
        [ -n "$made" ] && rm -rf .venv
        echo "The virtual environment could not be made. Debian/Ubuntu: sudo apt install python3-venv"
        exit 1
    fi
fi

found=
for dir in */; do
    dir=${dir%/}
    [ -f "$dir/requirements.txt" ] || continue
    [ -f "$dir/BEDMAP.sh" ] || [ -f "$dir/BEDROCK.sh" ] || continue
    echo
    echo "Installing the packages of $dir (needs the internet; a few minutes the first time)"
    if ! .venv/bin/python -m pip install --disable-pip-version-check -r "$dir/requirements.txt"; then
        echo "The packages could not be installed; see the messages above. Without the internet, or behind a proxy"
        echo "that blocks pip, install them by hand as the README describes."
        exit 1
    fi
    found=1
done
if [ -z "$found" ]; then
    echo "Neither BEDMAP nor BEDROCK was found in $(pwd)."
    exit 1
fi
echo
echo "Done: $(pwd)/.venv. Open BEDMAP or BEDROCK with its starter (BEDMAP.sh, BEDROCK.sh; on macOS the .command)."
