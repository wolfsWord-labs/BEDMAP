#!/bin/sh
# Opens the BEDMAP window on macOS and Linux (on macOS, BEDMAP.command does the same from a double-click in Finder).
cd "$(dirname "$0")" || exit 1
# PYTHON when set; else the Python of an active virtual environment, else the one chosen in Settings (kept in
# ~/.config/bedmap/python), else of a .venv or venv in this folder or the one above, else python3 on PATH
PY="$PYTHON"
chosen=""
chosenFile="${XDG_CONFIG_HOME:-$HOME/.config}/bedmap/python"
[ -r "$chosenFile" ] && IFS= read -r chosen < "$chosenFile"
if [ -z "$PY" ]; then
    for c in ${VIRTUAL_ENV:+"$VIRTUAL_ENV/bin/python"} ${chosen:+"$chosen"} ./.venv/bin/python ../.venv/bin/python \
             ./venv/bin/python ../venv/bin/python; do
        if [ -x "$c" ]; then PY="$c"; break; fi
    done
fi
case "$PY" in    # a folder of its own as a full path (Python 3.14 warns about a sys.prefix with ..)
    */*) PY="$(cd "$(dirname "$PY")" && pwd)/$(basename "$PY")" ;;
esac
[ -n "$PY" ] || PY=$(command -v python3 || command -v python)
if [ -z "$PY" ]; then
    echo "Python 3 was not found: https://www.python.org/downloads/"
    exit 1
fi
if ! "$PY" -c "import tkinter" 2>/dev/null; then
    echo "This Python has no Tk (tkinter), which the window needs:"
    echo "  macOS (Homebrew Python):  brew install python-tk"
    echo "  Debian / Ubuntu:          sudo apt install python3-tk"
    echo "  Fedora:                   sudo dnf install python3-tkinter"
    exit 1
fi
exec "$PY" -X utf8 bedmap.py gui "$@"
