# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""Files: written whole or not at all where another thread or process may read them, and read or written with the
file closed again at once.

A file is written beside its place and moved into it (os.replace).  On Windows the move fails while another process
holds the old file open (a plan run reading the structure roles, the Output tab a run's regions); it is tried again
for a moment before the error is raised.
"""
import contextlib
import csv
import json
import os
import re
import threading
import time

_UNSAFE = re.compile(r'[^A-Za-z0-9._-]+')


def safeName(s):
    """A file or folder name from any text: every run of other characters than letters, digits, '.', '_' and '-' one
    '_' (two texts can give one name: the inventory numbers such plan keys)."""
    return _UNSAFE.sub('_', s)


def replace(tmp, path, tries=40, wait=0.05):
    """os.replace(tmp, path), retried while the target is held open by another process."""
    for attempt in range(tries):
        try:
            os.replace(tmp, path)
            return
        except PermissionError:
            if attempt == tries - 1:
                raise
            time.sleep(wait)


@contextlib.contextmanager
def atomic(path, mode='w', **kw):
    """Open `path` for writing as a temporary file beside it and put it in its place when the block ends; a reader
    sees the old file or the new one, never a part of one.  The temporary name is the process's and the thread's own,
    so two writers of one file never write into the same temporary file."""
    tmp = f'{path}.{os.getpid()}-{threading.get_ident()}.tmp'
    try:
        with open(tmp, mode, **kw) as f:
            yield f
        replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)


def readBytes(path, opener=open):
    """The bytes of a file (opener: open, or gzip.open for a compressed one), the file closed again."""
    with opener(path, 'rb') as f:
        return f.read()


def readText(path, encoding=None):
    """The text of a file, the file closed again."""
    with open(path, encoding=encoding) as f:
        return f.read()


def writeText(path, text, encoding='utf-8'):
    """`text` into a file, the file closed again."""
    with open(path, 'w', encoding=encoding) as f:
        f.write(text)


def readCsv(path, encoding=None):
    """The rows of a CSV file as dicts, the file closed again."""
    with open(path, encoding=encoding) as f:
        return list(csv.DictReader(f))


def readJson(path, encoding='utf-8'):
    """The JSON of a file, the file closed again."""
    with open(path, encoding=encoding) as f:
        return json.load(f)



_SHARED = {}                       # path -> ((mtime_ns, size), data)
_SHARED_LOCK = threading.Lock()


def readJsonShared(path, encoding='utf-8'):
    """readJson for a file read over and over (the registration and frame records, row by row in the window): parsed
    again only when its modification time or size changed.  The object is shared between callers: read it, never
    change it (a writer reads the file itself, readJson)."""
    st = os.stat(path)
    key, stamp = os.path.normcase(os.path.abspath(path)), (st.st_mtime_ns, st.st_size)
    with _SHARED_LOCK:
        hit = _SHARED.get(key)
    if hit is not None and hit[0] == stamp:
        return hit[1]
    data = readJson(path, encoding)
    with _SHARED_LOCK:
        _SHARED[key] = (stamp, data)
    return data


SUM_KIND = 'sessionSum'                  # summary.json 'kind' of a sum of sessions (sessions.py)
SFED_LEVELS = (8, 10, 12)                # Gy: the SFED levels whose volumes a run reports, all and outside the targets
TISSUE_KEYS = ('alphaBeta', 'partition', 'fastHalfLife', 'slowHalfLife')   # a tissue's BED constants
FAILED_SUFFIX = '.failed.json'           # plans/<folder>.failed.json: a run that failed (removed when it later succeeds)
NOTRUN_SUFFIX = '.notrun.json'          # plans/<folder>.notrun.json: a profile that could not run and why (removed likewise)


def runOrder(res, path):
    """Sort key of a run, the latest last: its summary's finish time, then the summary file's modification time (a
    summary is written again when a later profile's check is added, or when the folder is copied, so the time of the
    file alone is not the run's)."""
    return (str(res.get('finished') or ''), os.path.getmtime(path))


def failedRuns(outDir, suffix=FAILED_SUFFIX):
    """The failure records of <outDir>/plans (dicts: plan, profile, folder, error, finished), by folder name; with
    suffix NOTRUN_SUFFIX the records of the profiles that could not run (plan, profile, folder, reason, finished)."""
    folder = os.path.join(outDir, 'plans')
    out = []
    for name in sorted(os.listdir(folder)) if os.path.isdir(folder) else []:
        if name.endswith(suffix):
            try:
                out.append(dict(readJson(os.path.join(folder, name)), folder=name[:-len(suffix)]))
            except (OSError, ValueError):
                continue
    return out


def runSummaries(outDir, ordered=True, read=readJson):
    """(folder, path of its summary.json, summary) of every finished run in <outDir>/plans: not a run still being
    written (.partial), not a damaged summary; by folder name (ordered), else as the folder lists them.  read(path):
    the reader of the summary."""
    folder = os.path.join(outDir, 'plans')
    names = os.listdir(folder) if os.path.isdir(folder) else []
    for d in sorted(names) if ordered else names:
        p = os.path.join(folder, d, 'summary.json')
        if d.endswith('.partial') or not os.path.exists(p):
            continue
        try:
            res = read(p)
        except (OSError, ValueError):
            continue
        yield d, p, res


def writeJson(data, path, **kw):
    """`data` as JSON into a file (UTF-8), the file closed again."""
    with open(path, 'w', encoding='utf-8') as f:
        json.dump(data, f, **kw)
