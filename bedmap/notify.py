# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""Notifications when work finishes or needs the user: to an ntfy topic (https://ntfy.sh/<topic>, or a server of your
own) and/or to a script of your own.

Two modes:
    silent    only when everything has finished, or when the user is needed (registrations waiting for a look)
    verbose   also every finished plan, session sum and registration
Anything in between: a script of your own, which gets the event ('plan', 'sum', 'registration', 'done', 'input', 'test') and
the message as its two arguments and decides for itself.  Nothing is sent unless a topic or a script is set.
"""
import os
import subprocess
import sys
import threading
import urllib.request

MODES = ('off', 'silent', 'verbose')
SILENT = ('done', 'input')                     # the events that silent mode passes on


def wanted(mode, event):
    return mode == 'verbose' or (mode == 'silent' and event in SILENT)


def scriptCommand(path, event, message):
    """How to start a script by its extension: .py with this Python, .bat/.cmd with cmd, .sh/.command with sh.  For
    cmd one line, every part quoted and the whole quoted again (/s takes off only the outer quotes)."""
    ext = os.path.splitext(path)[1].lower()
    if ext == '.py':
        return [sys.executable, path, event, message]
    if ext in ('.bat', '.cmd'):
        return 'cmd /s /c "' + ' '.join(f'"{x}"' for x in (path, event, message.replace('"', "'"))) + '"'
    if ext in ('.sh', '.command'):
        return ['sh', path, event, message]
    return [path, event, message]


def topicUrl(topic):
    topic = topic.strip()
    return topic if topic.startswith(('http://', 'https://')) else 'https://ntfy.sh/' + topic


def deliver(event, message, topic='', script='', title='BEDMAP'):
    """Send now (in this thread); errors are swallowed (a notification never stops the work)."""
    if topic.strip():
        req = urllib.request.Request(topicUrl(topic), data=message.encode('utf-8'), method='POST',
                                     headers={'Title': title, 'Tags': event})
        try:
            urllib.request.urlopen(req, timeout=10).read()
        except Exception:  # noqa: BLE001
            pass
    if script.strip():
        try:
            subprocess.Popen(scriptCommand(script.strip(), event, message), stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                             stderr=subprocess.DEVNULL, creationflags=getattr(subprocess, 'CREATE_NO_WINDOW', 0))
        except OSError:
            pass


def send(mode, event, message, topic='', script='', wait=False):
    """Send `message` for `event` when the mode passes it on and a topic or script is set; in the background unless
    `wait`.  Returns True when something was sent."""
    if mode not in MODES or not wanted(mode, event) or not (topic.strip() or script.strip()):
        return False
    if wait:
        deliver(event, message, topic, script)
    else:
        threading.Thread(target=deliver, args=(event, message, topic, script), daemon=True).start()
    return True
