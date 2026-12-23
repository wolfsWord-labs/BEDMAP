# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""Is there a newer BEDMAP?  One GET to the GitHub releases API of the repository, only when asked; nothing about
the user or the data is sent."""
import json
import re
import urllib.request

TIMEOUT_S = 10


def repoPath(repositoryUrl):
    """'owner/name' of a GitHub repository URL (https://github.com/owner/name[.git][/...]), or None."""
    m = re.match(r'https?://github\.com/([^/\s]+)/([^/\s#?]+)', (repositoryUrl or '').strip())
    if not m:
        return None
    return f"{m.group(1)}/{re.sub(r'[.]git$', '', m.group(2))}"


def versionKey(text):
    """'v0.10.2' -> (0, 10, 2, 0, 1), '0.10.2rc1' or '0.10.2-beta' -> (0, 10, 2, 0, 0): numbers compared as numbers,
    a pre-release (a, b, rc, alpha, beta, dev) before its release."""
    text = str(text or '')
    main = re.match(r'\D*([\d.]+)', text)
    n = [int(x) for x in re.findall(r'\d+', main.group(1) if main else '')[:4]]
    pre = bool(re.search(r'(a|b|rc|alpha|beta|dev|pre)\d*\s*$', text[main.end():] if main else text, re.I))
    return tuple(n + [0] * (4 - len(n))) + (0 if pre else 1,)


def latest(repositoryUrl, timeout=TIMEOUT_S):
    """(tag, page URL) of the latest release.  Raises OSError / ValueError when it cannot be found out."""
    path = repoPath(repositoryUrl)
    if not path:
        raise ValueError('no GitHub repository address')
    req = urllib.request.Request(f'https://api.github.com/repos/{path}/releases/latest',
                                 headers={'Accept': 'application/vnd.github+json', 'User-Agent': 'BEDMAP'})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        data = json.loads(r.read().decode('utf-8'))
    return data.get('tag_name') or data.get('name') or '', data.get('html_url') or f'https://github.com/{path}/releases'


def newer(current, tag):
    """True when the release `tag` is a later version than `current`."""
    return versionKey(tag) > versionKey(current)
