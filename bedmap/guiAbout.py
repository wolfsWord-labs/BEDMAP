# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""The About window: author, citation, references, software, updates."""

import os
import sys
import threading
import tkinter as tk
from tkinter import messagebox, ttk

import numpy as np

from . import theme
from .guiCommon import HERE, REPO, fitScreen, grabWhenShown, openPath, uiFont
from .guiText import engineText


# ---------------------------------------------------------------- about window
AUTHOR = 'Alperen Sözer'


def citationContact():
    """The author's address as CITATION.cff gives it, so that it is written down in one place; '' without it."""
    try:
        with open(os.path.join(REPO, 'CITATION.cff'), encoding='utf-8') as handle:
            for line in handle:
                key, _, value = line.strip().lstrip('- ').partition(':')
                if key == 'email':
                    return value.strip().strip('"')
    except OSError:
        pass
    return ''


CONTACT = citationContact()
ORCID = 'https://orcid.org/0000-0001-6475-7094'
# While one is empty the window says "to be added".
REPOSITORY_URL = 'https://github.com/wolfsWord-labs/BEDMAP'    # GitHub page of BEDMAP
RELEASES_URL = ''            # its releases page, for "check for updates" (empty: REPOSITORY_URL/releases)
BEDMAP_CITATION = ''         # the BEDMAP article, once published
BEDROCK_URL = 'https://github.com/wolfsWord-labs/BEDROCK'      # GitHub page of BEDROCK
BEDROCK_DOI = '10.5281/zenodo.25533111'       # Zenodo, all versions: always resolves to the latest BEDROCK
FLAG_PNG = os.path.join(HERE, 'assets', 'flagTR.png')      # rendered from assets/flagTR.svg (Wikimedia Commons, public domain)
MARK_PNG = os.path.join(HERE, 'assets', 'wolfswordAbout{}.png')  # the author's mark; '' light, 'Dark' dark

REFERENCES = [
    ('refDose',
     'Cho Y-B, van Prooijen M, Jaffray DA, Islam MK. Verification of source and collimator configuration for Gamma Knife '
     'Perfexion using panoramic imaging. Med Phys 2010;37(3):1325-1331. doi:10.1118/1.3327458'),
    ('refSkull',
     'Zhang P, Dean D, Wu QJ, Sibata C. Fast verification of Gamma Knife treatment plans. J Appl Clin Med Phys '
     '2000;1(4):158-164. doi:10.1120/jacmp.v1i4.2638'),
    ('refBed',
     'Millar WT, Canney PA. Derivation and application of equations describing the effects of fractionated protracted '
     'irradiation, based on multiple and incomplete repair processes. Part I. Derivation of equations. Int J Radiat Biol '
     '1993;64(3):275-291. doi:10.1080/09553009314551431'),
    ('refDecay',
     'Smith DR, Saadatmand HJ, Wu CC, et al. Treatment outcomes and dose rate effects following Gamma Knife stereotactic '
     'radiosurgery for vestibular schwannomas. Neurosurgery 2019;85(6):E1084-E1094. doi:10.1093/neuros/nyz229'),
    ('refProfiles',
     'Pipek J, Novotný J, Novotný J, Kozubíková P. A modular Geant4 model of Leksell Gamma Knife Perfexion. Phys Med Biol '
     '2014;59(24):7609-7623. doi:10.1088/0031-9155/59/24/7609'),
    ('', 'Rudek B, Bernstein K, Osterman S, Qu T. Replacing gamma knife beam-profiles on film with point-detector scans. '
         'J Appl Clin Med Phys 2022;23(3):e13522. doi:10.1002/acm2.13522'),
    ('', 'Maraghechi B, Kim T, Mitchell TJ, Goddu SM, Dise J, Kavanaugh JA, Zoberi JE, Mutic S, Knutson NC. Filmless quality '
         'assurance of a Leksell Gamma Knife Icon. J Appl Clin Med Phys 2021;22(1):59-67. doi:10.1002/acm2.13070'),
    ('refValidation',
     'Shapey J, Kujawa A, Dorent R, Wang G, Dimitriadis A, Grishchuk D, Paddick I, Kitchen N, Bradford R, Saeed SR, '
     'Bisdas S, Ourselin S, Vercauteren T. Segmentation of vestibular schwannoma from MRI, an open annotated dataset and '
     'baseline algorithm. Sci Data 2021;8(1):286. doi:10.1038/s41597-021-01064-w. Data: The Cancer Imaging Archive, '
     'doi:10.7937/TCIA.9YTJ-5Q73 (CC BY 4.0)'),
    ('', 'Clark K, Vendt B, Smith K, Freymann J, Kirby J, Koppel P, Moore S, Phillips S, Maffitt D, Pringle M, Tarbox L, '
         'Prior F. The Cancer Imaging Archive (TCIA): maintaining and operating a public information repository. J Digit '
         'Imaging 2013;26(6):1045-1057. doi:10.1007/s10278-013-9622-7'),
]


def systemLine(t):
    try:
        import wgpu
        from . import wgpuEngine
        name = wgpuEngine.adapterName()
        return t('gpuYes', name=name, v='wgpu ' + wgpu.__version__) if name else t('gpuNo')
    except Exception:  # noqa: BLE001  (no wgpu, no adapter)
        return t('gpuNo')


def link(parent, text, url):
    """A label that opens `url` when clicked; plain grey text with a 'to be added' note when the url is empty."""
    import webbrowser
    if not url:
        return ttk.Label(parent, text=text, foreground=theme.DISABLED)
    w = ttk.Label(parent, text=text, foreground=theme.LINK, cursor='hand2')
    w.bind('<Button-1>', lambda e: webbrowser.open(url))
    return w


def checkUpdates(app, parent):
    """Asks GitHub for the latest release (in the background) and says whether it is newer than this one; the
    releases page opens on request.  Without a GitHub address it opens RELEASES_URL."""
    import webbrowser
    from . import __version__, updates
    t = app.t
    page = RELEASES_URL or (REPOSITORY_URL.rstrip('/') + '/releases' if REPOSITORY_URL else '')
    if not updates.repoPath(REPOSITORY_URL):
        if page:
            webbrowser.open(page)
        return
    box = {}

    def ask():
        try:
            box['tag'], box['url'] = updates.latest(REPOSITORY_URL)
        except Exception as e:  # noqa: BLE001  (offline, no release yet, a proxy...)
            box['error'] = str(e)

    def done():
        nonlocal parent
        if not parent.winfo_exists():
            parent = app
        if 'error' in box:
            if messagebox.askyesno('BEDMAP', t('updateFailed', e=box['error']), parent=parent):
                webbrowser.open(page)
        elif updates.newer(__version__, box['tag']):
            if messagebox.askyesno('BEDMAP', t('updateNewer', v=__version__, n=box['tag']), parent=parent):
                webbrowser.open(box['url'])
        else:
            messagebox.showinfo('BEDMAP', t('updateNone', v=__version__, n=box['tag']), parent=parent)

    th = threading.Thread(target=ask, daemon=True); th.start()

    def wait():
        if th.is_alive():
            parent.after(200, wait)
        else:
            done()
    wait()


def showAbout(app):
    """The About window: identity and contact, licence, this computer, how to cite, references."""
    from . import __version__, bed
    t = app.t
    win = tk.Toplevel(app); win.title(t('aboutTitle')); win.transient(app); win.resizable(False, True)
    win.bind('<Escape>', lambda e: win.destroy())
    top = ttk.Frame(win); top.pack(fill='x', padx=20, pady=(16, 4))
    left = ttk.Frame(top); left.pack(side='left', anchor='n')
    theme.header(left, __version__).pack(anchor='w')
    line = t('aboutLine').split(': ', 1)[-1]
    ttk.Label(left, text=line[:1].upper() + line[1:], foreground=theme.SECONDARY).pack(anchor='w', pady=(8, 0))
    made = ttk.Frame(top); made.pack(side='right', anchor='n')
    ttk.Label(made, text=t('developedIn'), font=uiFont(12, 'bold')).pack(side='left', padx=(0, 10))
    if os.path.exists(FLAG_PNG):
        win.flag = tk.PhotoImage(file=FLAG_PNG)        # keep a reference, or Tk drops the image
        ttk.Label(made, image=win.flag).pack(side='left')

    info = ttk.Frame(win); info.pack(fill='x', padx=20, pady=8)
    todo = t('toBeAdded')
    rows = [('version', __version__, None), ('author', AUTHOR, None), ('contact', CONTACT or '(see CITATION.cff)', 'mailto:' + CONTACT if CONTACT else None),
            ('orcid', ORCID, ORCID), ('licence', t('licenceText'), None),
            ('repository', REPOSITORY_URL or todo, REPOSITORY_URL), ('bedrock', [(BEDROCK_URL or todo, BEDROCK_URL), (f"doi:{BEDROCK_DOI} ({t('allVersions')})", 'https://doi.org/' + BEDROCK_DOI)], None)]
    for i, (k, v, url) in enumerate(rows):
        ttk.Label(info, text=t(k) + ':', foreground=theme.SECONDARY).grid(row=i, column=0, sticky='w', padx=(0, 12), pady=1)
        if isinstance(v, list):                        # several links side by side
            cell = ttk.Frame(info)
            for j, (text, u) in enumerate(v):
                if j:
                    ttk.Label(cell, text='\u00b7', foreground=theme.SECONDARY).pack(side='left', padx=6)
                (link(cell, text, u) if u else ttk.Label(cell, text=text)).pack(side='left')
            cell.grid(row=i, column=1, sticky='w', pady=1)
        else:
            (link(info, v, url) if url is not None else ttk.Label(info, text=v)).grid(row=i, column=1, sticky='w', pady=1)
    mark = MARK_PNG.format('Dark' if theme.appearance == 'dark' else '')
    if os.path.exists(mark):                           # beside the rows, under the middle of the flag
        win.markImage = tk.PhotoImage(file=mark)
        under = (win.flag.width() - win.markImage.width()) // 2 if hasattr(win, 'flag') else 0
        ttk.Label(info, image=win.markImage).grid(row=0, column=2, rowspan=len(rows), sticky='ne', padx=(0, max(under, 0)))
        info.columnconfigure(1, weight=1)
    ttk.Label(win, text=t('notDevice'), foreground=theme.WARNING).pack(anchor='w', padx=20, pady=(6, 2))
    systemText = f"{t('system')}: Python {sys.version.split()[0]}, NumPy {np.__version__}; {systemLine(t)}; "
    systemLabel = ttk.Label(win, text=systemText + 'BEDROCK ...', foreground=theme.SECONDARY, wraplength=860)
    systemLabel.pack(anchor='w', padx=20)
    checked = {}

    def check():                                       # the conformance check (225 cases, ~0.5 s) beside the window
        try:
            checked['stamp'] = bed.stamp(bed.conformance(bedrockPath=app.s.get('bedrockPath') or None))
        except Exception as e:  # noqa: BLE001  (a BEDROCK folder that does not load)
            checked['error'] = e

    def showCheck():
        if not systemLabel.winfo_exists():
            return
        if not checked:
            win.after(100, showCheck); return
        stampText = (engineText(checked['stamp'], app.s.get('language', 'en')) if 'stamp' in checked else
                     t('bedrockBroken', p=app.s.get('bedrockPath') or 'BEDROCK_HOME / BEDMAP', e=checked['error']))
        systemLabel.config(text=systemText + stampText)
    threading.Thread(target=check, daemon=True).start()
    win.after(100, showCheck)

    ttk.Label(win, text=t('howToCite'), font=uiFont(10, 'bold')).pack(anchor='w', padx=20, pady=(12, 2))
    ttk.Label(win, text=BEDMAP_CITATION or t('citationPending'), foreground=theme.TEXT if BEDMAP_CITATION else theme.MUTED,
              wraplength=860).pack(anchor='w', padx=20)
    ttk.Label(win, text=t('references'), font=uiFont(10, 'bold')).pack(anchor='w', padx=20, pady=(12, 2))
    frame = ttk.Frame(win); frame.pack(fill='both', expand=True, padx=20)
    buttons = ttk.Frame(win); buttons.pack(side='bottom', fill='x', padx=20, pady=12, before=top)   # placed first: the rest gives way
    box = tk.Text(frame, width=118, height=12, wrap='word', font=uiFont(9), highlightthickness=0)
    bar = ttk.Scrollbar(frame, command=box.yview); box.configure(yscrollcommand=bar.set)
    for topic, ref in REFERENCES:
        if topic:
            box.insert('end', t(topic) + '\n', 'topic')
        box.insert('end', ref + '\n', 'ref')
    box.tag_configure('topic', font=uiFont(9, 'bold'), spacing1=6)
    box.tag_configure('ref', lmargin1=12, lmargin2=12)
    box.configure(state='disabled'); box.pack(side='left', fill='both', expand=True); bar.pack(side='left', fill='y')

    for key, name in (('showLicence', 'LICENSE'), ('showDisclaimer', 'DISCLAIMER.md'), ('showCitation', 'CITATION.cff')):
        path = os.path.join(REPO, name)
        ttk.Button(buttons, text=t(key), command=lambda p=path: os.path.exists(p) and openPath(p)).pack(side='left', padx=(0, 6))
    upd = ttk.Button(buttons, text=t('checkUpdates'), command=lambda: checkUpdates(app, win))
    upd.pack(side='left', padx=(0, 6))
    if not (REPOSITORY_URL or RELEASES_URL):
        upd.state(['disabled'])
    ttk.Button(buttons, text=t('close'), command=win.destroy).pack(side='right')
    win.update_idletasks()
    fitScreen(win, win.winfo_reqwidth(), win.winfo_reqheight())
    grabWhenShown(win)
    return win
