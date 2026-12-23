# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""The BEDMAP desktop window.

    python bedmap.py gui        (or double-click BEDMAP.bat on Windows, BEDMAP.command on macOS; sh BEDMAP.sh)

The window runs the command line (bedmap.py inventory / run) and shows its results; every number comes from the
same code as a command-line run.
    1 Data       the data folder (.lgp archives and DICOM-RT exports) and the output folder; inventory; plan choice
    2 Settings   single-beam profile (every file in profiles/), BED constants, delivery, geometry, BEDROCK folder
    3 Run        the chosen plans, log streamed into the window
    4 Results    per plan: summary, structures, DVH / BED-VH, dose and BED slices, CSV export
    5 DICOM RT agreement the RTDOSE check of every standard run over time, a report (agreement.py)
    6 Output     one row per run, the columns you name from the catalogue (metrics.py, output.py)
Language: English or Turkish (top right).  In Turkish a few terms stay as the planning system shows
them (Plan, DVH, Gamma, RTPLAN, RTDOSE, RTSTRUCT); the others are translated.
"""
import json
import os
import queue
import re
import subprocess
import sys
import threading
import time
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

from .files import readJson
from . import profiles
from . import theme
from .arrays import awakeSeconds
from .guiAbout import showAbout
from .guiCommon import (DEFAULTS, GP_PROFILE, HERE, NEEDED, TPS_CHECK_PROFILE, REPO, fitScreen, hms, installScrolling,
                        profileChoices, uiFont, wrapToWidth)
from .guiData import DataTab
from .guiPanels import OutputPanel
from .guiResults import ResultsTab
from .guiText import TEXT
from .guiCommon import ROWS, SHOT_LEVELS, wheelKind, wheelSteps
from .files import TISSUE_KEYS
from .guiText import engineText

__all__ = ['App', 'main', 'loadSettings', 'SETTINGS_FILE', 'PYTHON_FILE', 'TEXT', 'engineText', 'wheelSteps', 'wheelKind', 'ROWS',
           'desktopEntry', 'desktopExec', 'removeDesktopEntry', 'chosenPython', 'choosePython', 'missingPackages']

SETTINGS_FILE = os.path.join(os.path.expanduser('~'), '.bedmap.json')
PERSONAL = ('root', 'out', 'ntfyTopic', 'notifyScript')   # this window's folders and notifications: not in a settings file passed on
PYTHON_FILE = os.path.join(os.environ.get('XDG_CONFIG_HOME') or os.path.join(os.path.expanduser('~'), '.config'), 'bedmap',
                           'python')                   # the starters' Python, one line, read by BEDMAP.sh and BEDMAP.bat


def loadSettings():
    s = dict(DEFAULTS)
    try:
        saved = readJson(SETTINGS_FILE, encoding='utf-8')
        if isinstance(saved, dict):                       # anything else (a hand-edited file): the defaults
            s.update({k: v for k, v in saved.items() if k in DEFAULTS})     # a key the window has not: not read, not saved
    except (OSError, ValueError):
        pass
    s['profiles'] = [n for n in s.get('profiles') or [] if n in profiles.available() or n == profiles.GP_PROFILE] or list(DEFAULTS['profiles'])
    if s.get('outShots') not in SHOT_LEVELS:
        s['outShots'] = 'off'
    return s


class Runner:
    """One subprocess at a time; its stdout lines go to a queue the window polls."""

    def __init__(self):
        self.proc = None
        self.q = queue.Queue()

    def start(self, args, onDone):
        env = dict(os.environ, PYTHONUNBUFFERED='1')
        self.proc = subprocess.Popen([sys.executable, '-X', 'utf8', 'bedmap.py'] + args, cwd=REPO, env=env, stdout=subprocess.PIPE,
                                     stderr=subprocess.STDOUT, text=True, encoding='utf-8', errors='replace',
                                     creationflags=getattr(subprocess, 'CREATE_NO_WINDOW', 0),
                                     start_new_session=not sys.platform.startswith('win'))     # its own group: stop() ends it whole

        proc = self.proc

        def pump():
            for line in proc.stdout:
                self.q.put(line)
            self.q.put(('done', proc.wait(), onDone))
        threading.Thread(target=pump, daemon=True).start()

    def running(self):
        return self.proc is not None and self.proc.poll() is None

    def stop(self):
        """End the run and every process it started (plan workers, the log relay, the CPU pool)."""
        if not self.running():
            return
        if sys.platform.startswith('win'):
            subprocess.run(['taskkill', '/PID', str(self.proc.pid), '/T', '/F'], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                           creationflags=getattr(subprocess, 'CREATE_NO_WINDOW', 0))
        else:                                         # the group asked to end, then ended after STOP_GRACE_SECONDS: a
            import signal                             # GPU driver's teardown took ~12 s on macOS
            proc = self.proc
            try:
                group = os.getpgid(proc.pid)
                os.killpg(group, signal.SIGTERM)
            except OSError:
                proc.terminate(); return

            def hard():
                try:
                    proc.wait(timeout=STOP_GRACE_SECONDS)
                except subprocess.TimeoutExpired:
                    try:
                        os.killpg(group, signal.SIGKILL)
                    except OSError:
                        pass
            threading.Thread(target=hard, daemon=True).start()


STOP_GRACE_SECONDS = 2.0     # Stop now on macOS and Linux: SIGTERM, then SIGKILL to the run's group after this


def runArguments(c, plans, outDir, skullOf, gpuFound=True, language='en'):
    """The `run` options of the window's settings c for the plans (bedmap.runSettings reads them back)."""
    a = ['run', '--out', outDir, '--plans'] + plans + ['--profile'] + c['profiles']
    for k in ('alphaBeta', 'partition', 'fastHalfLife', 'slowHalfLife', 'intervalSeconds', 'reach', 'couchSpeed', 'couchOverheadSeconds'):
        a += [f'--{k}', str(float(c[k]))]
    a += ['--pauseModel', c['pauseModel'], '--order', c['order'], '--grid', c['grid'], '--tables', c.get('tables', 'ignore')]
    a += ['--spacing', str(c.get('spacing') or 'auto')]
    rate, day = str(c.get('calibrationGyPerMin') or '').strip().replace(',', '.'), str(c.get('calibrationDate') or '').strip()
    if rate and day:                                  # both or neither (checked before the run starts)
        a += ['--calibrationGyPerMin', rate, '--calibrationDate', day]
    a += ['--planSkull'] + [f'{p}={skullOf.get(p, "ssi")}' for p in plans]
    a.append('--gpu' if c['gpu'] and gpuFound else '--cpu')
    a += ['--jobs', str(max(0, int(c.get('jobs') or 0)))]
    a += ['--memory', c.get('memory') or 'auto', '--cpuMode', c.get('cpuMode') or 'reference']
    a += (['--gamma'] + c['gammaCriteria'].split()) if c['gamma'] else ['--noGamma']
    if c.get('fullTail'):
        a += ['--fullTail', str(float(c.get('tailFloorPct') or 1.0))]
    if c.get('bedrockPath'):
        a += ['--bedrockPath', c['bedrockPath']]
    a += ['--outputs'] + [o for o, k in (('rtdose', 'outRtdose'), ('html', 'outHtml'), ('nrrd', 'outNrrd')) if c.get(k)]
    a += [SHOT_LEVELS[c['outShots']]] if SHOT_LEVELS.get(c.get('outShots')) else []
    if c.get('buildup'):
        a += ['--buildup']
    if c.get('pksOutputFactors', 'own') != 'own':
        a += ['--pksOutputFactors', c['pksOutputFactors']]
    if c.get('fineSlots'):                             # structures on a 0.25 mm grid (Structures window)
        a += ['--fineSlots'] + [str(s) for s in c['fineSlots']]
    for slot, col in sorted((c.get('structColours') or {}).items()):    # the user's structure colours (report)
        a += ['--structColour', f'{slot}={col}']
    for b in c.get('pksRoiBoxes') or []:               # the ROI boxes of PKS (guiRoi)
        from . import pksRoi
        a += ['--pksRoiBox', pksRoi.text(b)]
    if c.get('fromSaved'):
        a.append('--fromSaved')
    tissues = c.get('tissues') or {}
    for name, t in sorted(tissues.items()):
        a += ['--tissue', f"{name}=" + ','.join(f'{float(t[k]):g}' for k in TISSUE_KEYS)]
    for k in ('targetTissue', 'oarTissue'):
        if c.get(k) in tissues:
            a += [f'--{k}', c[k]]
    if not c.get('sparseMaps', True):
        a += ['--fullMaps']
    if c.get('compareOrders'):
        a += ['--compareOrders']
    a += ['--dicomPatient', c['dicomPatient'], '--reportLanguage', language, '--outputName', c['outputName']]
    if c.get('skipDone'):
        a.append('--skipDone')
    return a


class App(DataTab, ResultsTab, tk.Tk):
    def report_callback_exception(self, exc, val, tb):
        """An error in a button or event handler: into ~/bedmap_error.log and a message (with pythonw it would vanish)."""
        import traceback
        text = ''.join(traceback.format_exception(exc, val, tb))
        try:
            with open(os.path.join(os.path.expanduser('~'), 'bedmap_error.log'), 'a', encoding='utf-8') as f:
                f.write(time.strftime('%Y-%m-%d %H:%M:%S\n') + text + '\n')
        except OSError:
            pass
        if sys.stderr:                                     # pythonw has none
            sys.stderr.write(text)
        try:
            messagebox.showerror('BEDMAP', text[-1500:])
        except tk.TclError:
            pass

    def __init__(self):
        super().__init__(className='bedmap')            # window class Bedmap: the Linux desktop entry's StartupWMClass
        self.s = loadSettings()
        theme.use(self.s.get('appearance')); theme.apply(self); theme.setIcon(self)
        self.applyDesktopEntry()
        installScrolling(self)
        fitScreen(self, 1250, 820)
        self.runner = Runner()
        self.sumRunner = Runner()                         # session sums, beside a plan run (no GPU needed)
        self.inventoryRows = []
        self.t0, self.label = awakeSeconds(), ''
        self.build()
        self.after(200, self.poll)
        if sys.platform.startswith('linux') and self.s.get('desktopEntry') is None:
            self.after(300, self.askDesktopEntry)
        self.protocol('WM_DELETE_WINDOW', self.onClose)

    # ---------------------------------------------------------------- helpers
    def t(self, key, **kw):
        lang = self.s.get('language', 'en')
        txt = TEXT.get(lang, TEXT['en']).get(key, TEXT['en'].get(key, key))
        return txt.format(**kw) if kw else txt

    def var(self, key, kind=tk.StringVar):
        if key not in self.vars:
            self.vars[key] = kind(value=self.s.get(key, DEFAULTS.get(key)))
        return self.vars[key]

    def current(self):
        out = dict(self.s)
        self.badFields = []
        for k, v in self.vars.items():
            try:
                out[k] = v.get()
            except tk.TclError:
                raw = str(self.tk.globalgetvar(str(v))).strip().replace(',', '.')     # a decimal comma is a number
                try:
                    out[k] = int(raw) if isinstance(v, tk.IntVar) else float(raw)
                except ValueError:
                    out[k] = DEFAULTS.get(k); self.badFields.append(k)
        if getattr(self, 'profileVars', None):
            out['profiles'] = [n for n, v in self.profileVars.items() if v.get()]
        return out

    def badNumbers(self):
        """True (and a message naming the fields) when a number field cannot be read."""
        self.current()
        if getattr(self, 'badFields', None):
            labels = getattr(self, 'labelOf', {})
            messagebox.showerror('BEDMAP', self.t('badNumber', f=', '.join(self.t(labels.get(k, k)) for k in self.badFields)))
            return True
        return False

    def confirmSourcePatient(self):
        """The patient's identity in the DICOM files only after a warning, once per session: they are for research, not
        for the clinic.  False (and the choice back to pseudonym) when declined."""
        v = self.var('dicomPatient')
        if v.get() != 'source' or getattr(self, 'sourceConfirmed', False):
            return True
        if not messagebox.askyesno('BEDMAP', self.t('sourceAsk'), icon='warning', parent=self):
            v.set('pseudonym')
            return False
        self.sourceConfirmed = True
        return True

    def saveSettings(self, path=None):
        """Keep the settings (False, and nothing written, when a number cannot be read).  A file of one's own (path,
        to pass on) leaves out this window's folders and its notifications (PERSONAL), which loadFrom does not read."""
        if self.badNumbers():
            return False
        self.s = self.current()
        keep = self.s if path is None else {k: v for k, v in self.s.items() if k not in PERSONAL}
        try:
            with open(path or SETTINGS_FILE, 'w', encoding='utf-8') as f:
                json.dump(keep, f, indent=1, ensure_ascii=False)
        except OSError as e:                              # a home folder that cannot be written: kept for this session only
            print(f'settings not saved: {e}', file=sys.stderr)
        return True

    def outDir(self):
        return self.var('out').get()

    def log(self, text):
        self.logBox.insert('end', text); self.logBox.see('end')

    # ---------------------------------------------------------------- whole window (rebuilt on a language change)
    def build(self):
        logText = self.logBox.get('1.0', 'end') if hasattr(self, 'logBox') else ''
        for w in self.winfo_children():
            w.destroy()
        self.vars = {}
        self.title(self.t('title'))
        from . import __version__
        theme.language = self.s.get('language', 'en')
        head = ttk.Frame(self, padding=(14, 10, 14, 10)); head.pack(fill='x')
        theme.header(head, __version__).pack(side='left')
        lang = tk.StringVar(value={'en': 'English', 'tr': 'Türkçe'}[self.s.get('language', 'en')])
        cb = ttk.Combobox(head, textvariable=lang, values=['English', 'Türkçe'], width=10, state='readonly')
        cb.pack(side='right', padx=(6, 0))
        ttk.Label(head, text=self.t('language')).pack(side='right')
        ttk.Button(head, text=self.t('about'), command=lambda: showAbout(self)).pack(side='right', padx=12)
        cb.bind('<<ComboboxSelected>>', lambda e: self.setLanguage('en' if lang.get() == 'English' else 'tr'))
        ttk.Separator(self).pack(fill='x')
        ttk.Label(self, text=self.t('notDevice'), foreground=theme.MUTED, padding=(14, 4)).pack(side='bottom', anchor='w')
        nb = ttk.Notebook(self); nb.pack(fill='both', expand=True, pady=(8, 0))
        self.nb = nb
        self.tabData, self.tabSet, self.tabRun, self.tabRes, self.tabAgreement, self.tabOut = (ttk.Frame(nb) for _ in range(6))
        for tab, key in ((self.tabData, 'tabData'), (self.tabSet, 'tabSettings'), (self.tabRun, 'tabRun'), (self.tabRes, 'tabResults'),
                         (self.tabAgreement, 'tabAgreement'), (self.tabOut, 'tabOutput')):
            nb.add(tab, text=self.t(key))
        self.buildData(); self.buildSettings(); self.buildRun(); self.buildResults(); self.buildAgreement()
        self.outputPanel = OutputPanel(self, self.tabOut)
        self.after(100, self.showCoregState)

        def tabChanged(e):
            if nb.select() == str(self.tabAgreement):
                self.refreshAgreement()
            elif nb.select() == str(self.tabOut):
                self.outputPanel.refresh()
        nb.bind('<<NotebookTabChanged>>', tabChanged)
        if logText.strip():
            self.log(logText)
        self.loadInventory(quiet=True)

    def setLanguage(self, lang):
        if self.badNumbers():
            return
        self.s = self.current(); self.s['language'] = lang
        self.build()

    def applyDesktopEntry(self):
        """Linux: the desktop entry written while the setting is on, the one BEDMAP wrote removed when it is off;
        nothing before the first start has asked (None)."""
        if sys.platform.startswith('linux') and self.s.get('desktopEntry') is not None:
            desktopEntry() if self.s['desktopEntry'] else removeDesktopEntry()

    def askDesktopEntry(self):
        """Linux, first start: the answer becomes the setting and is applied at once."""
        answer = messagebox.askyesno('BEDMAP', self.t('desktopAsk'), parent=self)
        if 'desktopEntry' in self.vars:
            self.vars['desktopEntry'].set(answer)
        self.s['desktopEntry'] = answer
        self.applyDesktopEntry()
        self.saveSettings()

    def setDesktopEntry(self):
        self.s = self.current()
        self.applyDesktopEntry()
        self.saveSettings()

    def pythonRow(self):
        """Settings: which Python the starters open the window with, one chosen here or the first they find."""
        row = ttk.Frame(self.tabSet); row.pack(side='top', fill='x', padx=8, pady=(4, 0))
        shown = tk.StringVar(value=chosenPython() or self.t('pyFirst'))

        def keep(path):
            if not path:
                return
            missing = missingPackages(path)
            if missing is None:
                messagebox.showerror('BEDMAP', self.t('pyBad', p=path)); return
            if missing and not messagebox.askyesno('BEDMAP', self.t('pyMissing', p=path, m=', '.join(missing))):
                return
            problem = choosePython(path)
            if problem:
                messagebox.showerror('BEDMAP', problem)
            shown.set(chosenPython() or self.t('pyFirst'))

        def browse():
            types = [('Python', 'python*.exe'), ('*', '*.*')] if sys.platform == 'win32' else None
            keep(filedialog.askopenfilename(title=self.t('pyTitle'), initialdir=os.path.expanduser('~'),
                                            **({'filetypes': types} if types else {})))

        def forget():
            problem = choosePython('')
            if problem:
                messagebox.showerror('BEDMAP', problem)
            shown.set(chosenPython() or self.t('pyFirst'))
        # the buttons first, so that a narrow window (or a wider font) shortens the path, not them; the note below
        ttk.Button(row, text=self.t('pyClear'), command=forget).pack(side='right')
        ttk.Button(row, text=self.t('pyChoose'), command=browse).pack(side='right', padx=6)
        ttk.Button(row, text=self.t('pyUse'), command=lambda: keep(sys.executable)).pack(side='right')
        ttk.Label(row, text=self.t('pyRow')).pack(side='left', padx=(0, 8))
        ttk.Label(row, textvariable=shown).pack(side='left')
        ttk.Label(self.tabSet, text=self.t('pyNote'), foreground=theme.SECONDARY).pack(side='top', anchor='w', padx=8)

    def setAppearance(self, name):
        """Default or dark: the styles again, then the window rebuilt in them, on the Settings tab."""
        if self.badNumbers():
            return
        self.s = self.current(); self.s['appearance'] = name
        theme.use(name); theme.apply(self)
        self.build(); self.nb.select(self.tabSet)
        self.saveSettings()


    def editStructColours(self):
        """The colour of each structure slot (skull, SSI skull, target 1 ..., organ at risk 1 ..., not defined 1 ...):
        the same in every plan on the Slices and DVH tabs, in the structure view and in the plan report."""
        from tkinter import colorchooser
        from . import structColours
        win = tk.Toplevel(self); win.title(self.t('structColoursTitle')); win.transient(self)
        chosen = structColours.table(self.s.get('structColours'))
        ttk.Label(win, text=self.t('structColoursNote'), foreground=theme.SECONDARY, wraplength=560, justify='left').grid(
            row=0, column=0, columnspan=6, sticky='w', padx=10, pady=(10, 6))
        swatches = {}

        def pick(slot):
            c = colorchooser.askcolor(color=chosen[slot], parent=win, title=self.slotName(slot))[1]
            if c:
                chosen[slot] = c.lower(); swatches[slot].configure(background=chosen[slot], activebackground=chosen[slot])

        def cell(slot, r, c):
            ttk.Label(win, text=self.slotName(slot)).grid(row=r, column=c, sticky='w', padx=(10, 4), pady=2)
            b = tk.Button(win, width=4, relief='flat', background=chosen[slot], activebackground=chosen[slot], command=lambda: pick(slot))
            b.grid(row=r, column=c + 1, sticky='w', padx=(0, 14), pady=2); swatches[slot] = b
        cell('skull', 1, 0); cell('ssi', 1, 2)
        for j, kind in enumerate(('tgt', 'oar', 'other')):
            for n in range(1, structColours.PER_KIND + 1):
                cell(f'{kind}{n}', 1 + n, 2 * j)

        def defaults():
            chosen.update(structColours.DEFAULTS)
            for slot, b in swatches.items():
                b.configure(background=chosen[slot], activebackground=chosen[slot])

        def save():
            self.s['structColours'] = {k: v for k, v in chosen.items() if v != structColours.DEFAULTS[k]}
            self.saveSettings(); win.destroy()
            for redraw in ('drawSlice', 'drawDvh'):          # the tabs shown in the new colours
                try:
                    getattr(self, redraw)()
                except Exception:  # noqa: BLE001  (nothing loaded yet)
                    pass
        bar = ttk.Frame(win); bar.grid(row=2 + structColours.PER_KIND, column=0, columnspan=6, sticky='e', padx=10, pady=10)
        ttk.Button(bar, text=self.t('defaults'), command=defaults).pack(side='left', padx=4)
        ttk.Button(bar, text=self.t('close'), command=win.destroy).pack(side='left', padx=4)
        ttk.Button(bar, text=self.t('objSave'), command=save, style='Primary.TButton').pack(side='left')

    def slotName(self, slot):
        """'tgt2' -> 'Target 2' (in the window's language)."""
        import re
        m = re.fullmatch(r'(tgt|oar|other)(\d+)', slot or '')
        return self.t({'tgt': 'slotTgt', 'oar': 'slotOar', 'other': 'slotOther'}[m.group(1)], n=m.group(2)) if m else \
            self.t({'skull': 'slotSkull', 'ssi': 'slotSsi'}.get(slot, 'slotNone'))

    def slotColour(self, slot):
        """A slot's colour with the user's choices (structColours)."""
        from . import structColours
        return structColours.colour(slot, self.s.get('structColours'))

    def planSlots(self, plan):
        """{structure key and label: slot} of a plan, as the run gives them (structColours.slotsOf over its list)."""
        from . import structColours, structures
        try:
            r = self.rowOf(plan)
            every = structures.resolved(plan, r.get('structures') or [], self.outDir())
        except Exception:  # noqa: BLE001  (a run of a plan no longer listed, an old inventory)
            return {}
        out = {}
        for it, slot in zip(every, structColours.slotsOf(every)):
            if slot:
                out[it['key']] = out[it.get('label') or it['key']] = slot
        return out

    # ---------------------------------------------------------------- 2 settings
    def buildSettings(self):
        bar = ttk.Frame(self.tabSet); bar.pack(side='bottom', fill='x', padx=8, pady=8)
        ttk.Button(bar, text=self.t('save'), command=lambda: self.saveSettings() and messagebox.showinfo('BEDMAP', self.t('saved')),
                   style='Primary.TButton').pack(side='left')
        ttk.Button(bar, text=self.t('saveAs'), command=self.saveAs).pack(side='left', padx=4)
        ttk.Button(bar, text=self.t('loadFrom'), command=self.loadFrom).pack(side='left')
        ttk.Button(bar, text=self.t('defaults'), command=self.resetDefaults).pack(side='left', padx=4)
        top = ttk.Frame(self.tabSet); top.pack(side='top', fill='x', padx=8, pady=(6, 0))
        look = tk.StringVar(value=theme.appearance)
        theme.switch(top, look, [('light', self.t('lookDefault')), ('dark', self.t('lookDark'))], self.setAppearance).pack(side='right')
        ttk.Label(top, text=self.t('appearance')).pack(side='right', padx=(0, 8))
        ttk.Button(top, text=self.t('structColours'), command=self.editStructColours).pack(side='right', padx=(0, 16))
        if sys.platform.startswith('linux'):
            ttk.Checkbutton(top, text=self.t('desktopEntry'), variable=self.var('desktopEntry', tk.BooleanVar),
                            command=self.setDesktopEntry).pack(side='left')
        self.pythonRow()
        canvas = tk.Canvas(self.tabSet, highlightthickness=0); sb = ttk.Scrollbar(self.tabSet, command=canvas.yview)
        canvas.configure(yscrollcommand=sb.set); sb.pack(side='right', fill='y'); canvas.pack(side='left', fill='both', expand=True)
        f = ttk.Frame(canvas); item = canvas.create_window(0, 0, window=f, anchor='nw')
        f.bind('<Configure>', lambda e: canvas.configure(scrollregion=canvas.bbox('all')))
        canvas.bind('<Configure>', lambda e: canvas.itemconfigure(item, width=e.width))
        g = theme.panel(f, self.t('modelBox')); g.pack(fill='x', padx=8, pady=6)
        self.choices = profileChoices(self.s.get('language', 'en'))
        self.profileVars, self.profileBoxes = {}, {}
        for name, label in self.choices:
            v = tk.BooleanVar(value=name in self.s.get('profiles', []))
            self.profileVars[name] = v
            self.profileBoxes[name] = ttk.Checkbutton(g, text=label, variable=v)
            self.profileBoxes[name].pack(anchor='w', padx=6)
        ttk.Label(g, text=self.t('profileNote'), wraplength=1100, foreground=theme.SECONDARY).pack(anchor='w', padx=6, pady=(2, 4))

        self.labelOf = {}

        def row(parent, r, label, key, kind=tk.DoubleVar, unit='', width=10, choices=None, prefix='opt_'):
            self.labelOf[key] = label
            ttk.Label(parent, text=self.t(label)).grid(row=r, column=0, sticky='w', padx=6, pady=2)
            if choices:                       # shown translated, stored as the command-line value
                shown = {c: self.t(prefix + c) for c in choices}
                disp = tk.StringVar(value=shown.get(self.var(key).get(), self.var(key).get()))
                w = ttk.Combobox(parent, textvariable=disp, values=list(shown.values()), width=max(width, 24), state='readonly')
                w.bind('<<ComboboxSelected>>', lambda e, k=key, d=disp, m=shown: self.var(k).set(next(c for c, v in m.items() if v == d.get())))
                self.var(key).trace_add('write', lambda *_, k=key, d=disp, m=shown: d.set(m.get(self.var(k).get(), self.var(k).get())))
            elif kind is tk.BooleanVar:
                w = ttk.Checkbutton(parent, variable=self.var(key, tk.BooleanVar))
            else:
                w = ttk.Entry(parent, textvariable=self.var(key, kind), width=width)
            w.grid(row=r, column=1, sticky='w', padx=4)
            ttk.Label(parent, text=unit, foreground=theme.SECONDARY).grid(row=r, column=2, sticky='w')

        g = theme.panel(f, self.t('bedBox')); g.pack(fill='x', padx=8, pady=6)
        row(g, 0, 'alphaBeta', 'alphaBeta', unit='Gy')
        row(g, 1, 'partition', 'partition')
        row(g, 2, 'fastHalfLife', 'fastHalfLife', unit=self.t('hours'))
        row(g, 3, 'slowHalfLife', 'slowHalfLife', unit=self.t('hours'))
        self.tissueRows(g, 4)
        g = theme.panel(f, self.t('deliveryBox')); g.pack(fill='x', padx=8, pady=6)
        row(g, 0, 'interval', 'intervalSeconds', unit='s')
        row(g, 1, 'pauseModel', 'pauseModel', kind=tk.StringVar, choices=['fixed', 'couch'])
        row(g, 2, 'couchSpeed', 'couchSpeed', unit='mm/s')
        row(g, 3, 'couchOverheadSeconds', 'couchOverheadSeconds', unit='s')
        row(g, 4, 'order', 'order', kind=tk.StringVar, choices=['auto', 'table', 'rtplan', 'nearest', 'archive', 'shortest'], unit=self.t('orderNote'))
        row(g, 5, 'compareOrders', 'compareOrders', kind=tk.BooleanVar, unit=self.t('compareOrdersNote'))
        row(g, 6, 'tables', 'tables', kind=tk.StringVar, choices=['ignore', 'use'], prefix='tables_', width=30, unit=self.t('tablesNote'))
        g = theme.panel(f, self.t('calibBox')); g.pack(fill='x', padx=8, pady=6)
        row(g, 0, 'calibrationGyPerMin', 'calibrationGyPerMin', kind=tk.StringVar, unit='Gy/min')
        row(g, 1, 'calibrationDate', 'calibrationDate', kind=tk.StringVar, unit=self.t('calibDateNote'))
        ttk.Label(g, text=self.t('calibNote'), foreground=theme.SECONDARY, wraplength=700, justify='left').grid(
            row=2, column=0, columnspan=3, sticky='w', padx=6, pady=(0, 4))
        g = theme.panel(f, self.t('geomBox')); g.pack(fill='x', padx=8, pady=6)
        row(g, 0, 'grid', 'grid', kind=tk.StringVar, choices=['auto', 'rtdose', 'leksell'])
        row(g, 1, 'reach', 'reach', unit='mm')
        row(g, 6, 'jobs', 'jobs', kind=tk.IntVar, unit=self.t('jobsNote'))
        from .arrays import LOW_MEMORY_BELOW_GB, memoryMode, totalMemoryGb
        total = totalMemoryGb()
        row(g, 7, 'memory', 'memory', kind=tk.StringVar, choices=['auto', 'low', 'normal'], prefix='mem_', width=30,
            unit=self.t('memoryNote', limit=LOW_MEMORY_BELOW_GB, total='?' if total is None else f'{total:.0f} GB',
                        mode=self.t('mem_' + memoryMode('auto')).split(' (')[0]))
        row(g, 2, 'gpu', 'gpu', kind=tk.BooleanVar)
        row(g, 3, 'cpuMode', 'cpuMode', kind=tk.StringVar, choices=['reference', 'fast'], prefix='cpu_', width=30, unit=self.t('cpuModeNote'))
        if not hasattr(App, 'gpuFound'):                   # probed once per session
            from .arrays import gpuAvailable
            App.gpuFound = gpuAvailable()
        if not App.gpuFound:
            for w in g.grid_slaves(row=2, column=1):
                w.state(['disabled'])
            from . import wgpuEngine
            why = wgpuEngine.whyNot()
            ttk.Label(g, text=self.t('gpuNone') + (f'\n{why}' if why else ''), foreground=theme.SECONDARY, wraplength=700,
                      justify='left').grid(row=2, column=2, sticky='w')
        row(g, 4, 'gamma', 'gamma', kind=tk.BooleanVar)
        self.var('gamma', tk.BooleanVar).trace_add('write', lambda *_: self.lockReference())
        for v in self.profileVars.values():               # gp alone needs no reference run
            v.trace_add('write', lambda *_: self.lockReference())
        self.lockReference()
        row(g, 5, 'gammaCriteria', 'gammaCriteria', kind=tk.StringVar, width=20, unit=self.t('gammaNote'))
        row(g, 8, 'fullTail', 'fullTail', kind=tk.BooleanVar, unit=self.t('fullTailNote'))
        row(g, 9, 'tailFloorPct', 'tailFloorPct', unit=self.t('tailFloorNote'))
        warn = ttk.Label(g, text=self.t('fullTailWarn'), foreground=theme.WARNING, wraplength=700, justify='left')
        floorEntry = g.grid_slaves(row=9, column=1)[0]

        def showTail(*_):
            limited = not self.var('fullTail', tk.BooleanVar).get()
            floorEntry.state(['disabled'] if limited else ['!disabled'])
            if limited:
                warn.grid_remove()
            else:
                warn.grid(row=10, column=0, columnspan=3, sticky='w', padx=6, pady=(0, 4))
        self.var('fullTail', tk.BooleanVar).trace_add('write', showTail)
        showTail()
        row(g, 11, 'fromSaved', 'fromSaved', kind=tk.BooleanVar, unit=self.t('fromSavedNote'))
        row(g, 12, 'buildup', 'buildup', kind=tk.BooleanVar, unit=self.t('buildupNote'))
        row(g, 13, 'pksOutputFactors', 'pksOutputFactors', kind=tk.StringVar, choices=['own', 'published'],
            prefix='pksOf_', width=30, unit=self.t('pksOutputFactorsNote'))
        from . import guiRoi
        guiRoi.rows(self, g, 14)                           # the ROI boxes of PKS (rows 14-16)
        row(g, 17, 'spacing', 'spacing', kind=tk.StringVar, choices=['auto', '1', '0.5'], prefix='spc_', width=24,
            unit=self.t('spacingNote'))
        g = theme.panel(f, self.t('outputsBox')); g.pack(fill='x', padx=8, pady=6)
        row(g, 0, 'outRtdose', 'outRtdose', kind=tk.BooleanVar)
        row(g, 1, 'outHtml', 'outHtml', kind=tk.BooleanVar)
        row(g, 2, 'outNrrd', 'outNrrd', kind=tk.BooleanVar)
        row(g, 3, 'outShots', 'outShots', kind=tk.StringVar, choices=list(SHOT_LEVELS), prefix='shots_', width=44)
        row(g, 4, 'dicomPatient', 'dicomPatient', kind=tk.StringVar, choices=['pseudonym', 'source'], width=12, unit=self.t('dicomPatientNote'))
        self.var('dicomPatient').trace_add('write', lambda *_: self.confirmSourcePatient())
        row(g, 5, 'outputName', 'outputName', kind=tk.StringVar, choices=['pseudonym', 'archive'], prefix='name_', width=30,
            unit=self.t('outputNameNote'))
        row(g, 6, 'skipDone', 'skipDone', kind=tk.BooleanVar)
        row(g, 7, 'sparseMaps', 'sparseMaps', kind=tk.BooleanVar)
        g = theme.panel(f, self.t('notifyBox')); g.pack(fill='x', padx=8, pady=6)
        row(g, 0, 'notifyMode', 'notifyMode', kind=tk.StringVar, choices=['off', 'silent', 'verbose'], prefix='notify_', width=40)
        ttk.Label(g, text=self.t('ntfyTopic')).grid(row=1, column=0, sticky='w', padx=6, pady=2)
        ttk.Entry(g, textvariable=self.var('ntfyTopic'), width=60).grid(row=1, column=1, sticky='w', padx=4)
        ttk.Button(g, text=self.t('notifyTest'), command=self.testNotify).grid(row=1, column=2, padx=4)
        ttk.Label(g, text=self.t('notifyScript')).grid(row=2, column=0, sticky='w', padx=6, pady=2)
        ttk.Entry(g, textvariable=self.var('notifyScript'), width=60).grid(row=2, column=1, sticky='w', padx=4)
        ttk.Button(g, text=self.t('browse'), command=self.pickScript).grid(row=2, column=2, padx=4)
        ttk.Label(g, text=self.t('notifyNote'), foreground=theme.SECONDARY, wraplength=900, justify='left').grid(row=3, column=1, columnspan=2, sticky='w', padx=4)
        g = theme.panel(f, 'BEDROCK'); g.pack(fill='x', padx=8, pady=6)
        ttk.Label(g, text=self.t('bedrockPath')).grid(row=0, column=0, sticky='w', padx=6, pady=2)
        entry = ttk.Entry(g, textvariable=self.var('bedrockPath'), width=60); entry.grid(row=0, column=1, sticky='w', padx=4)
        for ev in ('<FocusOut>', '<Return>'):            # BEDROCK's module imported when the folder is given, not while typed
            entry.bind(ev, lambda e: self.showBedrock())
        ttk.Button(g, text=self.t('browse'), command=lambda: (self.pick('bedrockPath'), self.showBedrock())).grid(row=0, column=2)
        ttk.Label(g, text=self.t('bedrockNote'), foreground=theme.SECONDARY).grid(row=1, column=1, sticky='w', padx=4)
        self.bedrockState = ttk.Label(g, text='', wraplength=700, justify='left')
        self.bedrockState.grid(row=2, column=1, columnspan=2, sticky='w', padx=4, pady=(0, 4))
        self.showBedrock()
        wrapToWidth(self.tabSet)

    def lockReference(self):
        """While the Gamma comparison is on, the TPS-check profile (physicsTps) is ticked and cannot be unticked."""
        box, v = self.profileBoxes.get(TPS_CHECK_PROFILE), self.profileVars.get(TPS_CHECK_PROFILE)
        if box is None:
            return
        try:
            on = bool(self.var('gamma', tk.BooleanVar).get())
        except tk.TclError:
            on = True
        engine = [n for n, v in self.profileVars.items() if v.get() and n not in (TPS_CHECK_PROFILE, GP_PROFILE)]
        on = on and (bool(engine) or not self.profileVars.get(GP_PROFILE, tk.BooleanVar()).get())
        if on:
            v.set(True); box.state(['disabled'])
        else:
            box.state(['!disabled'])

    def saveAs(self):
        p = filedialog.asksaveasfilename(defaultextension='.json', filetypes=[('JSON', '*.json')])
        if p:
            self.saveSettings(p)

    def loadFrom(self):
        p = filedialog.askopenfilename(filetypes=[('JSON', '*.json')])
        if p:
            for k, v in readJson(p, encoding='utf-8').items():
                if k in ('profile', 'profiles'):
                    names = [v] if isinstance(v, str) else v
                    for n, var in self.profileVars.items():
                        var.set(n in names)
                elif k in self.vars and k not in PERSONAL + ('language', 'desktopEntry'):     # the folders stay this window's
                    self.vars[k].set(v)
                elif k in ('tissues', 'pksRoiBoxes', 'fineSlots', 'structColours'):   # kept beside the fields
                    self.s[k] = v
            self.lockReference()

    def resetDefaults(self):
        for k, v in DEFAULTS.items():
            if k in self.vars and k not in ('root', 'out', 'language', 'desktopEntry'):
                self.vars[k].set(v)
        for n, var in self.profileVars.items():
            var.set(n in DEFAULTS['profiles'])
        self.lockReference()

    def tissueRows(self, g, r):
        """The tissue presets (BED constants of their own, saved with the settings; the constants above are the default)
        and the tissue of the targets and of the organs at risk, from row r of the BED panel."""
        ttk.Label(g, text=self.t('tissues')).grid(row=r, column=0, sticky='nw', padx=6, pady=(8, 2))
        box = ttk.Frame(g); box.grid(row=r, column=1, columnspan=2, sticky='w', padx=4, pady=(8, 2))
        tv = ttk.Treeview(box, columns=TISSUE_KEYS, height=3, selectmode='browse')
        tv.heading('#0', text=self.t('tissueName')); tv.column('#0', width=150)
        for k, h in zip(TISSUE_KEYS, ('α/β', 'c', self.t('tissueFastShort'), self.t('tissueSlowShort'))):
            tv.heading(k, text=h); tv.column(k, width=70, anchor='e')
        tv.pack(side='left')
        buttons = ttk.Frame(box); buttons.pack(side='left', padx=6, anchor='n')
        choiceVars = {k: self.var(k, tk.StringVar) for k in ('targetTissue', 'oarTissue')}
        combos = []

        def tissues():
            return dict(self.s.get('tissues') or {})

        def refresh():
            tv.delete(*tv.get_children())
            for name, c in sorted(tissues().items()):
                tv.insert('', 'end', iid=name, text=name, values=[f'{float(c[k]):g}' for k in TISSUE_KEYS])
            values = [self.t('tissueDefault')] + sorted(tissues())
            for cb, k in combos:
                cb.configure(values=values)
                if choiceVars[k].get() not in tissues():
                    choiceVars[k].set('')
                cb.set(choiceVars[k].get() or self.t('tissueDefault'))

        def dialog(name=None):
            c = tissues().get(name) if name else {k: self.var(k).get() for k in TISSUE_KEYS}
            win = tk.Toplevel(self); win.title(self.t('tissueTitle')); win.transient(self)
            nameVar = tk.StringVar(value=name or '')
            ttk.Label(win, text=self.t('tissueName')).grid(row=0, column=0, sticky='w', padx=10, pady=4)
            ttk.Entry(win, textvariable=nameVar, width=24).grid(row=0, column=1, sticky='w', padx=10)
            vals = {}
            for i, k in enumerate(TISSUE_KEYS, 1):
                ttk.Label(win, text=self.t(k)).grid(row=i, column=0, sticky='w', padx=10, pady=2)
                vals[k] = tk.StringVar(value=f'{float(c[k]):g}')
                ttk.Entry(win, textvariable=vals[k], width=10).grid(row=i, column=1, sticky='w', padx=10)

            def ok():
                new = nameVar.get().strip()
                if not re.fullmatch(r'[A-Za-z0-9 _-]+', new) or (new != name and new in tissues()):
                    messagebox.showerror('BEDMAP', self.t('tissueBadName'), parent=win); return
                try:
                    t = {k: float(vals[k].get().replace(',', '.')) for k in TISSUE_KEYS}
                except ValueError:
                    t = None
                if not t or min(t.values()) <= 0:
                    messagebox.showerror('BEDMAP', self.t('tissueBadNumber'), parent=win); return
                all_ = tissues(); all_.pop(name, None); all_[new] = t
                self.s['tissues'] = all_
                for k, v in choiceVars.items():
                    if name and v.get() == name:
                        v.set(new)
                refresh(); win.destroy()
            ttk.Button(win, text='OK', command=ok).grid(row=6, column=1, sticky='e', padx=10, pady=8)

        def delete():
            sel = tv.selection()
            if sel:
                all_ = tissues(); all_.pop(sel[0], None); self.s['tissues'] = all_; refresh()
        ttk.Button(buttons, text=self.t('tissueAdd'), command=dialog).pack(fill='x')
        ttk.Button(buttons, text=self.t('tissueEdit'), command=lambda: tv.selection() and dialog(tv.selection()[0])).pack(fill='x', pady=2)
        ttk.Button(buttons, text=self.t('tissueDelete'), command=delete).pack(fill='x')
        for i, k in enumerate(('targetTissue', 'oarTissue'), 1):
            ttk.Label(g, text=self.t(k)).grid(row=r + i, column=0, sticky='w', padx=6, pady=2)
            cb = ttk.Combobox(g, state='readonly', width=24)
            cb.grid(row=r + i, column=1, sticky='w', padx=4)
            cb.bind('<<ComboboxSelected>>', lambda e, cb=cb, k=k: choiceVars[k].set('' if cb.get() == self.t('tissueDefault') else cb.get()))
            combos.append((cb, k))
        ttk.Label(g, text=self.t('tissueNote'), foreground=theme.SECONDARY, wraplength=700, justify='left').grid(
            row=r + 3, column=0, columnspan=3, sticky='w', padx=6, pady=(0, 4))
        refresh()

    def runArgs(self, plans):
        return runArguments(self.current(), plans, self.outDir(), self.skullOf, getattr(App, 'gpuFound', True),
                            self.s.get('language', 'en'))

    # ---------------------------------------------------------------- 3 run
    def buildRun(self):
        f = self.tabRun
        bar = ttk.Frame(f); bar.pack(fill='x', padx=8, pady=6)
        self.btnRun = ttk.Button(bar, text=self.t('runSel'), command=self.runPlans, style='Primary.TButton'); self.btnRun.pack(side='left')
        ttk.Button(bar, text=self.t('stopSafe'), command=self.stopSafe).pack(side='left', padx=4)
        ttk.Button(bar, text=self.t('stopNow'), command=self.stopNow).pack(side='left')
        self.btnResume = ttk.Button(bar, text=self.t('resume'), command=self.resumeRun); self.btnResume.pack(side='left', padx=4)
        ttk.Button(bar, text=self.t('clearLog'), command=lambda: self.logBox.delete('1.0', 'end')).pack(side='left')
        state = ttk.Frame(f); state.pack(fill='x', padx=8, pady=(0, 6))  # the progress in a row of its own: its text is long
        self.progress = ttk.Progressbar(state, length=180, mode='determinate'); self.progress.pack(side='left')
        self.status = ttk.Label(state, text=self.t('ready')); self.status.pack(side='left', padx=12)
        reg = ttk.Frame(f); reg.pack(fill='x', padx=8, pady=(0, 6))      # a row of its own: still there in a narrow window
        self.btnConfirm = ttk.Button(reg, text='', command=self.openConfirm); self.btnConfirm.pack(side='left')
        ttk.Button(reg, text=self.t('cfReview'), command=self.openReview).pack(side='left', padx=4)
        ttk.Checkbutton(reg, text=self.t('autoConfirm'), variable=self.var('autoConfirm', tk.BooleanVar),
                        command=self.toggleAutoConfirm).pack(side='left', padx=8)
        self.showProgress()
        box = tk.Text(f, wrap='word', font=uiFont(9, fixed=True), background=theme.SUNKEN); sb = ttk.Scrollbar(f, command=box.yview); box.configure(yscrollcommand=sb.set)
        box.pack(side='left', fill='both', expand=True, padx=(8, 0), pady=(0, 8)); sb.pack(side='left', fill='y', pady=(0, 8))
        self.logBox = box
        if self.runner.running():
            self.btnRun.state(['disabled'])

    def startTool(self, args, label, onDone, show=True):
        """Run `python bedmap.py args` in the background, its log on the Run tab (shown at once unless show is False)."""
        if self.runner.running():
            messagebox.showwarning('BEDMAP', self.t('busy')); return False
        if '--dicomPatient' in args and args[args.index('--dicomPatient') + 1] == 'source' and not self.confirmSourcePatient():
            args = list(args); args[args.index('--dicomPatient') + 1] = 'pseudonym'     # a saved choice, declined now
        if not self.saveSettings():
            return False
        self.arrays = {}
        import gc
        gc.collect()
        if show:
            self.nb.select(self.tabRun)
        self.t0, self.label = awakeSeconds(), label
        self.prog = dict(total=None, done=0)
        self.showProgress()
        self.log(f"\n=== {label}  {time.strftime('%Y-%m-%d %H:%M:%S')}\n$ python bedmap.py {' '.join(args)}\n")
        os.makedirs(self.outDir(), exist_ok=True)
        with open(os.path.join(self.outDir(), 'gui_runs.log'), 'a', encoding='utf-8') as fh:
            fh.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {label}: {' '.join(args)}\n")
        self.runner.start(args, onDone)
        self.btnRun.state(['disabled'])
        return True

    def stopAll(self):
        """Stop the run and the session sums, and forget the sums that were waiting for the run."""
        self.pendingSums = {}
        self.runner.stop(); self.sumRunner.stop()

    def stopSafe(self):
        """Ask the run to stop after the plans it is computing (planrun.STOP_FILE in the output folder)."""
        if not self.runner.running():
            messagebox.showinfo('BEDMAP', self.t('nothingRuns')); return
        from . import planrun
        with open(os.path.join(self.outDir(), planrun.STOP_FILE), 'w', encoding='utf-8') as fh:
            fh.write(time.strftime('%Y-%m-%d %H:%M:%S') + '\n')
        self.log(self.t('stopSafeLog') + '\n')
        self.status.config(text=self.t('stopSafeStatus'))
        messagebox.showinfo('BEDMAP', self.t('stopSafeInfo'))

    def stopNow(self):
        """Stop at once, after a confirmation: the plans running are lost (computed again on resume)."""
        if not (self.runner.running() or self.sumRunner.running()):
            messagebox.showinfo('BEDMAP', self.t('nothingRuns')); return
        if messagebox.askyesno('BEDMAP', self.t('stopNowAsk')):
            self.stopAll()
            self.log(self.t('stopNowLog') + '\n')

    def lastRunFile(self):
        return os.path.join(self.outDir(), 'gui_lastRun.json')

    def resumeRun(self):
        """Run the last plan run's plans and settings again with skipDone: the plans done are kept, the rest computed."""
        if self.runner.running():
            messagebox.showwarning('BEDMAP', self.t('busy')); return
        try:
            with open(self.lastRunFile(), encoding='utf-8') as fh:
                last = json.load(fh)
        except (OSError, ValueError):
            messagebox.showinfo('BEDMAP', self.t('resumeNone')); return
        args = [x for x in last['args'] if x != '--skipDone'] + ['--skipDone']
        done = self.plansDone(last['plans'], last['profiles'])
        left = len(last['plans']) - done
        if not left:
            messagebox.showinfo('BEDMAP', self.t('resumeAllDone', n=len(last['plans']))); return
        if not messagebox.askyesno('BEDMAP', self.t('resumeAsk', d=done, n=len(last['plans']), k=left)):
            return
        self.startTool(args, self.t('resumeLabel', k=left), lambda code: (self.refreshResults(), self.trySums()))

    def plansDone(self, plans, profiles):
        """How many of the plans (inventory ids) have a finished run of every profile in the output folder."""
        from . import inventory, planrun
        inv = self.inventoryDict()
        rows = {inventory.planId(r): r for r in inv['plans']}
        out = self.outDir(); name = self.current().get('outputName', 'pseudonym')
        return sum(1 for p in plans if p in rows and all(planrun.isDone(out, rows[p], inv, name, n) for n in profiles))

    def runPlans(self):
        plans = [i for i in self.planTree.get_children() if i in self.ticked]
        if not plans:
            messagebox.showinfo('BEDMAP', self.t('pickPlans')); return
        if not self.current().get('profiles'):
            messagebox.showinfo('BEDMAP', self.t('noProfile')); return
        if self.runner.running():
            messagebox.showwarning('BEDMAP', self.t('busy')); return
        if self.badNumbers():
            return
        c = self.current()
        try:                                             # the calibration: both the dose rate and its date, or neither
            from . import planrun
            planrun.calibrationFromSettings(dict(calibrationGyPerMin=str(c.get('calibrationGyPerMin') or '').strip().replace(',', '.') or None,
                                                 calibrationDate=c.get('calibrationDate')))
        except ValueError:
            messagebox.showerror('BEDMAP', self.t('calibBad')); return
        if c.get('fullTail') and not messagebox.askyesno('BEDMAP', self.t('fullTailConfirm', f=float(c.get('tailFloorPct') or 1.0))):
            return
        from . import sessions
        groups = self.sessionPatients(plans)
        args = self.runArgs(plans)
        if not self.startTool(args, self.t('nPlans', n=len(plans)), lambda code: (self.refreshResults(), self.trySums())):
            return
        try:                                             # for Resume (also after the window is closed)
            with open(self.lastRunFile(), 'w', encoding='utf-8') as fh:
                json.dump(dict(plans=list(plans), profiles=list(self.current().get('profiles') or []), args=args), fh)
        except OSError:
            pass
        if groups:                                       # sums: their registrations queued now, the sums after the runs
            sessions.requestRegistrations(self.inventoryDict(), self.outDir(), set(groups))
            self.pendingSums = dict(getattr(self, 'pendingSums', {}), **{p: [x for x in self.current()['profiles'] if x != GP_PROFILE] for p in groups})
        self.coregStart(plans + [sessions.planId(m[0][0]) for m in groups.values()])

    def poll(self):
        try:
            self.pollOnce()
            self.lockFolders()
        finally:
            self.after(300, self.poll)

    def lockFolders(self):
        """The data and output folders are fixed while plans or session sums run or wait: the run writes to the folder
        it started with."""
        locked = self.runner.running() or self.sumRunner.running() or bool(getattr(self, 'pendingSums', {}))
        if locked != getattr(self, 'foldersLocked', None):
            self.foldersLocked = locked
            for w in getattr(self, 'folderWidgets', []):
                w.state(['disabled'] if locked else ['!disabled'])

    def pollOnce(self):
        try:
            while True:
                item = self.runner.q.get_nowait()
                if isinstance(item, tuple) and item[0] == 'done':
                    _, code, cb = item
                    self.log(self.t('logDone', c=code, s=hms(awakeSeconds() - self.t0)))
                    from . import planrun
                    self.status.config(text=self.t('stoppedSafe') if code == planrun.STOPPED_CODE else
                                       self.t('finished', label=self.label, c=code)); self.btnRun.state(['!disabled'])
                    cb(code)
                    self.notifyIfIdle()
                else:
                    self.log(item)
                    if self.countProgress(item):
                        self.trySums()                    # a plan has finished: a sum may be ready now
                        m = re.search(r'\] -> (.+?)\s*$', item)
                        if m:
                            p = getattr(self, 'prog', {})
                            self.notify('plan', self.t('notifyPlan', d=p.get('done', 0), n=p.get('total') or '?'))
        except queue.Empty:
            pass
        try:
            while True:
                item = self.sumRunner.q.get_nowait()
                if isinstance(item, tuple) and item[0] == 'done':
                    _, code, cb = item
                    self.log(self.t('sumDone', c=code) + '\n')
                    cb(code)
                    self.notify('sum', self.t('sumDone', c=code).strip('= '))
                    self.notifyIfIdle()
                else:
                    self.log('[Σ] ' + item)
        except queue.Empty:
            pass
        self.coregPoll()
        if self.runner.running():
            self.status.config(text=self.t('running', label=self.label, s=hms(awakeSeconds() - self.t0)) + self.etaText())

    def countProgress(self, line):
        """Plans x profiles of a run (from its first line) and how many have finished, from the run's own lines."""
        p = getattr(self, 'prog', None)
        if p is None:
            return False
        m = re.search(r'^(\d+) plans x (\d+) profiles', line)
        if m:
            p['total'] = int(m.group(1)) * int(m.group(2)); self.showProgress(); return False
        if re.search(r'\[\s*\d+ s\] -> |already computed, skipped|  not run: |profile \S+: ERROR', line):
            p['done'] += 1; self.showProgress()
            return True
        return False

    def showProgress(self):
        p = getattr(self, 'prog', None) or {}
        try:
            self.progress.configure(maximum=max(p.get('total') or 1, 1), value=min(p.get('done', 0), p.get('total') or 0))
        except (tk.TclError, AttributeError):
            pass

    def etaText(self):
        """'; 3/10 done, about 0:21:30 left, 0:30:00 in all, ends at 03:41' once a plan has finished."""
        p = getattr(self, 'prog', None) or {}
        total, done = p.get('total'), p.get('done', 0)
        if not total:
            return ''
        if not done:
            return '; ' + self.t('etaStart', d=done, n=total)
        spent = awakeSeconds() - self.t0                  # awake time: a sleep in between does not count
        whole = spent / done * total
        return '; ' + self.t('eta', d=done, n=total, r=hms(max(whole - spent, 0)), t=hms(whole),
                              e=time.strftime('%H:%M', time.localtime(time.time() + max(whole - spent, 0))))

    def onClose(self):
        if (self.runner.running() or self.sumRunner.running()) and not messagebox.askyesno('BEDMAP', self.t('quitRunning')):
            return
        self.runner.stop(); self.sumRunner.stop(); self.saveSettings(); self.destroy()


def desktopExec(path):
    r"""`path` as the Exec of a desktop entry: one quoted argument (\ " ` $ escaped, % doubled), then backslashes doubled
    as in every string value."""
    quoted = '"' + ''.join('\\' + c if c in '\\"`$' else c for c in path).replace('%', '%%') + '"'
    return quoted.replace('\\', '\\\\')


def desktopEntry(folder=None):
    """Linux: <data home>/applications/bedmap.desktop, so that the dock shows the BEDMAP mark beside the window (GNOME
    and KDE take an application's icon from the entry whose StartupWMClass is the window's class) and BEDMAP is listed
    among the applications.  It starts BEDMAP with the Python that wrote it, which has every package BEDMAP needs
    wherever its environment lives.  The first start on Linux asks; while the setting is on, every start checks the
    entry and writes it only when it differs (the folder or the Python has moved); removeDesktopEntry when the setting
    is turned off."""
    folder = folder or os.path.join(os.environ.get('XDG_DATA_HOME') or os.path.join(os.path.expanduser('~'), '.local', 'share'),
                                    'applications')
    text = '\n'.join(['[Desktop Entry]', 'Type=Application', 'Name=BEDMAP',
                      'Comment=Biologically Effective Dose Mapping & Analysis Package',
                      'Exec=' + desktopExec(sys.executable) + ' -X utf8 ' + desktopExec(os.path.join(REPO, 'bedmap.py')) + ' gui',
                      'Path=' + REPO.replace('\\', '\\\\'),
                      'Icon=' + os.path.join(HERE, 'assets', 'bedmapMark.png').replace('\\', '\\\\'),
                      'Terminal=false', 'Categories=Science;MedicalSoftware;', 'StartupWMClass=Bedmap', ''])
    path = os.path.join(folder, 'bedmap.desktop')
    try:
        with open(path, encoding='utf-8') as f:
            if f.read() == text:
                return path
    except OSError:
        pass
    try:
        os.makedirs(folder, exist_ok=True)
        with open(path, 'w', encoding='utf-8') as f:
            f.write(text)
    except OSError:                                    # a read-only home: the window works without it
        return None
    return path


def chosenPython():
    """The Python chosen for the starters (PYTHON_FILE), or ''."""
    try:
        with open(PYTHON_FILE, encoding='utf-8') as f:
            return f.readline().strip()
    except (OSError, ValueError):
        return ''


def choosePython(path):
    """Keep `path` as the starters' Python, or forget the choice when it is empty; returns a problem, or ''."""
    try:
        if path:
            os.makedirs(os.path.dirname(PYTHON_FILE), exist_ok=True)
            with open(PYTHON_FILE, 'w', encoding='utf-8') as f:
                f.write(path + '\n')
        elif os.path.exists(PYTHON_FILE):
            os.remove(PYTHON_FILE)
    except OSError as e:
        return str(e)
    return ''


def missingPackages(python):
    """The packages of NEEDED this Python lacks, asked of it; None when it does not run as Python."""
    ask = f'import importlib.util as u; print(" ".join(n for n in {NEEDED!r} if u.find_spec(n) is None))'
    try:
        done = subprocess.run([python, '-c', ask], capture_output=True, text=True, timeout=60)
    except (OSError, subprocess.SubprocessError):
        return None
    return done.stdout.split() if done.returncode == 0 else None


def removeDesktopEntry(folder=None):
    """The desktop entry removed, when it is the one BEDMAP wrote (its window class); a file someone else made stays."""
    folder = folder or os.path.join(os.environ.get('XDG_DATA_HOME') or os.path.join(os.path.expanduser('~'), '.local', 'share'),
                                    'applications')
    path = os.path.join(folder, 'bedmap.desktop')
    try:
        with open(path, encoding='utf-8') as f:
            lines = f.read().splitlines()
        ours = 'Name=BEDMAP' in lines and 'StartupWMClass=Bedmap' in lines
        if ours:
            os.remove(path)
    except OSError:
        pass


def main():
    if sys.platform == 'win32':
        try:
            import ctypes
            ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID('BEDMAP')   # the taskbar shows BEDMAP's icon, not Python's
        except (AttributeError, OSError):
            pass
    try:
        App().mainloop()
    except Exception:  # noqa: BLE001  (without a console the error would vanish)
        import traceback
        text = traceback.format_exc()
        with open(os.path.join(os.path.expanduser('~'), 'bedmap_error.log'), 'a', encoding='utf-8') as f:
            f.write(time.strftime('%Y-%m-%d %H:%M:%S\n') + text + '\n')
        try:
            root = tk.Tk(); root.withdraw(); messagebox.showerror('BEDMAP', text[-1500:]); root.destroy()
        except Exception:  # noqa: BLE001
            pass
        raise


if __name__ == '__main__':
    main()
