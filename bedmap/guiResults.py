# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""Tab 4 of the window, Results (summary, structures, DVH and BED-VH, dose and BED slices, drawing a structure), and
the DICOM RT agreement tab's frame."""

import json
import os
import shutil
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

import numpy as np

from . import maps
from . import structures
from . import theme
from .bed import DEFAULTS as BED_DEFAULTS, sfed as bedSfed
from .files import SUM_KIND, readCsv
from .files import readJson
from .inventory import planId
from .structures import ROLES
from .guiCommon import GP_PROFILE, METRICS, TPS_CHECK_PROFILE, attachZoomPan, copyable, fitScreen, grabWhenShown, gyAb, gyAbTex, isNumber, openPath, rounded, uiFont
from .guiPanels import FollowImage, AgreementPanel
from .guiText import SUMMARY_KEYS, TEXT, engineText


class ResultsTab:
    """Methods of App (bedmap.gui)."""

    # ---------------------------------------------------------------- 4 results
    def buildResults(self):
        f = self.tabRes
        left = ttk.Frame(f); left.pack(side='left', fill='y', padx=8, pady=6)
        ttk.Label(left, text=self.t('plansList')).pack(anchor='w')
        self.resList = tk.Listbox(left, width=34, exportselection=False); self.resList.pack(fill='y', expand=True)
        self.resList.bind('<<ListboxSelect>>', lambda e: self.showPlan())
        ttk.Button(left, text=self.t('refresh'), command=self.refreshResults).pack(fill='x', pady=2)
        ttk.Button(left, text=self.t('openReport'), command=self.openReport).pack(fill='x', pady=(0, 2))
        ttk.Button(left, text=self.t('openFolder'), command=self.openFolder).pack(fill='x')
        ttk.Button(left, text=self.t('exportCsv'), command=self.exportCsv).pack(fill='x', pady=2)
        ttk.Button(left, text=self.t('writeRtdose'), command=self.writeRtdose).pack(fill='x', pady=(0, 2))
        ttk.Button(left, text=self.t('allPlans'), command=self.openSummary).pack(fill='x')
        right = ttk.Notebook(f); right.pack(side='left', fill='both', expand=True, padx=(0, 8), pady=6)
        sumBox = ttk.Frame(right)                                       # with scroll bars both ways
        self.resSum = ttk.Treeview(sumBox, columns=('k', 'v', 'r'), show='headings')
        sy = ttk.Scrollbar(sumBox, orient='vertical', command=self.resSum.yview)
        sx = ttk.Scrollbar(sumBox, orient='horizontal', command=self.resSum.xview)
        self.resSum.configure(yscrollcommand=sy.set, xscrollcommand=sx.set)
        sx.pack(side='bottom', fill='x'); sy.pack(side='right', fill='y'); self.resSum.pack(side='left', fill='both', expand=True)
        self.resSum.heading('k', text=self.t('quantity')); self.resSum.heading('v', text=self.t('value'))
        self.resSum.column('k', width=430, stretch=False); self.resSum.column('v', width=520); self.resSum.column('r', width=180)
        self.resSum.heading('r', text='')
        right.add(sumBox, text=self.t('tabSummary')); copyable(self, self.resSum)
        st = ttk.Frame(right); right.add(st, text=self.t('tabStructures'))
        self.resStruct = ttk.Treeview(st, show='headings'); copyable(self, self.resStruct)
        xs = ttk.Scrollbar(st, orient='horizontal', command=self.resStruct.xview); self.resStruct.configure(xscrollcommand=xs.set)
        xs.pack(side='bottom', fill='x'); self.resStruct.pack(fill='both', expand=True)
        dv = ttk.Frame(right); right.add(dv, text=self.t('tabDvh')); self.buildDvh(dv)
        sl = ttk.Frame(right); right.add(sl, text=self.t('tabSlice')); self.buildSlice(sl)
        self.resRight, self.sliceTab = right, sl
        self.refreshResults()

    def plansDir(self):
        return os.path.join(self.outDir(), 'plans')

    def refreshResults(self):
        self.resList.delete(0, 'end')
        d = self.plansDir()
        if os.path.isdir(d):
            for n in sorted(os.listdir(d)):
                if os.path.exists(os.path.join(d, n, 'summary.json')):
                    self.resList.insert('end', n)

    def selPlan(self):
        i = self.resList.curselection()
        return os.path.join(self.plansDir(), self.resList.get(i[0])) if i else None

    def showPlan(self):
        p = self.selPlan()
        if not p:
            return
        s = readJson(os.path.join(p, 'summary.json'), encoding='utf-8')
        self.ab = float(s.get('settings', {}).get('alphaBeta', self.s.get('alphaBeta', BED_DEFAULTS['alphaBeta'])))
        t = self.resSum; t.delete(*t.get_children())
        if s.get('kind') == SUM_KIND:                    # a sum of sessions: its plans first, then the maxima per treatment
            t.insert('', 'end', values=(self.t('sumOf'), s.get('pseudonym', '')))
            for m in s.get('members', []):
                peak = f"; {self.t('fxPeak')} {m['maxBed']:.1f}" if m.get('maxBed') is not None else ''
                t.insert('', 'end', values=(f"  t{m['t']} s{m['s']} f{m['f']}", f"{m['plan']}  ({m.get('treatmentDate') or '-'}{peak}; "
                                            f"{self.t('cfMethod_' + m['method']) if m['method'] != 'reference' else self.t('sumRef')})"))
            for tn in s.get('treatments', []):
                t.insert('', 'end', values=(self.t('sumMaxT', t=tn, gyab=gyAb(self.ab)), f"{s.get(f'maxBed_t{tn}', float('nan')):.1f}"))
        for k in SUMMARY_KEYS:
            if s.get('kind') == SUM_KIND and k in ('plan', 'skull', 'order'):
                continue
            if k == 'check' and isinstance(s.get(k), dict):
                ref = s.get('checkReference') or {}
                refRows = dict(self.checkRows(ref['check'])) if ref.get('check') else {}
                t.heading('r', text=self.t('refCol', p=ref['profile']) if refRows else '')
                for label, value in self.checkRows(s[k]):
                    t.insert('', 'end', values=(label, value, refRows.get(label, '')))
            elif k in s:
                t.insert('', 'end', values=(self.t('s_' + k, gyab=gyAb(self.ab)), self.summaryValue(k, s[k])))
                if k == 'maxBed':                     # several fractions in one archive: each fraction's own
                    for fx in s.get('fractions') or []:
                        t.insert('', 'end', values=('  ' + self.t('fxMaxBed', k=fx['fraction'], d=fx.get('date') or '-',
                                                                  gyab=gyAb(self.ab)), f"{fx['maxBed']:.1f}"))
        self.fillStructures(p); self.fillDvh(p); self.loadSlices(p)

    def summaryValue(self, k, v):
        """One summary entry as text: volumes in cm³, codes translated, nested values in words."""
        if k.endswith('Mm3') and isinstance(v, (int, float)):
            return f'{v / 1000:.3f}'
        if k in ('order', 'pauseModel') and isinstance(v, str):
            return self.t('opt_' + v) if 'opt_' + v in TEXT['en'] else v
        if k == 'flags':
            return '; '.join(engineText(x, self.s.get('language', 'en')) for x in v) if v else self.t('none')
        if k == 'settings':
            return self.t('set_text', ab=v['alphaBeta'], c=v['partition'], f=v['fastHalfLife'], sl=v['slowHalfLife'])
        if k == 'orderSensitivityPct':
            return ', '.join(f'{self.t("opt_" + n)} {x:+.2f} %' for n, x in v.items()) or self.t('orderNotComputed')
        if k == 'focusVsRtplanPct' and isinstance(v, dict):
            return self.t('rate_text', m=v['median'], lo=v['min'], hi=v['max'])
        if k in ('skull', 'bedrock') and isinstance(v, str):
            return engineText(v, self.s.get('language', 'en'))
        if v is None:
            return '—'
        if isinstance(v, float):
            return f'{v:.4g}'
        if isinstance(v, (dict, list)):
            return json.dumps(rounded(v), ensure_ascii=False)[:600]
        return v

    def checkRows(self, v):
        """The comparison with the TPS RTDOSE, one (label, value) row per item."""
        rows = [(self.t('chk_gamma', k=n), f"{100 * g['passRate']:.1f}") for n, g in v.get('gamma', {}).items()]
        for lev, x in sorted(((float(a), x) for a, x in v.get('bands', {}).items()), reverse=True):
            rows.append((self.t('chk_band', lev=f'{100 * lev:g}'), f'{100 * x:.2f}'))
        if 'dice50' in v:
            rows.append((self.t('chk_dice'), f"{v['dice50']:.3f}"))
        if 'diceShiftMm' in v:
            rows.append((self.t('chk_shift'), f"{v['diceShiftMm']:.2f}"))
        if 'maxGy' in v:
            rows.append((self.t('chk_max'), f"{v['maxGy']['engine']:.2f} / {v['maxGy']['rtdose']:.2f}"))
        return rows

    def fillStructures(self, p):
        t = self.resStruct; t.delete(*t.get_children())
        f = os.path.join(p, 'structures.csv')
        if not os.path.exists(f):
            t['columns'] = ('msg',); t.heading('msg', text=self.t('noStructures')); return
        rows = readCsv(f, encoding='utf-8')
        u = gyAb(self.ab)
        cols = [('structure', self.t('col_structure'), None), ('role', self.t('col_role'), 'role'), ('voxels', self.t('col_voxels'), '{:.0f}'),
                ('contourMm3', self.t('col_contour'), 'cc')]
        cols += [(k, f'{k} (Gy)', '{:.2f}') for k in ('Dmin', 'Dmean', 'Dmax', 'D98', 'D2')]
        cols += [('V10mm3', 'V10 Gy (cm³)', 'cc'), ('V12mm3', 'V12 Gy (cm³)', 'cc')]
        cols += [(k, f'{k} ({u})', '{:.1f}') for k in ('BEDmin', 'BEDmean', 'BEDmax')]
        cols += [(k, f'{k} (Gy)', '{:.2f}') for k in ('SFEDmin', 'SFEDmean', 'SFEDmax')]
        cols += [('protraction', self.t('col_protraction'), '{:.3f}')]
        cols = [c for c in cols if not rows or c[0] in rows[0]]
        t['columns'] = [c[0] for c in cols]
        for key, head, _ in cols:
            t.heading(key, text=head); t.column(key, width=170 if key == 'structure' else 100, stretch=False, anchor='w' if key == 'structure' else 'e')

        def fmt(x, how):
            if how == 'role':
                return self.t('role_' + x) if x in ROLES else x
            if how is None or not isNumber(x):
                return x
            return f'{float(x) / 1000:.3f}' if how == 'cc' else how.format(float(x))
        for r in rows:
            t.insert('', 'end', values=[fmt(r[k], how) for k, _, how in cols])

    # DVH / BED-VH
    def buildDvh(self, f):
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        from matplotlib.figure import Figure
        side = ttk.Frame(f); side.pack(side='left', fill='y', padx=4, pady=4)
        ttk.Label(side, text=self.t('structures')).pack(anchor='w')
        self.dvhList = tk.Listbox(side, selectmode='extended', width=34, exportselection=False); self.dvhList.pack(fill='y', expand=True)
        self.dvhList.bind('<<ListboxSelect>>', lambda e: self.drawDvh())
        self.dvhRel = tk.BooleanVar(value=True)
        ttk.Checkbutton(side, text=self.t('volPct'), variable=self.dvhRel, command=self.drawDvh).pack(anchor='w')
        main = ttk.Frame(f); main.pack(side='left', fill='both', expand=True)
        cur = ttk.Frame(main); cur.pack(side='bottom', fill='x', padx=4, pady=4)
        self.dvhAt = {'dose': tk.StringVar(value='12'), 'bed': tk.StringVar(value=''), 'sfed': tk.StringVar(value='12')}
        self.dvhAtUnit = {}
        for m in METRICS:
            ttk.Label(cur, text=self.metricName(m) + ':').pack(side='left', padx=(0 if m == 'dose' else 8, 2))
            e = ttk.Entry(cur, textvariable=self.dvhAt[m], width=8); e.pack(side='left')
            e.bind('<Return>', lambda ev: self.moveCursors()); e.bind('<FocusOut>', lambda ev: self.moveCursors())
            self.dvhAtUnit[m] = ttk.Label(cur, text='Gy'); self.dvhAtUnit[m].pack(side='left', padx=(2, 0))
        note = ttk.Label(main, text=self.t('cursorNote'), foreground=theme.SECONDARY, justify='left')   # under the boxes: wraps
        note.pack(side='bottom', fill='x', padx=4, before=cur)
        main.bind('<Configure>', lambda e: note.configure(wraplength=max(200, e.width - 12)), add='+')
        self.dvhRead = ttk.Treeview(main, show='headings', height=4)
        rx = ttk.Scrollbar(main, orient='horizontal', command=self.dvhRead.xview); self.dvhRead.configure(xscrollcommand=rx.set)
        rx.pack(side='bottom', fill='x', padx=4); self.dvhRead.pack(side='bottom', fill='x', padx=4)
        copyable(self, self.dvhRead)
        self.dvhFig = Figure(figsize=(9, 5)); self.dvhAx = self.dvhFig.subplots(1, len(METRICS))
        self.dvhCanvas = FigureCanvasTkAgg(self.dvhFig, master=main); self.dvhCanvas.get_tk_widget().pack(side='top', fill='both', expand=True)
        self.dvhCanvas.mpl_connect('resize_event', lambda e: (self.dvhFig.tight_layout(), self.dvhCanvas.draw_idle()))  # labels fit any size
        self.dvhCanvas.mpl_connect('button_press_event', self.onDvhPress)
        self.dvhCanvas.mpl_connect('motion_notify_event', self.onDvhMove)
        self.dvhCanvas.mpl_connect('button_release_event', self.onDvhRelease)
        self.dvh, self.dvhSlots = {}, {}

    def fillDvh(self, p):
        self.dvh = {}
        try:                                              # the run's slots (summary), else the plan's list now
            s = readJson(os.path.join(p, 'summary.json'), encoding='utf-8')
            self.dvhSlots = s.get('structureSlots') or self.planSlots(s.get('plan'))
        except (OSError, ValueError):
            self.dvhSlots = {}
        f = os.path.join(p, 'dvh.csv')
        if os.path.exists(f):
            for r in readCsv(f, encoding='utf-8'):
                self.dvh.setdefault(r['structure'], {}).setdefault(r['metric'], []).append((float(r['level']), float(r['volume_mm3'])))
        self.dvhList.delete(0, 'end')
        for n in sorted(self.dvh):
            self.dvhList.insert('end', n)
        if self.dvh:
            self.dvhList.selection_set(0)
            self.nearMinimum()
        self.drawDvh()

    def dvhLevel(self, metric):
        try:
            return float(self.dvhAt[metric].get().replace(',', '.'))
        except ValueError:
            return None

    def metricName(self, m):
        return {'dose': self.t('dose'), 'bed': 'BED', 'sfed': 'SFED'}[m]

    def onDvhPress(self, ev):
        """Click or drag on a panel: its cursor follows the mouse."""
        if ev.button != 1:
            return
        self.dvhDrag = next((m for ax, m in zip(self.dvhAx, METRICS) if ev.inaxes is ax), None)
        self.onDvhMove(ev)

    def onDvhMove(self, ev):
        m = getattr(self, 'dvhDrag', None)
        if m is None or ev.xdata is None or ev.inaxes is not dict(zip(METRICS, self.dvhAx))[m]:
            return
        self.dvhAt[m].set(f'{max(ev.xdata, 0):.2f}'); self.moveCursors()

    def onDvhRelease(self, ev):
        self.dvhDrag = None

    def nearMinimum(self, fraction=0.98):
        """Every panel's cursor at the level that covers `fraction` of the first selected structure (D98, BED98, SFED98:
        ICRU 91's near-minimum dose for stereotactic treatments)."""
        names = [self.dvhList.get(i) for i in self.dvhList.curselection()]
        for m in METRICS:
            pts = self.dvh.get(names[0], {}).get(m) if names else None
            if pts:
                x, v = np.array(pts).T
                self.dvhAt[m].set(f'{float(np.interp(fraction * v.max(), v[::-1], x[::-1])):.2f}')

    def drawDvh(self):
        """Curves of the selected structures; cursors and readout table by moveCursors."""
        ab = getattr(self, 'ab', BED_DEFAULTS['alphaBeta'])
        if not self.dvhAt['bed'].get():
            self.dvhAt['bed'].set(f'{12 + 144 / ab:.2f}')        # BED of 12 Gy given at once
        self.dvhAtUnit['bed'].config(text=gyAb(ab))
        names = [self.dvhList.get(i) for i in self.dvhList.curselection()]
        self.dvhCurves, self.dvhCursor = {}, {}
        for k, (ax, metric) in enumerate(zip(self.dvhAx, METRICS)):
            xl = f'BED ({gyAbTex(ab)})' if metric == 'bed' else f'{self.metricName(metric)} (Gy)'
            ax.clear(); ax.set_xlabel(xl); ax.grid(alpha=.3)
            if k == 0:                                     # one volume axis label: the three plots share it
                ax.set_ylabel(self.t('volumePct') if self.dvhRel.get() else self.t('volumeCc'))
            for n in names:
                pts = self.dvh.get(n, {}).get(metric)
                if not pts:
                    continue
                x, v = np.array(pts).T
                self.dvhCurves.setdefault(n, {})[metric] = (x, v)
                ax.plot(x, 100 * v / v.max() if self.dvhRel.get() and v.max() > 0 else v / 1000, label=n,
                        color=self.slotColour(self.dvhSlots.get(n)))
            self.dvhCursor[metric] = ax.axvline(self.dvhLevel(metric) or 0, color=theme.TEXT_SOFT, lw=0.8, ls='--')
            ax.set_title({'dose': 'DVH', 'bed': 'BED-VH', 'sfed': 'SFED-VH'}[metric])
            if names:
                ax.legend(fontsize=7)
        self.dvhFig.tight_layout()
        t = self.dvhRead
        cols, heads = ['s'], [self.t('col_structure')]
        for m in METRICS:
            cols += [m, m + 'p', m + 'c']
            heads += [f'BED ({gyAb(ab)})' if m == 'bed' else f'{self.metricName(m)} (Gy)', '%', 'cm³']
        t['columns'] = cols
        for c, h in zip(cols, heads):
            t.heading(c, text=h)
            t.column(c, width=170 if c == 's' else 112 if c in METRICS else 58 if c.endswith('p') else 84, anchor='w' if c == 's' else 'e')
        self.moveCursors()

    def moveCursors(self):
        """Cursor lines and the readout table at the levels in the boxes; no redraw of the curves (fast while dragging)."""
        for m, line in getattr(self, 'dvhCursor', {}).items():
            at = self.dvhLevel(m)
            line.set_visible(at is not None)
            if at is not None:
                line.set_xdata([at, at])
        self.dvhCanvas.draw_idle()
        t = self.dvhRead; t.delete(*t.get_children())
        for n, curves in getattr(self, 'dvhCurves', {}).items():
            vals = [n]
            for m in METRICS:
                at = self.dvhLevel(m)
                if at is None or m not in curves:
                    vals += ['', '', '']; continue
                x, v = curves[m]
                vol = float(np.interp(at, x, v, right=0.0))
                vals += [f'{at:.2f}', f'{100 * vol / v.max() if v.max() > 0 else 0:.1f}', f'{vol / 1000:.3f}']
            t.insert('', 'end', values=vals)

    # slices
    def buildSlice(self, f):
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        from matplotlib.figure import Figure
        bar = ttk.Frame(f); bar.pack(fill='x', padx=4, pady=4)
        self.sliceQty = tk.StringVar(value='dose'); self.sliceAxis = tk.IntVar(value=0); self.sliceIdx = tk.IntVar(value=0)
        self.sliceLevel = tk.DoubleVar(value=12.0)
        self.levels, self.levelOf = {}, 'dose'          # isodose level per quantity: 12 Gy and its BED given at once
        ttk.Radiobutton(bar, text=self.t('dose'), variable=self.sliceQty, value='dose', command=self.onQuantity).pack(side='left')
        ttk.Radiobutton(bar, text='BED', variable=self.sliceQty, value='bed', command=self.onQuantity).pack(side='left')
        self.sfedRadio = ttk.Radiobutton(bar, text='SFED', variable=self.sliceQty, value='sfed', command=self.onQuantity)
        self.sfedRadio.pack(side='left')
        self.sliceOrder = tk.StringVar(value='')        # BED / SFED of another delivery order (setting compareOrders)
        self.sliceOrderBox = ttk.Combobox(bar, textvariable=self.sliceOrder, width=26, state='readonly')
        self.sliceOrderBox.bind('<<ComboboxSelected>>', lambda e: self.drawSlice())
        self.orderArrays, self.orderChoices = {}, {}
        self.viewButtons = []
        for a in range(3):
            b = ttk.Radiobutton(bar, text='', variable=self.sliceAxis, value=a, command=self.toMax)
            b.pack(side='left', padx=(8 if a == 0 else 0, 0)); self.viewButtons.append(b)
        ttk.Label(bar, text=self.t('isodose')).pack(side='left')
        ttk.Entry(bar, textvariable=self.sliceLevel, width=7).pack(side='left')
        ttk.Button(bar, text=self.t('draw'), command=self.drawSlice).pack(side='left', padx=4)
        ttk.Button(bar, text=self.t('toMax'), command=self.toMax).pack(side='left')
        # second row: the planning MR under the dose (off by default), the structures, the view and its picture
        bar2 = ttk.Frame(f); bar2.pack(fill='x', padx=4, pady=(0, 4))
        self.mrOn = tk.BooleanVar(value=False); self.mrStack = tk.StringVar(value='')
        ttk.Checkbutton(bar2, text=self.t('mrUnder'), variable=self.mrOn, command=self.drawSlice).pack(side='left', padx=(0, 2))
        self.mrStackBox = ttk.Combobox(bar2, textvariable=self.mrStack, width=30, state='readonly')
        self.mrStackBox.pack(side='left', padx=(0, 10)); self.mrStackBox.bind('<<ComboboxSelected>>', lambda e: self.drawSlice())
        self.structButton = ttk.Menubutton(bar2, text=self.t('sliceStructs'))
        self.structMenu = tk.Menu(self.structButton, tearoff=0); self.structButton['menu'] = self.structMenu
        self.structButton.pack(side='left', padx=(0, 10)); self.structShown = {}
        ttk.Button(bar2, text=self.t('viewReset'), command=self.resetSliceView).pack(side='left')
        ttk.Button(bar2, text=self.t('savePng'), command=self.saveSlicePng).pack(side='left', padx=4)
        # third row: the colour wash
        bar3 = ttk.Frame(f); bar3.pack(fill='x', padx=4, pady=(0, 4))
        self.washAlpha = tk.DoubleVar(value=0.45); self.washMax = tk.StringVar(value=''); self.washFloor = tk.StringVar(value='10')
        ttk.Label(bar3, text=self.t('washAlpha')).pack(side='left')
        ttk.Scale(bar3, from_=0, to=1, variable=self.washAlpha, length=110, command=lambda v: self.drawSlice()).pack(side='left', padx=(2, 10))
        ttk.Label(bar3, text=self.t('washMax')).pack(side='left')
        e = ttk.Entry(bar3, textvariable=self.washMax, width=7); e.pack(side='left', padx=(2, 10)); e.bind('<Return>', lambda ev: self.drawSlice())
        ttk.Label(bar3, text=self.t('washFloor')).pack(side='left')
        e = ttk.Entry(bar3, textvariable=self.washFloor, width=5); e.pack(side='left', padx=(2, 10)); e.bind('<Return>', lambda ev: self.drawSlice())
        hint = ttk.Label(f, text=self.t('viewHint'), foreground=theme.SECONDARY, justify='left')   # a row of its own: wraps
        hint.pack(fill='x', padx=6, pady=(0, 2))
        f.bind('<Configure>', lambda e: hint.configure(wraplength=max(200, e.width - 16)), add='+')
        self.drawBar = tk.Frame(f, background=theme.ACTIVE_SOFT)         # shown while a structure is being drawn
        self.drawInfo = tk.Label(self.drawBar, text='', background=theme.ACTIVE_SOFT, justify='left', anchor='w')
        self.drawInfo.pack(side='left', padx=6, pady=3)
        for key, cmd in (('drawCancel', self.cancelDrawing), ('drawSave', self.saveDrawing), ('drawClearSlice', self.clearDrawnSlice),
                         ('drawUndo', self.undoDrawPoint), ('drawClose', self.closeDrawnContour)):
            ttk.Button(self.drawBar, text=self.t(key), command=cmd).pack(side='right', padx=2, pady=2)
        self.drawing = None
        self.sliceScale = ttk.Scale(f, from_=0, to=1, orient='horizontal', command=self.onSlider); self.sliceScale.pack(fill='x', padx=4)
        self.sliceFig = Figure(figsize=(7, 6)); self.sliceAx = self.sliceFig.add_subplot(111)
        self.sliceCanvas = FigureCanvasTkAgg(self.sliceFig, master=f); self.sliceCanvas.get_tk_widget().pack(fill='both', expand=True)
        self.sliceView, self.sliceMaskCache = None, {}
        attachZoomPan(self.sliceCanvas, lambda: getattr(self, 'sliceAx', None), self.keepSliceView,
                      panButton=lambda: 2 if self.drawing else 1)
        self.sliceCanvas.mpl_connect('button_press_event', self.onDrawClick)
        self.arrays, self.box, self.boxMax = {}, (slice(None),) * 3, {}
        self.shownSlice, self.drawArtists = (0, 0), []          # the slice on screen and the drawn contour over it

    def loadSlices(self, p):
        self.arrays, self.boxMax = {}, {}
        shape, geo = None, {}
        if os.path.exists(os.path.join(p, 'grid.json')):
            geo = readJson(os.path.join(p, 'grid.json'), encoding='utf-8')
            shape = tuple(geo.get('shape') or ()) or None
        self.sliceGeo = geo
        try:
            self.slicePlan = readJson(os.path.join(p, 'summary.json'), encoding='utf-8').get('plan')
        except (OSError, ValueError):
            self.slicePlan = None
        stacks = []
        if self.slicePlan and any(planId(r) == self.slicePlan for r in self.inventoryRows):
            r = self.rowOf(self.slicePlan)
            stacks = [x for x in (r.get('stacks') or '').split('/') if x]
        self.mrFollow = {}
        if self.slicePlan:
            for rid, rec in sorted(self.coregStore().confirmed(self.slicePlan).items(), key=lambda x: x[1].get('decided', '')):
                label = self.sourceLabel(rec)
                while label in self.mrFollow:                # two series with one date and description
                    label += ' ·'
                self.mrFollow[label] = rid
        choices = stacks + list(self.mrFollow)
        self.mrStackBox['values'] = choices
        if self.mrStack.get() not in choices:            # another plan's stack is never kept (it is not this plan's)
            self.mrStack.set((stacks[-1] if 't1c' not in [x.lower() for x in stacks] else stacks[[x.lower() for x in stacks].index('t1c')])
                             if stacks else (choices[0] if choices else ''))
        self.sliceGeometry(geo)
        self.fillStructMenu()
        self.loadOrders(p, shape)
        for q in ('dose', 'bed'):
            a = maps.load(p, q)                        # the whole grid, flattened (shape in grid.json)
            if a is not None:
                if a.ndim == 1 and shape and int(np.prod(shape)) == a.size:
                    a = a.reshape(shape)
                if a.ndim == 3:
                    self.arrays[q] = a
        if not self.arrays:
            self.sliceFig.clf(); self.drawArtists = []; self.sliceAx = self.sliceFig.add_subplot(111); self.sliceAx.set_title(self.t('noArrays'))
            self.sliceCanvas.draw_idle(); return
        # show only the box where the dose is above 1 % of its maximum (+5 voxels); an empty map whole
        ref = np.asarray(self.arrays.get('dose', next(iter(self.arrays.values()))))
        nz = np.argwhere(ref > 0.01 * ref.max())
        if nz.size:
            lo = np.maximum(nz.min(axis=0) - 5, 0); hi = np.minimum(nz.max(axis=0) + 6, ref.shape)
        else:
            lo, hi = np.zeros(ref.ndim, int), np.array(ref.shape)
        self.box = tuple(slice(int(a), int(b)) for a, b in zip(lo, hi))
        self.toMax()

    def loadOrders(self, p, shape):
        """The BED maps of the other delivery orders of the run (bed_order_<order>), and the choice beside the quantity:
        the chosen order, another order, or another order against the chosen one (%); hidden without such maps."""
        self.orderArrays, self.orderChoices = {}, {}
        try:
            res = readJson(os.path.join(p, 'summary.json'), encoding='utf-8')
        except (OSError, ValueError):
            res = {}
        chosen = res.get('order') or ''
        for name in res.get('orderMaps') or []:
            a = maps.load(p, f'bed_order_{name}')
            if a is not None and shape and a.size == int(np.prod(shape)):
                self.orderArrays[name] = a.reshape(shape)
        if not self.orderArrays:
            self.sliceOrderBox.pack_forget(); self.sliceOrder.set(''); return
        o = lambda n: self.t('opt_' + n) if 'opt_' + n in TEXT['en'] else n
        self.orderChoices = {self.t('orderShown', o=o(chosen)): ('chosen', None)}
        for name in self.orderArrays:
            self.orderChoices[self.t('orderShown', o=o(name))] = ('order', name)
            self.orderChoices[self.t('orderAgainst', o=o(name), c=o(chosen))] = ('diff', name)
        self.sliceOrderBox['values'] = list(self.orderChoices)
        if self.sliceOrder.get() not in self.orderChoices:
            self.sliceOrder.set(next(iter(self.orderChoices)))
        self.sliceOrderBox.pack(side='left', padx=(6, 0), after=self.sfedRadio)

    def sliceGeometry(self, geo):
        """Patient direction of each array axis (DICOM x = patient left, y = posterior, z = superior) and its spacing (mm).
        RTDOSE grid: the columns of dicomAxes.  Leksell box: Leksell x, y, z mapped by leksellToDicom (or, without one,
        taken as Leksell x = left, y = anterior, z = inferior)."""
        if geo.get('dicomAxes'):
            M = np.array(geo['dicomAxes'], float)
        else:
            sp = float(geo.get('spacing', 1.0))
            R = np.array(geo['leksellToDicom'], float)[:3, :3] if geo.get('leksellToDicom') else np.diag([1.0, -1.0, -1.0])
            M = R * sp
        old = getattr(self, 'axisDir', None)
        try:
            shown = old[self.sliceAxis.get()] if old else 2                          # the view kept from plan to plan
        except (AttributeError, IndexError, tk.TclError):
            shown = 2
        self.axisDir = [int(np.argmax(np.abs(M[:, i]))) for i in range(3)]          # 0 x, 1 y, 2 z
        self.axisSign = [float(np.sign(M[self.axisDir[i], i])) or 1.0 for i in range(3)]
        self.axisMm = [float(np.linalg.norm(M[:, i])) for i in range(3)]
        names = {2: 'view_axial', 1: 'view_coronal', 0: 'view_sagittal'}           # slices across z are axial, ...
        if sorted(self.axisDir) == [0, 1, 2]:                                       # buttons always axial, coronal, sagittal
            for d, b in zip((2, 1, 0), getattr(self, 'viewButtons', [])):
                b.config(text=self.t(names[d]), value=self.axisDir.index(d))
            if hasattr(self, 'sliceAxis'):
                self.sliceAxis.set(self.axisDir.index(shown))
        else:
            for a, b in enumerate(getattr(self, 'viewButtons', [])):
                b.config(text=self.t(names[self.axisDir[a]]), value=a)

    def orient(self, img, axes):
        """A slice turned for display: horizontal = patient x (patient right on the left of the image) or, in a sagittal
        view, y with anterior on the left; vertical = posterior or inferior at the bottom.  Returns (image, extent in mm)."""
        (r, c) = axes
        if self.axisDir[r] in (0,) or (self.axisDir[c] == 2):      # put the in-plane axis that runs across the image as columns
            img, (r, c) = img.T, (c, r)
        if self.axisSign[c] < 0:
            img = img[:, ::-1]
        down = self.axisDir[r] == 1                                   # y (posterior) runs down; z (superior) runs up
        if (self.axisSign[r] > 0) != down:
            img = img[::-1, :]
        w, h = img.shape[1] * self.axisMm[c], img.shape[0] * self.axisMm[r]
        return img, (0, w, h, 0), self.axisDir[c], self.axisDir[r]

    def toMax(self):
        a = self.arrays.get('dose', self.arrays.get(self.sliceQty.get()))
        if a is None:
            return
        idx = np.unravel_index(int(np.argmax(np.asarray(a))), a.shape)
        ax = self.sliceAxis.get()
        self.sliceScale.configure(to=a.shape[ax] - 1); self.sliceIdx.set(idx[ax]); self.sliceScale.set(idx[ax])   # set() draws

    def onQuantity(self):
        try:
            self.levels[self.levelOf] = float(self.sliceLevel.get())
        except (tk.TclError, ValueError):
            pass
        q = self.sliceQty.get(); ab = getattr(self, 'ab', BED_DEFAULTS['alphaBeta'])
        self.sliceLevel.set(round(self.levels.get(q, 12 + 144 / ab if q == 'bed' else 12.0), 2)); self.levelOf = q
        self.drawSlice()

    def onSlider(self, v):
        self.sliceIdx.set(int(float(v))); self.drawSlice()

    def slicePoints(self, box, leksellToDicom=None):
        """(Leksell, DICOM or None) coordinates of the voxel centres of the displayed slice; leksellToDicom: the plan's,
        for a DICOM grid whose grid.json has none."""
        from .sessions import indexLeksell
        geo = self.sliceGeo
        idx = np.stack(np.meshgrid(*[np.arange(s.start, s.stop) if isinstance(s, slice) else np.array([s]) for s in box],
                                   indexing='ij'), -1).reshape(-1, 3).astype(float)
        L, P = indexLeksell(geo, idx, leksellToDicom)
        L2D = geo.get('leksellToDicom')
        if P is None and L2D is not None:
            P = L @ np.array(L2D, float)[:3, :3].T + np.array(L2D, float)[:3, 3]
        return L, P

    def fillStructMenu(self):
        """The structures of the plan shown on the Slices tab, each with a tick box (its contour on the slice)."""
        self.structMenu.delete(0, 'end')
        if not getattr(self, 'slicePlan', None) or not any(planId(r) == self.slicePlan for r in self.inventoryRows):
            self.structMenu.add_command(label=self.t('noStructs'), state='disabled'); return
        r = self.rowOf(self.slicePlan)
        items = [it for it in structures.resolved(self.slicePlan, r.get('structures') or [], self.outDir()) if it['role'] != 'exclude']
        for it in items:
            v = self.structShown.setdefault((self.slicePlan, it['key']), tk.BooleanVar(value=False))
            self.structMenu.add_checkbutton(label=f"{it['label']}  ({self.t('role_' + it['role'])})", variable=v,
                                            command=self.drawSlice)
        if not items:
            self.structMenu.add_command(label=self.t('noStructs'), state='disabled')

    def structContours(self, box, shape2):
        """[(label, mask on the slice)] of the ticked structures (masks tested at the voxel centres, kept per slice)."""
        keys = [k for (plan, k), v in self.structShown.items() if plan == self.slicePlan and v.get()]
        if not keys:
            return []
        try:
            c = self.planContext(self.slicePlan)
        except Exception:  # noqa: BLE001  (archive moved ...)
            return []
        out, pts = [], None
        for key in keys:
            ck = (self.slicePlan, repr(box), key)
            if ck not in self.sliceMaskCache:
                if pts is None:
                    pts = self.slicePoints(box)
                name = key.split(':', 1)[1] if ':' in key else key
                rtss = key.startswith('rtss:')
                mask = (c['rtss'] if rtss else c.get('extra', {}) if key.startswith('extra:') else c['lgp']).get(name)
                q = pts[1] if rtss else pts[0]
                self.sliceMaskCache[ck] = (np.asarray(mask.inside(q), bool).reshape(shape2)
                                           if mask is not None and q is not None else None)
            if self.sliceMaskCache[ck] is not None:
                out.append((key, self.sliceMaskCache[ck]))
        return out

    # drawing a structure on the slices (extra.saveDrawn)
    def sliceMapping(self, ax):
        """How the displayed slice (orient) maps to the array: (rows axis, columns axis, rows reversed, columns
        reversed, rows, columns, mm per row, mm per column, box starts)."""
        r, c = [k for k in range(3) if k != ax]
        if self.axisDir[r] in (0,) or (self.axisDir[c] == 2):
            r, c = c, r
        flipC = self.axisSign[c] < 0
        flipR = (self.axisSign[r] > 0) != (self.axisDir[r] == 1)
        start = [b.start or 0 for b in self.box]
        stop = [b.stop if b.stop is not None else self.arrays['dose'].shape[k] for k, b in enumerate(self.box)]
        n = [stop[k] - start[k] for k in range(3)]
        return r, c, flipR, flipC, n[r], n[c], self.axisMm[r], self.axisMm[c], start

    def displayToIndex(self, x, y, ax):
        """Display mm (x, y) -> (index along the lower other axis, along the higher one), as stored."""
        r, c, flipR, flipC, nr, nc, mr, mc, start = self.sliceMapping(ax)
        col = x / mc - 0.5; row = y / mr - 0.5
        col = nc - 1 - col if flipC else col
        row = nr - 1 - row if flipR else row
        idx = {r: start[r] + row, c: start[c] + col}
        a, b = sorted(idx)
        return idx[a], idx[b]

    def indexToDisplay(self, pts, ax):
        """Stored (a, b) indices -> display mm, for drawing them over the slice."""
        r, c, flipR, flipC, nr, nc, mr, mc, start = self.sliceMapping(ax)
        a, b = sorted((r, c))
        idx = {a: pts[:, 0], b: pts[:, 1]}
        row, col = idx[r] - start[r], idx[c] - start[c]
        row = nr - 1 - row if flipR else row
        col = nc - 1 - col if flipC else col
        return np.stack([(col + 0.5) * mc, (row + 0.5) * mr], 1)

    def startDrawing(self, iid):
        """Draw a new structure of plan `iid` on the Slices tab of one of its runs."""
        from tkinter import simpledialog
        from . import extra
        runs = extra.runFolders(self.outDir(), iid)
        if not runs:
            messagebox.showinfo('BEDMAP', self.t('drawNoRun')); return
        name = simpledialog.askstring('BEDMAP', self.t('drawName'), parent=self)
        if not name or not name.strip():
            return
        win = tk.Toplevel(self); win.title('BEDMAP'); win.transient(self)
        ttk.Label(win, text=self.t('drawRole', n=name.strip())).pack(padx=12, pady=(10, 4))
        shown = {k: self.t('role_' + k) for k in ('target', 'oar', 'other')}
        rv = tk.StringVar(value=shown['oar'])
        ttk.Combobox(win, textvariable=rv, values=list(shown.values()), state='readonly', width=22).pack(padx=12)
        picked = {}
        ttk.Button(win, text='OK', command=lambda: (picked.update(role={v: k for k, v in shown.items()}[rv.get()]), win.destroy())).pack(pady=10)
        grabWhenShown(win); self.wait_window(win)
        if 'role' not in picked:
            return
        folder = os.path.basename(next((r for r in runs if not r.endswith('__' + GP_PROFILE)), runs[0]))
        self.refreshResults()
        items = list(self.resList.get(0, 'end'))
        if folder in items:
            self.resList.selection_clear(0, 'end'); self.resList.selection_set(items.index(folder)); self.resList.see(items.index(folder))
        self.nb.select(self.tabRes); self.showPlan(); self.resRight.select(self.sliceTab)
        if getattr(self, 'slicePlan', None) != iid or not getattr(self, 'sliceGeo', None):
            messagebox.showwarning('BEDMAP', self.t('drawNoRun')); return
        self.drawing = dict(plan=iid, name=name.strip(), role=picked['role'], axis=self.sliceAxis.get(), polygons={}, open=[],
                            openSlice=None, geo=dict(self.sliceGeo))
        self.drawBar.pack(fill='x', padx=4, pady=(0, 4), before=self.sliceScale)
        self.drawTell(); self.drawSlice()

    def drawTell(self):
        dr = self.drawing
        n = sum(len(v) for v in dr['polygons'].values()) if dr else 0
        self.drawInfo.config(text=self.t('drawInfo', n=dr['name'], k=n, s=len(dr['polygons'])) if dr else '')

    def onDrawClick(self, ev):
        dr = self.drawing
        if not dr or ev.inaxes is not getattr(self, 'sliceAx', None) or ev.xdata is None:
            return
        ax, i = self.sliceAxis.get(), self.sliceIdx.get()
        if ax != dr['axis']:
            messagebox.showinfo('BEDMAP', self.t('drawOneView')); return
        if ev.button == 3 or getattr(ev, 'dblclick', False):
            self.closeDrawnContour(); return
        if ev.button != 1:
            return
        if dr['open'] and dr['openSlice'] != i:            # a contour is closed on its own slice
            self.closeDrawnContour()
        dr['open'].append(self.displayToIndex(ev.xdata, ev.ydata, ax)); dr['openSlice'] = i
        self.drawOverlay()

    def closeDrawnContour(self):
        dr = self.drawing
        if dr and len(dr['open']) >= 3:
            dr['polygons'].setdefault(dr['openSlice'], []).append(list(dr['open']))
        if dr:
            dr['open'], dr['openSlice'] = [], None
            self.drawTell(); self.drawOverlay()

    def undoDrawPoint(self):
        dr = self.drawing
        if dr and dr['open']:
            dr['open'].pop(); self.drawOverlay()
        elif dr and dr['polygons'].get(self.sliceIdx.get()):
            dr['polygons'][self.sliceIdx.get()].pop()
            if not dr['polygons'][self.sliceIdx.get()]:
                del dr['polygons'][self.sliceIdx.get()]
            self.drawTell(); self.drawOverlay()

    def clearDrawnSlice(self):
        dr = self.drawing
        if dr:
            dr['polygons'].pop(self.sliceIdx.get(), None); dr['open'], dr['openSlice'] = [], None
            self.drawTell(); self.drawOverlay()

    def cancelDrawing(self):
        if self.drawing and self.drawing['polygons'] and not messagebox.askyesno('BEDMAP', self.t('drawDrop')):
            return
        self.drawing = None; self.drawBar.pack_forget(); self.drawSlice()

    def saveDrawing(self):
        from . import extra
        dr = self.drawing
        if not dr:
            return
        self.closeDrawnContour()
        if not dr['polygons']:
            messagebox.showinfo('BEDMAP', self.t('drawEmpty')); return
        name = extra.saveDrawn(self.outDir(), dr['plan'], dr['name'], dr['geo'], dr['axis'], dr['polygons'], dr['role'])
        self.drawing = None; self.drawBar.pack_forget()
        self.structShown.setdefault((dr['plan'], 'extra:' + name), tk.BooleanVar(value=False)).set(True)
        self.extraDone(dr['plan'], [name])

    def keepSliceView(self, xlim, ylim):
        self.sliceView = (getattr(self, 'slicePlan', None), self.sliceAxis.get(), xlim, ylim)

    def resetSliceView(self):
        self.sliceView = None; self.drawSlice()

    def saveSlicePng(self):
        plan = self.selPlan()                            # the plan's own folder, else the output folder
        start = plan if plan and os.path.isdir(plan) else self.outDir() if os.path.isdir(self.outDir()) else None
        path = filedialog.asksaveasfilename(defaultextension='.png', filetypes=[('PNG', '*.png')], initialdir=start,
                                            initialfile=f"{(getattr(self, 'slicePlan', None) or 'slice').replace(':', '_')}.png")
        if path:
            self.sliceFig.savefig(path, dpi=200)

    def mrSlice(self, box, shape2):
        """The planning MR (stack chosen beside the check box) at the voxel centres of the displayed slice, or None."""
        if not self.mrOn.get() or not self.slicePlan or not self.mrStack.get():
            return None
        try:
            c = self.planContext(self.slicePlan)
        except Exception as e:  # noqa: BLE001  (inventory of another output folder, archive moved ...)
            messagebox.showinfo('BEDMAP', self.t('mrMissing', e=e)); self.mrOn.set(False); return None
        from . import coreg, imaging
        images = c.setdefault('images', {})
        st = self.mrStack.get()
        follow = getattr(self, 'mrFollow', {}).get(st)
        if st not in images:
            self.config(cursor='watch'); self.update_idletasks()
            try:
                if follow:                                   # a confirmed registration: sampled through its transform
                    rec = self.coregStore().get(follow)
                    images[st] = FollowImage(coreg.movingVolume(self.inventoryDict(), rec['source'])[0], rec['movingToLeksell'])
                else:
                    images[st] = imaging.ArchiveImage(c['plan'], st)
            except Exception as e:  # noqa: BLE001
                messagebox.showinfo('BEDMAP', self.t('followMissing', e=e)); self.mrOn.set(False); return None
            finally:
                self.config(cursor='')
        L = self.slicePoints(box, c.get('L2D'))[0]
        return images[st].sampleLeksell(L).reshape(shape2), images[st].window

    def sourceLabel(self, rec):
        from . import coreg
        src = rec.get('source', '')
        if src.startswith('series:'):
            s = next((x for x in getattr(self, 'inventorySeries', []) if coreg.seriesKey(x['uid']) == src), {})
            return f"{self.t('mrFollowShort')} {s.get('date', '')} {s.get('description', '')}".strip()
        return f"{self.t('mrFollowShort')} {src.split(':', 1)[1]}"

    def arrayMax(self, name):
        """Maximum of the array `name` (or 'order:<order>') over the shown box, once per plan (the slider only moves
        the slice)."""
        if name not in self.boxMax:
            a = self.orderArrays[name[6:]] if name.startswith('order:') else self.arrays[name]
            self.boxMax[name] = float(np.nanmax(np.asarray(a[self.box])))
        return self.boxMax[name]

    def drawSlice(self):
        q = self.sliceQty.get(); ab = getattr(self, 'ab', BED_DEFAULTS['alphaBeta'])
        a = self.arrays.get('bed' if q == 'sfed' else q)
        if a is None and q != 'dose' and self.arrays.get('dose') is not None:
            self.sliceQty.set('dose'); q = 'dose'          # TPS values: no BED map
            a = self.arrays['dose']
        if a is None:
            return
        conv = (lambda x: bedSfed(x, ab)) if q == 'sfed' else (lambda x: x)
        kind, other = self.orderChoices.get(self.sliceOrder.get(), ('chosen', None)) if q in ('bed', 'sfed') else ('chosen', None)
        maxKey = 'bed' if q == 'sfed' else q
        if kind != 'chosen':
            maxKey = 'order:' + other
        ax = self.sliceAxis.get(); i = min(self.sliceIdx.get(), a.shape[ax] - 1)
        box = list(self.box); box[ax] = i
        raw = np.asarray(a[tuple(box)], dtype=float)
        img = conv(raw)
        if kind != 'chosen':                               # another delivery order, or its change against the chosen one
            o = conv(np.asarray(self.orderArrays[other][tuple(box)], dtype=float))
            img = o if kind == 'order' else np.where(img > 0, 100 * (o / np.where(img > 0, img, 1) - 1), np.nan)
        mr = self.mrSlice(tuple(box), raw.shape)
        img, extent, hDir, vDir = self.orient(img, [k for k in range(3) if k != ax])
        self.sliceFig.clf(); self.sliceAx = self.sliceFig.add_subplot(111)
        vmax = float(conv(self.arrayMax(maxKey)))
        if kind == 'diff':                                 # a symmetric scale around no change
            span = float(np.nanmax(np.abs(img))) if np.isfinite(img).any() else 1.0
            vmax = max(span, 1e-6)
        try:                                               # the top of the colour scale, as set (empty: the maximum)
            vmax = float(self.washMax.get()) if self.washMax.get().strip() else vmax
        except ValueError:
            pass
        try:
            floor = float(self.washFloor.get()) / 100.0
        except ValueError:
            floor = 0.1
        alpha = float(self.washAlpha.get())
        cmap, vmin = ('coolwarm', -vmax) if kind == 'diff' else ('jet', 0)
        if mr is None:
            shown = min(1.0, alpha / 0.45)                 # without MR the default (0.45) is the full colour map
            im = self.sliceAx.imshow(img, cmap=cmap, vmin=vmin, vmax=vmax, extent=extent, interpolation='nearest',
                                     alpha=None if shown >= 1 else shown)
        else:                                  # MR in grey, a colour wash where the DOSE is above the floor (% of its maximum)
            mrImg = self.orient(mr[0], [k for k in range(3) if k != ax])[0]
            self.sliceAx.imshow(mrImg, cmap='gray', vmin=mr[1][0], vmax=mr[1][1], extent=extent, interpolation='bilinear')
            d = self.arrays.get('dose', a)                 # one region for dose, BED and SFED alike
            dImg = self.orient(np.asarray(d[tuple(box)], dtype=float), [k for k in range(3) if k != ax])[0]
            dMax = self.arrayMax('dose' if 'dose' in self.arrays else ('bed' if q == 'sfed' else q))
            im = self.sliceAx.imshow(np.ma.masked_where(dImg < floor * dMax, img), cmap=cmap, vmin=vmin, vmax=vmax, extent=extent,
                                     interpolation='nearest', alpha=alpha)
        handles = []
        slots = self.planSlots(self.slicePlan)            # colour by slot: the same skull, target 1 ... in every plan
        for key, m2 in self.structContours(tuple(box), raw.shape):
            mImg = self.orient(m2.astype(float), [k for k in range(3) if k != ax])[0]
            if mImg.any():
                col = self.slotColour(slots.get(key))
                self.sliceAx.contour(mImg, levels=[0.5], colors=col, linewidths=1.4, extent=extent, origin='upper')
                from matplotlib.lines import Line2D
                handles.append(Line2D([], [], color=col, lw=1.4, label=key))
        dr = self.drawing
        self.shownSlice, self.drawArtists = (ax, i), []
        if dr and dr['axis'] == ax:                        # the structure being drawn: closed contours and the open one
            self.drawOverlay(redraw=False)
            from matplotlib.lines import Line2D
            handles.append(Line2D([], [], color='#ff00ff', lw=1.8, label=self.t('drawLegend', n=dr['name'])))
        if handles:
            self.sliceAx.legend(handles=handles, fontsize=7, loc='lower right')
        try:
            lev = float(self.sliceLevel.get()) if kind != 'diff' else float('nan')
            if 0 < lev < np.nanmax(img):
                self.sliceAx.contour(img, levels=[lev], colors='white', linewidths=1, extent=extent, origin='upper')
        except (tk.TclError, ValueError):
            lev = float('nan')
        unit = gyAbTex(ab) if q == 'bed' else 'Gy'
        self.sliceFig.colorbar(im, ax=self.sliceAx, label=self.t('orderChange', q=self.metricName(q)) if kind == 'diff' else
                               f'{self.metricName(q)} ({unit})')
        self.sliceAx.set_xlabel('mm'); self.sliceAx.set_ylabel('mm')
        ends = {0: ('R', 'L'), 1: ('A', 'P'), 2: ('S', 'I')}
        for (x, y, ha, va), lab in zip(((0.01, 0.5, 'left', 'center'), (0.99, 0.5, 'right', 'center'), (0.5, 0.99, 'center', 'top'),
                                        (0.5, 0.01, 'center', 'bottom')), (*ends[hDir], *ends[vDir])):
            self.sliceAx.text(x, y, lab, transform=self.sliceAx.transAxes, color='white', ha=ha, va=va, fontsize=10, fontweight='bold')
        names = {2: 'view_axial', 1: 'view_coronal', 0: 'view_sagittal'}
        view = self.t(names[self.axisDir[ax]])
        self.sliceAx.set_title(self.t('sliceTitleDiff', view=view, i=i, n=a.shape[ax] - 1) if kind == 'diff' else
                               self.t('sliceTitle', view=view, i=i, n=a.shape[ax] - 1, lev=lev, unit=unit))
        v = self.sliceView                                 # the zoom and pan kept while paging through the slices
        if v and v[0] == getattr(self, 'slicePlan', None) and v[1] == ax:
            self.sliceAx.set_xlim(v[2]); self.sliceAx.set_ylim(v[3])
        self.sliceCanvas.draw_idle()

    def drawOverlay(self, redraw=True):
        """The structure being drawn over the shown slice, its closed contours and the open one; a click while drawing
        redraws only these, not the whole slice."""
        for art in self.drawArtists:
            art.remove()
        self.drawArtists = []
        dr, (ax, i) = self.drawing, self.shownSlice
        if dr and dr['axis'] == ax:
            for poly in dr['polygons'].get(i, []):
                xy = self.indexToDisplay(np.asarray(poly), ax)
                xy = np.vstack([xy, xy[:1]])
                self.drawArtists += self.sliceAx.plot(xy[:, 0], xy[:, 1], color='#ff00ff', lw=1.8, scalex=False, scaley=False)
            if dr['open'] and dr['openSlice'] == i:
                xy = self.indexToDisplay(np.asarray(dr['open']), ax)
                self.drawArtists += self.sliceAx.plot(xy[:, 0], xy[:, 1], '-o', color='#ff00ff', lw=1.2, ms=3,
                                                      scalex=False, scaley=False)
        if redraw:
            self.sliceCanvas.draw_idle()

    def openReport(self):
        p = self.selPlan()
        f = os.path.join(p, 'report.html') if p else ''
        if f and os.path.exists(f):
            openPath(f)
        else:
            messagebox.showinfo('BEDMAP', self.t('noReport'))

    def writeRtdose(self):
        """The DICOM RT Dose files of the shown run, written from its maps (a run computed without them)."""
        from . import planrun
        p = self.selPlan()
        if not p:
            return
        self.config(cursor='watch'); self.update_idletasks()
        try:
            who = self.var('dicomPatient').get()
            if who == 'source' and not self.confirmSourcePatient():       # the identity asked for, as for a run
                who = 'pseudonym'
            files = planrun.volumesOfRun(p, self.outDir(), ['rtdose'], who, log=lambda m: None)
            messagebox.showinfo('BEDMAP', self.t('rtdoseWritten', f=', '.join(files)))
        except (ValueError, KeyError, OSError) as e:
            messagebox.showwarning('BEDMAP', self.t('rtdoseNot', e=e))
        finally:
            self.config(cursor='')

    def openFolder(self):
        p = self.selPlan() or self.outDir()
        if os.path.isdir(p):
            openPath(p)

    # ---------------------------------------------------------------- 5 DICOM RT agreement
    def buildAgreement(self):
        self.agreementPanel = AgreementPanel(self, self.tabAgreement, TPS_CHECK_PROFILE)
        ttk.Button(self.agreementPanel.hintBar, text=self.t('agOther'), command=self.openOtherAgreement).pack(side='right', pady=2,
                                                                                               before=self.agreementPanel.hintLabel)

    def refreshAgreement(self):
        self.agreementPanel.refresh()

    def openOtherAgreement(self):
        """The same view for another profile, in its own window; its report says it is not the DICOM RT agreement."""
        from . import agreement
        out = self.outDir()
        found = sorted({r['res'].get('profile') for r in agreement.collect([out]) if r['res'].get('kind') != SUM_KIND}
                       - {TPS_CHECK_PROFILE, GP_PROFILE, None}) if out and os.path.isdir(out) else []
        if not found:
            messagebox.showinfo('BEDMAP', self.t('agNoOther')); return
        win = tk.Toplevel(self); win.title(self.t('agOtherTitle')); fitScreen(win, 1250, 780)
        head = ttk.Frame(win); head.pack(fill='x', padx=8, pady=(8, 0))
        ttk.Label(head, text=self.t('agProfile')).pack(side='left')
        chosen = tk.StringVar(value=found[0])
        cb = ttk.Combobox(head, textvariable=chosen, values=found, state='readonly', width=18); cb.pack(side='left', padx=4)
        big = ttk.Label(head, text='', font=uiFont(16, 'bold'), foreground=theme.DANGER); big.pack(side='left', padx=16)
        ttk.Label(head, text=self.t('agNotStandard'), foreground=theme.DANGER).pack(side='left')
        panel = AgreementPanel(self, win, found[0])

        def change(e=None):
            panel.profile = chosen.get(); big.config(text=chosen.get()); panel.refresh()
        cb.bind('<<ComboboxSelected>>', change)
        change()

    def openSummary(self):
        f = os.path.join(self.outDir(), 'runs.md')
        if os.path.exists(f):
            openPath(f)
        else:
            messagebox.showinfo('BEDMAP', self.t('noMd'))

    def exportCsv(self):
        d = filedialog.askdirectory(title=self.t('exportTo'), initialdir=self.outDir() if os.path.isdir(self.outDir()) else None)
        if not d:
            return
        n = 0
        for f in ('runs.csv', 'runs.md'):
            src = os.path.join(self.outDir(), f)
            if os.path.exists(src):
                shutil.copy2(src, d); n += 1
        for plan in os.listdir(self.plansDir()) if os.path.isdir(self.plansDir()) else []:
            for f in ('structures.csv', 'dvh.csv', 'summary.json'):
                src = os.path.join(self.plansDir(), plan, f)
                if os.path.exists(src):
                    shutil.copy2(src, os.path.join(d, f'{plan}_{f}')); n += 1
        messagebox.showinfo('BEDMAP', self.t('copied', n=n, d=d))
