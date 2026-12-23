# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""The DICOM RT agreement and Output tabs, and the window that confirms a registration."""

import os
import queue
import sys
import threading
import time
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

import numpy as np

from . import structures
from . import theme
from .guiCommon import REPO, TICK, copyable, fitColumns, fitScreen, openPath, uiFont


class AgreementPanel:
    """The RTDOSE checks of one profile's standard runs in the output folder: the summary of the ticked plans and their
    trend above, every plan below; an unticked plan is left out (kept in agreementExclude.json).  With the TPS-check profile
    this is the DICOM RT agreement; with another profile the same view and report, marked as not being it."""

    def __init__(self, app, parent, profile):
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        from matplotlib.figure import Figure
        from . import agreement
        self.app, self.profile = app, profile
        t = app.t; qt = agreement.text(app.s.get('language', 'en'))
        bar = ttk.Frame(parent); bar.pack(fill='x', padx=8, pady=6)
        ttk.Button(bar, text=t('refresh'), command=self.refresh).pack(side='left')
        ttk.Label(bar, text=t('agOrder')).pack(side='left', padx=(14, 4))
        self.orderNames = {t('agBy_' + o): o for o in agreement.ORDERS}
        self.order = tk.StringVar(value=t('agBy_analysed'))
        cb = ttk.Combobox(bar, textvariable=self.order, values=list(self.orderNames), state='readonly', width=16)
        cb.pack(side='left'); cb.bind('<<ComboboxSelected>>', lambda e: self.fill())
        self.listExcluded = tk.BooleanVar(value=True)
        ttk.Checkbutton(bar, text=t('agListExcluded'), variable=self.listExcluded).pack(side='right')
        ttk.Button(bar, text=t('agExport'), command=self.export).pack(side='right', padx=6)
        self.info = ttk.Label(parent, text='', justify='left')            # a line of its own: wraps instead of being cut
        self.info.pack(fill='x', padx=8, pady=(0, 4))
        parent.bind('<Configure>', lambda e: self.info.configure(wraplength=max(200, e.width - 20)), add='+')
        pane = ttk.PanedWindow(parent, orient='vertical'); pane.pack(fill='both', expand=True, padx=8, pady=(0, 6))
        top = ttk.Frame(pane); pane.add(top, weight=1)
        self.sumTree = ttk.Treeview(top, columns=('m', 'n', 'med', 'iqr', 'range'), show='headings', height=10)
        for c, h, w in (('m', qt['measure'], 230), ('n', qt['plans'], 80), ('med', qt['median'], 80), ('iqr', qt['iqr'], 130),
                        ('range', qt['range'], 130)):
            self.sumTree.heading(c, text=h); self.sumTree.column(c, width=w, stretch=False, anchor='w' if c == 'm' else 'e')
        self.sumTree.pack(side='left', fill='y'); copyable(app, self.sumTree)
        right = ttk.Frame(top); right.pack(side='left', fill='both', expand=True, padx=(10, 0))
        rb = ttk.Frame(right); rb.pack(fill='x')
        ttk.Label(rb, text=t('agTrend')).pack(side='left')
        self.trendNames = {qt[k]: k for k in agreement.TREND}
        self.trendKey = tk.StringVar(value=qt[agreement.TREND[0]])
        tb = ttk.Combobox(rb, textvariable=self.trendKey, values=list(self.trendNames), state='readonly', width=28)
        tb.pack(side='left', padx=4); tb.bind('<<ComboboxSelected>>', lambda e: self.drawTrend())
        self.fig = Figure(figsize=(6, 2.6)); self.ax = self.fig.add_subplot(111)
        self.canvas = FigureCanvasTkAgg(self.fig, master=right); self.canvas.get_tk_widget().pack(fill='both', expand=True)
        self.canvas.mpl_connect('motion_notify_event', self.onTrendHover)    # the plan under the pointer, by name
        self.canvas.mpl_connect('resize_event', lambda e: (self.fig.tight_layout(), self.canvas.draw_idle()))
        bottom = ttk.Frame(pane); pane.add(bottom, weight=2)
        cols = ('tick', 'plan', 'folder', 'treated', 'analysed', 'shots') + tuple(k for k, _ in agreement.METRICS) + ('review',)
        tv = ttk.Treeview(bottom, columns=cols, show='headings', selectmode='none')
        self.headText = {c: qt[c] for c in cols if c != 'tick'}
        self.sortCol, self.sortDesc = None, False
        for c in cols:
            tv.heading(c, text='' if c == 'tick' else qt[c], command=(lambda c=c: self.sortBy(c)) if c != 'tick' else '')
            tv.column(c, width={'tick': 34, 'plan': 150, 'folder': 190, 'treated': 85, 'analysed': 115, 'shots': 45,
                                'review': 320}.get(c, 95), stretch=(c == 'review'),
                      anchor='center' if c == 'tick' else 'w' if c in ('plan', 'folder', 'treated', 'analysed', 'review') else 'e')
        tv.heading('tick', text=TICK[True], command=lambda: self.tick(
            list(tv.get_children()), any(self.byId[i]['excluded'] for i in tv.get_children())))
        tv.tag_configure('out', foreground=theme.DISABLED); tv.tag_configure('review', background=theme.WARNING_SOFT)
        tv.bind('<Button-1>', self.onClick)
        sb = ttk.Scrollbar(bottom, orient='vertical', command=tv.yview); xs = ttk.Scrollbar(bottom, orient='horizontal', command=tv.xview)
        tv.configure(yscrollcommand=sb.set, xscrollcommand=xs.set)
        self.hintBar = ttk.Frame(bottom); self.hintBar.pack(side='bottom', fill='x')
        hint = self.hintLabel = ttk.Label(self.hintBar, text=t('agHint'), foreground=theme.SECONDARY, justify='left')
        hint.pack(side='left', anchor='w', fill='x', expand=True)          # wraps beside the buttons packed before it
        self.hintBar.bind('<Configure>', lambda e: hint.configure(wraplength=max(200, e.width - 360)), add='+')
        xs.pack(side='bottom', fill='x')
        tv.pack(side='left', fill='both', expand=True); sb.pack(side='left', fill='y')
        self.tree = tv; copyable(app, tv)
        self.byId, self.last, self.rest = {}, None, ([], [])

    def lang(self):
        return self.app.s.get('language', 'en')

    def refresh(self):
        from . import agreement
        out = self.app.outDir()
        try:
            rows, other, older = agreement.gather([out], self.profile) if out and os.path.isdir(out) else ([], [], [])
        except Exception as e:  # noqa: BLE001
            messagebox.showerror('BEDMAP', str(e)); return
        self.byId = {f"{r['outDir']}|{r['folder']}": r for r in rows}
        self.rest = (other, older)
        self.fill()

    def orderKey(self):
        return self.orderNames.get(self.order.get(), 'analysed')

    def values(self, r):
        from . import agreement
        note = f"{agreement.text(self.lang())['flagExcluded']}: {r['excluded']}" if r['excluded'] else agreement.reviewText(r['review'], self.lang())
        return ((TICK[not r['excluded']], r['res']['plan'], r['folder'], r['treated'] or '-', r['analysed'], r['res'].get('nShots'))
                + tuple(agreement.fmt(r['m'][k], kind) for k, kind in agreement.METRICS) + (note or '-',))

    def tags(self, r):
        return ('out',) if r['excluded'] else ('review',) if r['review'] else ()

    def sortBy(self, col):
        """A click on a column header sorts by it, ascending; a second click descending; a third gives the order chosen
        above back (numbers as numbers, empty cells last)."""
        if self.sortCol == col and self.sortDesc:
            self.sortCol, self.sortDesc = None, False             # third click: back to the order chosen above
        elif self.sortCol == col:
            self.sortDesc = True
        else:
            self.sortCol, self.sortDesc = col, False
        for c, h in self.headText.items():
            mark = (' ▼' if self.sortDesc else ' ▲') if c == self.sortCol else ''
            self.tree.heading(c, text=h + mark)
        self.fill()

    def sortValue(self, r, col):
        """(empty?, value) of a row in a column: the metric itself for metric columns, the shown text otherwise."""
        from . import agreement
        keys = [k for k, _ in agreement.METRICS]
        if col in keys:
            v = r['m'].get(col)
        elif col == 'shots':
            v = r['res'].get('nShots')
        else:
            v = dict(zip(('tick', 'plan', 'folder', 'treated', 'analysed'), self.values(r))).get(col)
            if col == 'review':
                v = self.values(r)[-1]
        if v is None or (isinstance(v, float) and v != v) or v in ('', '-'):
            return (1, 0)
        return (0, float(v)) if isinstance(v, (int, float)) else (0, str(v).lower())

    def fill(self):
        from . import agreement
        self.tree.delete(*self.tree.get_children())
        rows = agreement.ordered(self.byId.values(), self.orderKey())
        if self.sortCol:
            full = [r for r in rows if not self.sortValue(r, self.sortCol)[0]]
            empty = [r for r in rows if self.sortValue(r, self.sortCol)[0]]
            full.sort(key=lambda r: self.sortValue(r, self.sortCol)[1], reverse=self.sortDesc)
            rows = full + empty
        for r in rows:
            self.tree.insert('', 'end', iid=f"{r['outDir']}|{r['folder']}", values=self.values(r), tags=self.tags(r))
        fitColumns(self.tree, [c for c in self.tree['columns'] if c not in ('tick', 'review')], most=260)
        self.showSummary()

    def showSummary(self):
        from . import agreement
        qt = agreement.text(self.lang())
        rows = list(self.byId.values())
        n = sum(not r['excluded'] for r in rows)
        self.sumTree.delete(*self.sumTree.get_children())
        for k, st in agreement.summary(rows):
            if st:
                kind = agreement.KIND[k]
                self.sumTree.insert('', 'end', values=(qt[k], agreement.count(st), agreement.fmt(st['median'], kind),
                                                       f"{agreement.fmt(st['q1'], kind)} – {agreement.fmt(st['q3'], kind)}",
                                                       f"{agreement.fmt(st['lo'], kind)} – {agreement.fmt(st['hi'], kind)}"))
        fitColumns(self.sumTree, ('m', 'n', 'med', 'iqr', 'range'), least=60)     # headings and cells shown whole
        other, older = self.rest
        self.info.config(text=self.app.t('agInfo', n=n, x=len(rows) - n, o=len(other), d=len(older))
                         + (' ' + self.app.t('agFew', m=agreement.MIN_PLANS) if 0 < n < agreement.MIN_PLANS else ''))
        self.drawTrend()

    def drawTrend(self):
        import datetime
        from . import agreement
        qt = agreement.text(self.lang())
        key = self.trendNames.get(self.trendKey.get(), agreement.TREND[0])
        ax = self.ax; ax.clear()
        pts = agreement.points(list(self.byId.values()), key, self.orderKey())

        def date(x):
            y = int(x)
            return datetime.datetime(y, 1, 1) + datetime.timedelta(days=(x - y) * agreement.daysInYear(y))
        self.trendPts = []
        if pts:
            xs = [p[0] for p in pts]; ys = [p[1] for p in pts]
            ax.plot([date(x) for x in xs], ys, 'o', ms=4, color=theme.ACCENT, alpha=0.8)
            lims = agreement.limitLines(key)
            for v in lims:                                      # the review limit always in sight
                ax.axhline(v, color=theme.DANGER, ls='--', lw=1)
            lo, hi = min(ys + lims), max(ys + lims)
            pad = 0.08 * (hi - lo or abs(hi) or 1)
            ax.set_ylim(lo - pad, hi + pad)
            for i in agreement.outliers(pts, key):                      # the odd ones out carry their name
                ax.annotate(pts[i][2], (date(xs[i]), ys[i]), xytext=(4, 4), textcoords='offset points', fontsize=7, color=theme.DANGER)
            line = agreement.trendLine(xs, ys)
            if line:
                k, b = line
                ax.plot([date(min(xs)), date(max(xs))], [k * min(xs) + b, k * max(xs) + b], color=theme.TEXT, lw=1.2)
                ax.set_title(agreement.slopeText(qt, xs, ys).replace('; ', ';\n'), fontsize=8)     # two lines: fits a narrow plot
            self.trendPts = [(date(x), y, plan) for x, y, plan in pts]
            self.hoverNote = ax.annotate('', (0, 0), xytext=(8, 8), textcoords='offset points', fontsize=8,
                                         bbox=dict(boxstyle='round', fc=theme.SURFACE, ec=theme.FIELD_BORDER), visible=False)
            ax.set_xlabel(self.order.get(), fontsize=9)
        ax.set_ylabel(qt[key], fontsize=9); ax.tick_params(labelsize=8); ax.grid(alpha=0.3)
        self.fig.autofmt_xdate(); self.fig.tight_layout()
        self.canvas.draw_idle()

    def onTrendHover(self, ev):
        note, pts = getattr(self, 'hoverNote', None), getattr(self, 'trendPts', [])
        if note is None or not pts:
            return
        best = None
        if ev.inaxes is self.ax and ev.x is not None:
            import matplotlib.dates as mdates
            for x, y, plan in pts:
                px, py = self.ax.transData.transform((mdates.date2num(x), y))
                d = (px - ev.x) ** 2 + (py - ev.y) ** 2
                if d < 64 and (best is None or d < best[0]):
                    best = (d, x, y, plan)
        if best:
            note.xy = (best[1], best[2]); note.set_text(f'{best[3]}: {best[2]:.3f}'); note.set_visible(True)
        elif not note.get_visible():
            return
        else:
            note.set_visible(False)
        self.canvas.draw_idle()

    def tick(self, iids, state):
        """Tick (take into the summary) or untick (leave out, kept in agreementExclude.json) the plans `iids`."""
        from . import agreement
        reason = agreement.text(self.lang())['excludedHere']
        changes = {}                                       # per output folder, written once
        for iid in iids:
            r = self.byId[iid]
            if bool(r['excluded']) == state:
                changes.setdefault(r['outDir'], []).append((r['folder'], None if state else reason, r['res'].get('rtplanUid')))
                r['excluded'] = None if state else reason
            self.tree.item(iid, values=self.values(r), tags=self.tags(r))
        for outDir, ch in changes.items():
            agreement.setExcludedMany(outDir, ch)
        self.showSummary()

    def onClick(self, e):
        """A click ticks or unticks a plan; Shift+click gives every plan from the last clicked one the same state."""
        tv = self.tree
        if tv.identify_region(e.x, e.y) != 'cell':
            return None
        iid = tv.identify_row(e.y)
        if not iid:
            return None
        state = bool(self.byId[iid]['excluded'])
        ids = list(tv.get_children())
        if e.state & 0x0001 and self.last in ids:              # Shift
            a, b = sorted((ids.index(self.last), ids.index(iid)))
            self.tick(ids[a:b + 1], state)
        else:
            self.tick([iid], state)
        self.last = iid
        return 'break'

    def export(self):
        """The HTML report (and CSV) as shown: ticked plans, chosen order, the excluded ones if asked."""
        from . import agreement
        out = self.app.outDir()
        if not out or not os.path.isdir(out):
            return
        agreement.write(out, [out], self.lang(), self.orderKey(), self.listExcluded.get(), self.profile)
        openPath(os.path.join(out, agreement.fileStem(self.profile) + '.html'))


class OutputPanel:
    """A table like a spreadsheet: one row per run, one column per quantity of the catalogue (metrics.py), named in the
    header cells.  Values from output.py, computed in the background and kept until a run changes; the column list is
    kept in <output>/outputColumns.json."""

    X_DEFAULT = {'D{x}pct': '98', 'D{x}cc': '0p1', 'V{x}Gy': '12', 'V{x}GyPct': '12', 'BED{x}pct': '98', 'BED{x}cc': '0p1',
                 'VBED{x}': '70', 'VBED{x}Pct': '70', 'SFED{x}pct': '98', 'VSFED{x}': '12', 'VSFED{x}Pct': '12',
                 'FollowupDays{x}': '1', 'TDR{x}': '16', 'nSect{x}': '16', 'Sect{x}Pct': '16', 'Sect{x}OpenPct': '16'}

    def __init__(self, app, parent):
        from . import metrics
        self.app, t = app, app.t
        self.lang = app.s.get('language', 'en')
        bar = ttk.Frame(parent); bar.pack(fill='x', padx=8, pady=6)
        ttk.Label(bar, text=t('outProfile')).pack(side='left')
        self.profileKey = app.var('outProfile')               # kept in the settings ('' = all), across a language change
        self.profile = tk.StringVar(value=self.profileKey.get() or t('outAll'))
        self.profileBox = ttk.Combobox(bar, textvariable=self.profile, state='readonly', width=16)
        self.profileBox.pack(side='left', padx=4); self.profileBox.bind('<<ComboboxSelected>>', lambda e: self.pickProfile())
        self.sums = app.var('outSums', tk.BooleanVar)
        ttk.Checkbutton(bar, text=t('outSums'), variable=self.sums, command=self.refresh).pack(side='left', padx=8)
        ttk.Button(bar, text=t('outRecalc'), command=lambda: self.refresh(force=True)).pack(side='left', padx=4)
        ttk.Button(bar, text=t('outCopy'), command=self.copy).pack(side='left', padx=4)
        ttk.Button(bar, text=t('outCsv'), command=self.saveCsv).pack(side='left', padx=4)
        ttk.Button(bar, text=t('outXlsx'), command=self.saveXlsx).pack(side='left')
        ttk.Button(bar, text=t('outReset'), command=self.resetColumns).pack(side='left', padx=4)
        ttk.Button(bar, text=t('outCatalog'), command=self.openCatalog).pack(side='right')
        info = ttk.Frame(parent); info.pack(fill='x', padx=8)              # a row of its own: never cut by the buttons
        self.status = ttk.Label(info, text='', foreground=theme.SECONDARY); self.status.pack(side='left')
        ttk.Label(parent, text=t('outHint'), foreground=theme.SECONDARY, wraplength=1180, justify='left').pack(anchor='w', padx=8)
        pane = ttk.PanedWindow(parent, orient='horizontal'); pane.pack(fill='both', expand=True, padx=8, pady=6)
        left = ttk.Frame(pane); pane.add(left, weight=4)
        left.grid_rowconfigure(1, weight=1); left.grid_columnconfigure(1, weight=1)
        # four parts: the header of the frozen columns (#, the first column), the header of the others (scrolls
        # sideways), the frozen columns (scroll up and down), the rest (both); kept in step through synced()
        self.corner = tk.Frame(left, background=theme.BORDER)
        self.headCanvas = tk.Canvas(left, highlightthickness=0, background=theme.SURFACE, height=10)
        self.leftCanvas = tk.Canvas(left, highlightthickness=0, background=theme.SURFACE, width=10)
        self.canvas = tk.Canvas(left, highlightthickness=0, background=theme.SURFACE)
        self.ys = ttk.Scrollbar(left, orient='vertical', command=self.yview)
        self.xs = ttk.Scrollbar(left, orient='horizontal', command=self.xview)
        self.corner.grid(row=0, column=0, sticky='nsew'); self.headCanvas.grid(row=0, column=1, sticky='ew')
        self.leftCanvas.grid(row=1, column=0, sticky='ns'); self.canvas.grid(row=1, column=1, sticky='nsew')
        self.ys.grid(row=1, column=2, sticky='ns'); self.xs.grid(row=2, column=1, sticky='ew')
        self.head = tk.Frame(self.headCanvas, background=theme.BORDER)
        self.left = tk.Frame(self.leftCanvas, background=theme.BORDER)
        self.grid = tk.Frame(self.canvas, background=theme.BORDER)
        for fr, cv in ((self.head, self.headCanvas), (self.left, self.leftCanvas), (self.grid, self.canvas)):
            cv.create_window((0, 0), window=fr, anchor='nw')
            fr.bind('<Configure>', lambda e, fr=fr, cv=cv: self.fit(fr, cv))
        self.canvas.configure(yscrollcommand=lambda a, b: self.synced('y', a, b), xscrollcommand=lambda a, b: self.synced('x', a, b))
        self.leftCanvas.configure(yscrollcommand=lambda a, b: self.synced('y', a, b))
        self.headCanvas.configure(xscrollcommand=lambda a, b: self.synced('x', a, b))
        self.sortKey, self.sortDesc, self.order = '#', False, {}
        right = ttk.Frame(pane); pane.add(right, weight=1)
        def placeSash(e):                                # the table gets most of the width; the catalogue about a fifth
            if e.width > 200 and not getattr(pane, 'sashPlaced', False):
                pane.sashPlaced = True; pane.sashpos(0, int(e.width * 0.8))
        pane.bind('<Configure>', placeSash, add='+')
        sb = ttk.Frame(right); sb.pack(fill='x')
        ttk.Label(sb, text=t('outSearch')).pack(side='left')
        self.search = tk.StringVar()
        e = ttk.Entry(sb, textvariable=self.search); e.pack(side='left', fill='x', expand=True, padx=4)
        self.search.trace_add('write', lambda *a: self.fillCatalog())
        self.catList = tk.Listbox(right, exportselection=False, width=24)
        self.catList.pack(fill='both', expand=True, pady=4)
        self.catList.bind('<<ListboxSelect>>', lambda e: self.describe())
        self.catList.bind('<Double-1>', lambda e: self.addFromCatalog())
        self.catInfo = ttk.Label(right, text='', wraplength=230, justify='left'); self.catInfo.pack(fill='x')
        right.bind('<Configure>', lambda e: self.catInfo.configure(wraplength=max(120, e.width - 8)), add='+')
        self.catalog = metrics.CATALOG
        self.columns, self.runs, self.cache, self.errors = [], [], {}, {}
        self.events = queue.Queue(); self.busy = False; self.outDirShown = None; self.stamps = {}
        self.fillCatalog()

    # ------------------------------------------------------------------------------------------- the catalogue
    def label(self, c):
        return c['tr'] if self.lang == 'tr' else c['en']

    def fillCatalog(self):
        q = self.search.get().strip().lower()
        self.shown = [c for c in self.catalog if not q or q in c['key'].lower() or q in self.label(c).lower()]
        self.catList.delete(0, 'end')
        for c in self.shown:
            self.catList.insert('end', f"{c['key']}  —  {self.label(c)}")

    def describe(self):
        sel = self.catList.curselection()
        if not sel:
            return
        c = self.shown[sel[0]]
        t = self.app.t
        d = c['definitionTr'] if self.lang == 'tr' and c.get('definitionTr') else c['definition']
        lines = [f"{c['key']}: {self.label(c)}", d]
        if c['unit']:
            lines.append(f"{t('outUnit')}: {c['unit']}")
        if c['regions']:
            lines.append(f"{t('outRegions')}: {', '.join(c['regions'])}")
        lines.append(t('outStatus_' + c['status']) + (f"  [{c['source']}]" if c['source'] else ''))
        self.catInfo.config(text='\n'.join(x for x in lines if x))

    def addFromCatalog(self):
        sel = self.catList.curselection()
        if not sel:
            return
        c = self.shown[sel[0]]
        name = c['key'].replace('{x}', self.X_DEFAULT.get(c['key'], '1'))
        if c['regions']:
            name += '_' + ('tgt1' if 'tgtN' in c['regions'] else c['regions'][0])
        self.setColumns(self.columns + [name])

    def openCatalog(self):
        p = os.path.join(REPO, 'docs', 'metrics_tr.docx' if self.lang == 'tr' else 'metrics.docx')
        if os.path.exists(p):
            openPath(p)

    # ---------------------------------------------------------------------------------------------- columns
    def setColumns(self, cols, compute=True):
        from . import output
        self.columns = [c for c in cols if c]           # the same name twice is shown in orange until it is changed
        out = self.app.outDir()
        if out and os.path.isdir(out):
            output.saveColumns(out, self.columns)
        self.draw()
        if compute:
            self.compute()

    def resetColumns(self):
        from . import output
        self.setColumns(list(output.DEFAULT_COLUMNS))

    def headerMenu(self, e, i):
        m = tk.Menu(self.grid, tearoff=0)
        cols = self.columns
        m.add_command(label=self.app.t('outLeft'), state='normal' if i > 0 else 'disabled',
                      command=lambda: self.setColumns(cols[:i - 1] + [cols[i], cols[i - 1]] + cols[i + 1:], compute=False))
        m.add_command(label=self.app.t('outRight'), state='normal' if i < len(cols) - 1 else 'disabled',
                      command=lambda: self.setColumns(cols[:i] + [cols[i + 1], cols[i]] + cols[i + 2:], compute=False))
        m.add_separator()
        m.add_command(label=self.app.t('outRemove'), command=lambda: self.setColumns(cols[:i] + cols[i + 1:], compute=False))
        m.tk_popup(e.x_root, e.y_root)

    def rename(self, i, var):
        name = var.get().strip()
        cols = list(self.columns)
        if i < len(cols):
            if name == cols[i]:
                return
            cols[i] = name
        elif name:
            cols.append(name)
        else:
            return
        self.setColumns(cols)

    # ------------------------------------------------------------------------------------------------ table
    def refresh(self, force=False):
        """Read the runs of the output folder (and the column list) again; compute what is missing."""
        from . import output
        out = self.app.outDir()
        if not out or not os.path.isdir(out):
            self.runs = []; self.draw(); self.status.config(text=self.app.t('outNoRuns')); return
        output.BEDROCK_PATH = (self.app.current().get('bedrockPath') or None)    # part of every cell's key (stamp)
        self.stamps = {}                                  # read again once per refresh, not once per cell
        if out != self.outDirShown:
            self.columns = output.loadColumns(out); self.cache = output.loadCache(out); self.outDirShown = out
        everyRun = output.runs(out, None, sums=True)
        profs = sorted({r.res.get('profile') for r in everyRun} - {None})
        self.profileBox.config(values=[self.app.t('outAll')] + profs)
        prof = self.profileKey.get()
        self.profile.set(prof if prof in profs else self.app.t('outAll'))
        self.runs = [r for r in everyRun if (prof not in profs or r.res.get('profile') == prof) and (self.sums.get() or not r.isSum)]
        self.order = runOrder(everyRun)
        if force:                                         # Recalculate: everything again, the saved cells too
            self.cache = {}; output.clearCache(out)
        self.sortRuns()
        self.draw()
        if not self.runs:
            self.status.config(text=self.app.t('outNoRuns')); return
        self.compute()

    def pickProfile(self):
        p = self.profile.get()
        self.profileKey.set('' if p == self.app.t('outAll') else p)
        self.refresh()

    def key(self, run, col):
        return (os.path.basename(run.path), self.stamp(run), col)

    def stamp(self, run):
        """When the run (and its plan's TPS-values run, which the _gp columns read), the structure roles (the
        regions follow them), the session places, the registrations and the inventory were last written, and the
        BEDROCK folder (the _BR columns): a change of any of them computes the cell again.  Kept per run until the next
        refresh."""
        if run.path not in self.stamps:
            self.stamps[run.path] = self.readStamp(run)
        return self.stamps[run.path]

    def readStamp(self, run):
        from . import coreg, output, sessions
        out = []
        for name in (structures.ROLES_FILE, sessions.FILE, os.path.join(coreg.FOLDER, 'registrations.json'),
                     os.path.join('inventory', 'inventory.json')):
            try:
                out.append(os.path.getmtime(os.path.join(self.app.outDir(), name)))
            except OSError:
                out.append(0)
        out.append(output.BEDROCK_PATH or '')
        for r in (run, output.gpRun(run)):
            try:
                out.append(os.path.getmtime(os.path.join(r.path, 'summary.json')) if r is not None else 0)
            except OSError:
                out.append(0)
        return tuple(out)

    def compute(self):
        """Compute the missing cells in a background thread, one run at a time (its arrays loaded once)."""
        from . import output
        if self.busy:
            self.again = True; return
        output.BEDROCK_PATH = (self.app.current().get('bedrockPath') or None)    # for the _BR columns
        todo = [(r, [c for c in self.columns if self.key(r, c) not in self.cache]) for r in self.runs]
        todo = [(r, cols) for r, cols in todo if cols]
        if not todo:
            if getattr(self, 'dirty', False):
                self.saveCache()
            self.showDone(); return
        self.busy, self.again = True, False
        try:                                              # read once for all the runs, not once per run
            from . import inventory
            inv = inventory.load(self.app.outDir())
            for r, _ in todo:
                if r.inv is None and r.outDir == self.app.outDir():
                    r.inv = inv
        except (OSError, ValueError):
            pass

        def work():
            for n, (run, cols) in enumerate(todo):
                unread = set()
                values, errors = output.table([run], cols, unread=unread)
                self.events.put(('row', run, cols, values[0], errors, unread, n + 1, len(todo)))
            self.events.put(('done',))
        threading.Thread(target=work, daemon=True).start()
        self.poll()

    def poll(self):
        try:
            while True:
                ev = self.events.get_nowait()
                if ev[0] == 'row':
                    _, run, cols, values, errors, unread, i, n = ev
                    for c, v in zip(cols, values):
                        if c not in errors and c not in unread:    # a cell that could not be read: tried again next time
                            self.cache[self.key(run, c)] = v
                    self.dirty = True
                    self.errors.update(errors)
                    for c in cols:
                        if c not in errors:
                            self.errors.pop(c, None)
                    self.status.config(text=self.app.t('outProgress', i=i, n=n))
                    self.fillRow(run)
                else:
                    self.busy = False
                    if getattr(self, 'again', False):
                        self.compute(); return
                    self.saveCache()
                    self.sortRuns(); self.draw(); self.showDone(); return
        except queue.Empty:
            pass
        if self.grid.winfo_exists():
            self.grid.after(150, self.poll)

    def showDone(self):
        old = sum(1 for r in self.runs if r.meta() is None)
        text = self.app.t('outDone', n=len(self.runs), c=len(self.columns))
        if old:
            text += '   ' + self.app.t('outOld', n=old)
        bad = [self.errorText(e) for c, e in self.errors.items() if c in self.columns]
        dup = self.duplicates()
        if dup:
            bad.append(self.app.t('outDup', c=', '.join(dup)))
        self.status.config(text=text + ('   ' + ' | '.join(bad) if bad else ''), foreground=theme.DANGER if bad else theme.SECONDARY)

    def duplicates(self):
        import collections
        return [c for c, n in collections.Counter(self.columns).items() if n > 1]

    def errorText(self, e):
        if self.lang != 'tr':
            return e
        for en, tr in ((': not a valid SPSS name', ': geçerli bir SPSS adı değil'), (': no such quantity', ': katalogda yok'),
                       (' takes a region', ' bir bölge ister'), (' takes no region', ' bölge almaz'),
                       (': _t<k> goes only with BED and SFED quantities', ': _t<k> yalnız BED ve SFED büyüklükleriyle')):
            e = e.replace(en, tr)
        return e

    def saveCache(self):
        """The cells of the runs there are now, to <output>/outputCache.json: the next opening needs no computing."""
        from . import output
        self.dirty = False
        out = self.app.outDir()
        if not out or not os.path.isdir(out):
            return
        now = {(os.path.basename(r.path), self.stamp(r)) for r in output.runs(out, None, sums=True)}
        try:
            output.saveCache(out, {k: v for k, v in self.cache.items() if (k[0], k[1]) in now})
        except OSError:
            pass

    def cell(self, run, col):
        from . import output
        if col == '#':
            return str(self.order.get(run.path, ''))
        return output.text(self.cache.get(self.key(run, col)), 5)

    # ----------------------------------------------------------------------------------------------- sorting
    def sortRuns(self):
        """Rows in the order chosen in the sort strip under the header: '#' (the order the runs finished) by default;
        numbers as numbers, empty cells last either way."""
        if self.sortKey == '#':
            self.runs.sort(key=lambda r: self.order.get(r.path, 0), reverse=self.sortDesc); return
        if self.sortKey not in self.columns:
            self.sortKey, self.sortDesc = '#', False; self.sortRuns(); return
        vals = {r.path: self.cache.get(self.key(r, self.sortKey)) for r in self.runs}

        def empty(v):
            return v is None or (isinstance(v, float) and v != v) or v == ''
        full = [r for r in self.runs if not empty(vals[r.path])]
        full.sort(key=lambda r: (0, float(vals[r.path]), '') if isinstance(vals[r.path], (int, float, np.number))
                  else (1, 0.0, str(vals[r.path]).lower()), reverse=self.sortDesc)
        self.runs = full + [r for r in self.runs if empty(vals[r.path])]

    def sortBy(self, col):
        self.sortDesc = not self.sortDesc if self.sortKey == col else False
        self.sortKey = col
        self.sortRuns(); self.draw()

    # --------------------------------------------------------------------------------------- the four parts
    def fit(self, frame, canvas):
        canvas.configure(scrollregion=canvas.bbox('all'))
        if canvas is self.headCanvas:
            canvas.configure(height=frame.winfo_reqheight())
        elif canvas is self.leftCanvas:
            canvas.configure(width=frame.winfo_reqwidth())

    def yview(self, *args):
        self.canvas.yview(*args); self.leftCanvas.yview(*args)

    def xview(self, *args):
        self.canvas.xview(*args); self.headCanvas.xview(*args)

    def synced(self, axis, first, last):
        """A part has scrolled (wheel, bar or drag): the bar and the other part on that axis follow."""
        (self.ys if axis == 'y' else self.xs).set(first, last)
        for cv in (self.canvas, self.leftCanvas) if axis == 'y' else (self.canvas, self.headCanvas):
            view = cv.yview() if axis == 'y' else cv.xview()
            if abs(view[0] - float(first)) > 1e-9:
                (cv.yview_moveto if axis == 'y' else cv.xview_moveto)(first)

    def width(self, col):
        """Characters for a column: its name or its longest value, 12 to 40."""
        n = max([len(col)] + [len(self.cell(r, col)) for r in self.runs] if col else [0])
        return max(12, min(40, n + 2))

    def draw(self):
        """The header cells (editable) over a sort strip, and one row of read-only cells per run; '#' and the first
        column stay on the left when the table scrolls sideways, the header stays on top."""
        for part in (self.corner, self.head, self.left, self.grid):
            for c in range(part.grid_size()[0]):
                part.columnconfigure(c, minsize=0)
            for w in part.winfo_children():
                w.destroy()
        self.cells, self.headers, self.drag = {}, [], None
        widths = {c: self.width(c) for c in self.columns}
        dup = set(self.duplicates())
        nFrozen = 1 if self.columns else 0                 # the first column stays with '#'

        def where(i):                                      # (header frame, body frame, grid column) of column i
            return (self.corner, self.left, i + 1) if i < nFrozen else (self.head, self.grid, i - nFrozen)

        def sortCell(parent, col, c):
            mark = ('▼' if self.sortDesc else '▲') if self.sortKey == col else '⇅'
            lab = tk.Label(parent, text=mark, background=theme.HEAD, foreground=theme.ACCENT if self.sortKey == col else theme.MUTED,
                           font=uiFont(8), cursor='hand2')
            lab.grid(row=1, column=c, sticky='nsew', padx=(0, 1), pady=(0, 1))
            lab.bind('<Button-1>', lambda ev, col=col: self.sortBy(col))
        e = tk.Entry(self.corner, width=5, relief='flat', font=uiFont(9, 'bold'), background=theme.HEAD_SOFT,
                     disabledbackground=theme.HEAD_SOFT, disabledforeground=theme.TEXT, justify='center')
        e.insert(0, '#'); e.configure(state='disabled')
        e.grid(row=0, column=0, sticky='nsew', padx=(0, 1), pady=(0, 1))
        sortCell(self.corner, '#', 0)
        for i, col in enumerate(self.columns + ['']):
            var = tk.StringVar(value=col)
            bg, fg = ((theme.DANGER_SOFT, theme.DANGER) if col in self.errors else (theme.WARNING_SOFT, theme.WARNING) if col in dup else (theme.HEAD_SOFT, theme.TEXT))
            hp, _, c = where(i)
            e = tk.Entry(hp, textvariable=var, width=widths.get(col, 12), relief='flat',
                         font=uiFont(9, 'bold'), background=bg, foreground=fg)
            if not col:
                e.insert(0, ''); e.configure(foreground=theme.MUTED)
                var.set(self.app.t('outNew'))
                e.bind('<FocusIn>', lambda ev, v=var: v.get() == self.app.t('outNew') and v.set(''))
            e.grid(row=0, column=c, sticky='nsew', padx=(0, 1), pady=(0, 1))
            if col:
                sortCell(hp, col, c)
            else:
                tk.Label(hp, text='', background=theme.HEAD).grid(row=1, column=c, sticky='nsew', padx=(0, 1), pady=(0, 1))
            e.bind('<Return>', lambda ev, i=i, v=var: self.rename(i, v))
            e.bind('<FocusOut>', lambda ev, i=i, v=var: v.get() != self.app.t('outNew') and self.rename(i, v))
            if col:
                for button in ('<Button-3>', '<Button-2>') if sys.platform == 'darwin' else ('<Button-3>',):
                    e.bind(button, lambda ev, i=i: self.headerMenu(ev, i))
                e.bind('<ButtonPress-1>', lambda ev, i=i: self.dragStart(ev, i))
                e.bind('<B1-Motion>', self.dragMove)
                e.bind('<ButtonRelease-1>', self.dragEnd)
                self.headers.append(e)
        # the body: one read-only text per column, a line per run (a widget per cell takes seconds to build and to
        # destroy with a few hundred runs); every other line shaded
        self.rowOf = {run.path: r for r, run in enumerate(self.runs, start=1)}
        self.cells[-1] = self.bodyColumn(self.left, 0, [self.cell(run, '#') for run in self.runs], 5, 'center', theme.SUNKEN)
        for i, col in enumerate(self.columns):
            _, bp, c = where(i)
            self.cells[i] = self.bodyColumn(bp, c, [self.cell(run, col) for run in self.runs], widths[col],
                                            'left' if col in ('patient', 'plan', 'archive', 'planName', 'flags', 'planStatus',
                                                              'profile') else 'right', theme.SURFACE)
        # header (bold) and body sit in separate grids: give each column the wider of the two, in pixels, in both
        pairs = [(self.corner, self.left, 0)] + [where(i) for i in range(len(self.columns) + 1)]
        for hp, bp, c in pairs:
            w = max([s.winfo_reqwidth() for s in hp.grid_slaves(column=c) + bp.grid_slaves(column=c)] or [0]) + 1
            hp.columnconfigure(c, minsize=w); bp.columnconfigure(c, minsize=w)
        self.marker = tk.Frame(self.head, background=theme.ACCENT, width=3)

    def bodyColumn(self, parent, c, lines, width, justify, background):
        """A column of the body: a read-only text (it can be selected and copied) that scrolls with the table, not by
        itself (inTable: the wheel goes to the table)."""
        x = tk.Text(parent, width=width, height=max(1, len(lines)), wrap='none', padx=4, pady=0,
                    font='TkTextFont', borderwidth=0, highlightthickness=0, background=background, spacing1=2, spacing3=2, cursor='')
        x.inTable = True
        x.tag_configure('cell', justify=justify); x.tag_configure('odd', background=theme.HOVER)
        for r, text in enumerate(lines, start=1):
            x.insert('end', text + ('\n' if r < len(lines) else ''), ('cell', 'odd') if r % 2 == 0 else ('cell',))
        x.configure(state='disabled')
        x.grid(row=2, column=c, sticky='nsew', padx=(0, 1))
        return x

    def fillRow(self, run):
        r = self.rowOf.get(run.path)
        for i, col in enumerate(self.columns):
            x = self.cells.get(i)
            if x is None or r is None:
                continue
            x.configure(state='normal')
            x.delete(f'{r}.0', f'{r}.end')
            x.insert(f'{r}.0', self.cell(run, col), ('cell', 'odd') if r % 2 == 0 else ('cell',))
            x.configure(state='disabled')

    # ------------------------------------------------------------------------------------- drag a header to move it
    def dragStart(self, ev, i):
        self.drag = dict(i=i, x=ev.x_root, on=False)

    def dropIndex(self, x):
        """Where the dragged column goes: its position among the other columns, from the pointer's x (screen)."""
        i = self.drag['i']
        others = [j for j in range(len(self.headers)) if j != i]
        k = sum(1 for j in others if self.headers[j].winfo_rootx() + self.headers[j].winfo_width() / 2 < x)
        return others, k

    def dragMove(self, ev):
        if not self.drag:
            return None
        if not self.drag['on'] and abs(ev.x_root - self.drag['x']) < 10:
            return None                                   # a click (to edit the name), not a drag yet
        self.drag['on'] = True
        self.headers[self.drag['i']].configure(cursor='fleur')
        left, right = self.canvas.winfo_rootx(), self.canvas.winfo_rootx() + self.canvas.winfo_width()
        if ev.x_root > right - 30:                        # at an edge the table scrolls along
            self.xview('scroll', 1, 'units')
        elif left <= ev.x_root < left + 30:
            self.xview('scroll', -1, 'units')
        others, k = self.dropIndex(ev.x_root)
        if not others:
            return 'break'
        h = self.headers[others[k]] if k < len(others) else self.headers[others[-1]]
        if h.master is self.head:
            x = h.winfo_x() - 2 if k < len(others) else h.winfo_x() + h.winfo_width()
            self.marker.place(in_=self.head, x=x, y=0, relheight=1.0)
            self.marker.lift()
        else:
            self.marker.place_forget()
        return 'break'

    def dragEnd(self, ev):
        d, self.drag = self.drag, None
        if not d or not d['on']:
            return None
        self.marker.place_forget()
        self.drag = d
        others, k = self.dropIndex(ev.x_root)
        self.drag = None
        order = [self.columns[j] for j in others]
        order.insert(k, self.columns[d['i']])
        if order != self.columns:
            self.setColumns(order, compute=False)
        else:
            self.headers[d['i']].configure(cursor='')
        return 'break'

    # ----------------------------------------------------------------------------------------------- export
    def values(self):
        return [[self.cache.get(self.key(r, c)) for c in self.columns] for r in self.runs]

    def exportable(self):
        dup = self.duplicates()
        if dup:
            messagebox.showwarning('BEDMAP', self.app.t('outDupBlock', c=', '.join(dup)))
        return not dup

    def copy(self):
        """The table as tab-separated text (paste into a spreadsheet)."""
        from . import output
        if not self.exportable():
            return
        lines = ['\t'.join(self.columns)] + ['\t'.join(output.text(v, 8) for v in row) for row in self.values()]
        self.app.clipboard_clear(); self.app.clipboard_append('\n'.join(lines) + '\n')

    def saveCsv(self):
        from . import output
        if not self.exportable():
            return
        out = self.app.outDir()
        path = filedialog.asksaveasfilename(initialdir=out if out and os.path.isdir(out) else None, initialfile='output.csv',
                                            defaultextension='.csv', filetypes=[('CSV', '*.csv')])
        if path:
            output.writeCsv(path, self.columns, self.values())

    def saveXlsx(self):
        from . import output
        if not self.exportable():
            return
        out = self.app.outDir()
        path = filedialog.asksaveasfilename(initialdir=out if out and os.path.isdir(out) else None, initialfile='output.xlsx',
                                            defaultextension='.xlsx', filetypes=[('Excel', '*.xlsx')])
        if path:
            try:
                output.writeXlsx(path, self.columns, self.values())
            except ImportError:
                messagebox.showerror('BEDMAP', 'pip install openpyxl')
            except OSError as e:
                messagebox.showerror('BEDMAP', self.app.t('openFailed', p=path, e=e))


def runOrder(runs):
    """{run path: 1, 2, ...} in the order the runs finished (summary 'finished', to the minute; the file's time where it
    has none), the runs of one minute by plan and profile (the file's time is no guide: the TPS-check profile's check is
    written into the summaries of the plan's other profiles after them)."""
    def when(r):
        done = r.res.get('finished')
        if not done:
            try:
                done = time.strftime('%Y-%m-%d %H:%M', time.localtime(os.path.getmtime(os.path.join(r.path, 'summary.json'))))
            except OSError:
                done = ''
        return (done, str(r.res.get('plan') or ''), str(r.res.get('profile') or ''))
    return {r.path: n for n, r in enumerate(sorted(runs, key=when), start=1)}


class FollowImage:
    """A registered series sampled at Leksell points (as imaging.ArchiveImage is), through its confirmed transform."""

    def __init__(self, volume, movingToLeksell):
        self.volume = volume
        self.leksellToPatient = np.linalg.inv(np.array(movingToLeksell, float))
        self.window = volume.window

    def sampleLeksell(self, points):
        P = np.asarray(points, float) @ self.leksellToPatient[:3, :3].T + self.leksellToPatient[:3, 3]
        return self.volume.samplePatient(P)


class ConfirmWindow:
    """One registration at a time: the planning images and the moved series on three planes through the plan's
    isocentres, as a blend or a checkerboard; a click on a plane moves the other two there.  Confirm, reject, or later."""

    def __init__(self, app, rid=None, review=False):
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        from matplotlib.figure import Figure
        self.app = app; t = app.t
        self.review = review                       # going through the decided registrations again (unchecked ones first)
        self.top = top = tk.Toplevel(app); top.title(t('cfReviewTitle' if review else 'cfTitle')); fitScreen(top, 1300, 640)
        top.transient(app); top.bind('<Escape>', lambda e: top.destroy())   # above the window it belongs to
        head = ttk.Frame(top); head.pack(fill='x', padx=8, pady=6)
        self.title = ttk.Label(head, text='', font=uiFont(11, 'bold')); self.title.pack(side='left')
        self.count = ttk.Label(head, text='', foreground=theme.SECONDARY); self.count.pack(side='right')
        self.info = ttk.Label(top, text='', foreground=theme.TEXT_SOFT, wraplength=1250, justify='left'); self.info.pack(fill='x', padx=8)
        bar = ttk.Frame(top); bar.pack(fill='x', padx=8, pady=4)
        self.mode = tk.StringVar(value='blend')
        for m in ('blend', 'checker', 'lens'):
            ttk.Radiobutton(bar, text=t('cf_' + m), value=m, variable=self.mode, command=self.draw).pack(side='left', padx=(0, 8))
        ttk.Label(bar, text=t('cfMix')).pack(side='left', padx=(12, 4))
        self.mix = tk.DoubleVar(value=0.5)
        ttk.Scale(bar, from_=0, to=1, variable=self.mix, command=lambda v: self.draw(), length=220).pack(side='left')
        self.lensMm = tk.IntVar(value=30); self.lensSwap = tk.BooleanVar(value=False)
        ttk.Label(bar, text=t('cfLensSize')).pack(side='left', padx=(12, 2))
        ttk.Spinbox(bar, from_=5, to=150, increment=5, width=4, textvariable=self.lensMm, command=self.draw).pack(side='left')
        ttk.Checkbutton(bar, text=t('cfLensSwap'), variable=self.lensSwap, command=self.draw).pack(side='left', padx=(6, 0))
        ttk.Label(bar, text=t('cfHint'), foreground=theme.SECONDARY).pack(side='left', padx=12)
        btns = ttk.Frame(top); btns.pack(side='bottom', fill='x', padx=8, pady=8)
        ttk.Button(btns, text=t('cfConfirm'), command=lambda: self.decide('confirmed')).pack(side='right')
        ttk.Button(btns, text=t('cfReject'), command=lambda: self.decide('rejected')).pack(side='right', padx=6)
        ttk.Button(btns, text=t('cfNext' if review else 'cfLater'), command=self.later).pack(side='right')
        if review:
            ttk.Label(btns, text=t('cfReviewNote'), foreground=theme.WARNING).pack(side='left')
        self.fig = Figure(figsize=(12, 4.6)); self.axes = self.fig.subplots(1, 3)
        self.canvas = FigureCanvasTkAgg(self.fig, master=top); self.canvas.get_tk_widget().pack(fill='both', expand=True)
        self.canvas.mpl_connect('button_press_event', self.onClick)
        self.canvas.mpl_connect('motion_notify_event', self.onMove)
        self.cache, self.skipped, self.rid = {}, set(), None
        self.lensAt, self.lensArt = {}, {}
        self.show(rid or self.next())

    def waiting(self):
        if self.review:
            recs = self.app.coregStore().byState('confirmed', 'rejected')
            return sorted(recs, key=lambda k: (not recs[k].get('unchecked'), recs[k].get('decided', '')))
        recs = self.app.coregStore().byState('computed')
        return sorted(recs, key=lambda k: recs[k].get('computed', ''))

    def next(self):
        w = [r for r in self.waiting() if r not in self.skipped and r != self.rid]
        return w[0] if w else None

    def showCount(self):
        w = self.waiting()
        if self.review:
            recs = self.app.coregStore().records()
            self.count.config(text=self.app.t('cfReviewCount', n=len(w), u=sum(1 for r in w if recs[r].get('unchecked')),
                                              k=len(self.skipped)))
        else:
            self.count.config(text=self.app.t('cfCount', n=len(w)))

    def show(self, rid):
        from . import coreg
        app = self.app
        if rid is None:
            self.top.destroy(); return
        self.rid = rid
        rec = app.coregStore().get(rid)
        app.config(cursor='watch'); self.top.config(cursor='watch')
        self.top.update_idletasks()                        # redraw only: a click queued now must not decide the next one unseen
        try:
            inv = app.inventoryDict()
            if ('plan', rec['plan']) not in self.cache:
                _, plan = coreg.planOf(inv, rec['plan'])
                self.cache[('plan', rec['plan'])] = (plan, coreg.Volume.fromStack(plan, rec['fixedStack']),
                                                     coreg.patientToLeksell(plan, rec['fixedStack']))
            plan, fixed, P2L = self.cache[('plan', rec['plan'])]
            if ('src', rec['source']) not in self.cache:
                self.cache[('src', rec['source'])] = coreg.movingVolume(inv, rec['source'])[0]
            moving = self.cache[('src', rec['source'])]
        except Exception as e:  # noqa: BLE001  (images moved or unreadable): say so and go on with the next one
            app.config(cursor=''); self.top.config(cursor='')
            messagebox.showerror('BEDMAP', f'{rid}: {e}', parent=self.top)
            self.skipped.add(rid); self.show(self.next()); return
        finally:
            app.config(cursor='')
            if self.top.winfo_exists():
                self.top.config(cursor='')
        self.fixed, self.P2L, self.moving, self.M = fixed, P2L, moving, np.array(rec['movingToLeksell'], float)
        self.centre = np.mean([s['isoLeksell'] for s in plan['shots']], axis=0) if plan['shots'] else \
            (P2L[:3, :3] @ fixed.centre() + P2L[:3, 3])
        t = app.t
        self.title.config(text=f"{rec['plan']}  ←  {app.sourceLabel(rec)}   [{t('mrState_' + rec['state'])}]"
                               + (f"  {t('cfUnchecked')}" if rec.get('unchecked') else ''))
        parts = [t('cfMethod_' + rec['method'])]
        if rec.get('note'):
            parts.append(rec['note'])
        if rec['method'] == 'mutualInfo':
            parts.append(t('cfMi', a=rec.get('mi0', float('nan')), b=rec.get('mi1', float('nan')), r=rec.get('rotationDeg', 0),
                           d=rec.get('shiftMm', 0), i=t('cfInit_' + rec.get('init', 'centres')), s=rec.get('seconds', 0)))
            if rec.get('startKept'):
                parts.append(t('cfKept'))
        self.info.config(text='  ·  '.join(parts))
        self.showCount(); self.planes(); self.draw()

    def planes(self):
        from . import coreg
        self.views = coreg.previewPlanes(self.fixed, self.P2L, self.moving, self.M, self.centre)

    def draw(self):
        fw, mw = self.fixed.window, self.moving.window
        for ax, (name, f, m, extent, axes) in zip(self.axes, self.views):
            ax.clear()
            fn = np.clip((np.nan_to_num(f) - fw[0]) / (fw[1] - fw[0] + 1e-9), 0, 1)
            mn = np.clip((np.nan_to_num(m) - mw[0]) / (mw[1] - mw[0] + 1e-9), 0, 1)
            if self.mode.get() == 'checker':
                k = (np.add.outer(np.arange(f.shape[0]) // 15, np.arange(f.shape[1]) // 15) % 2).astype(bool)
                img = np.where(k, fn, mn)
                ax.imshow(img, cmap='gray', extent=extent, vmin=0, vmax=1, interpolation='bilinear')
            elif self.mode.get() == 'lens':               # one square: inside one image, outside the other
                at = self.lensAt.setdefault(ax, (self.centre[axes[0]], self.centre[axes[1]]))
                im = ax.imshow(self.lensImage(fn, mn, extent, at), cmap='gray', extent=extent, vmin=0, vmax=1, interpolation='bilinear')
                self.lensArt[ax] = (im, fn, mn, extent, self.lensSquare(ax, at))
            else:                                         # planning images green, the moved series magenta: grey where they agree
                a = float(self.mix.get())
                rgb = np.stack([2 * a * mn, 2 * (1 - a) * fn, 2 * a * mn], -1)
                ax.imshow(np.clip(rgb, 0, 1), extent=extent, interpolation='bilinear')
            ax.axvline(self.centre[axes[0]], color='#ffd400', lw=0.6, alpha=0.6)
            ax.axhline(self.centre[axes[1]], color='#ffd400', lw=0.6, alpha=0.6)
            ax.set_title(self.app.t('cfPlane_' + name), fontsize=9)
            ax.set_xlabel('Leksell ' + 'xyz'[axes[0]] + ' (mm)', fontsize=8); ax.set_ylabel('Leksell ' + 'xyz'[axes[1]] + ' (mm)', fontsize=8)
            ax.tick_params(labelsize=7)
        self.fig.tight_layout(); self.canvas.draw_idle()

    def lensHalf(self):
        try:
            return max(2.5, float(self.lensMm.get()) / 2)
        except (tk.TclError, ValueError):
            return 15.0

    def lensImage(self, fn, mn, extent, at):
        """The planning image with the moved series inside the square about `at` (mm), or the other way round."""
        left, right, bottom, top = extent
        rows, cols = fn.shape
        xs = left + (np.arange(cols) + 0.5) * (right - left) / cols
        ys = top + (np.arange(rows) + 0.5) * (bottom - top) / rows        # row 0 at the top of the image
        h = self.lensHalf()
        inside = np.outer(np.abs(ys - at[1]) <= h, np.abs(xs - at[0]) <= h)
        a, b = (fn, mn) if self.lensSwap.get() else (mn, fn)
        return np.where(inside, a, b)

    def lensSquare(self, ax, at):
        from matplotlib.patches import Rectangle
        h = self.lensHalf()
        return ax.add_patch(Rectangle((at[0] - h, at[1] - h), 2 * h, 2 * h, fill=False, ec='#ffd400', lw=0.9))

    def onMove(self, e):
        """Lens view: the square follows the pointer on the plane under it."""
        if self.mode.get() != 'lens' or e.inaxes not in self.lensArt or e.xdata is None:
            return
        im, fn, mn, extent, sq = self.lensArt[e.inaxes]
        at = (e.xdata, e.ydata)
        self.lensAt[e.inaxes] = at
        im.set_data(self.lensImage(fn, mn, extent, at))
        h = self.lensHalf()
        sq.set_xy((at[0] - h, at[1] - h)); sq.set_width(2 * h); sq.set_height(2 * h)
        self.canvas.draw_idle()

    def onClick(self, e):
        if e.inaxes is None or e.xdata is None or e.inaxes not in list(self.axes):
            return
        k = list(self.axes).index(e.inaxes)
        a, b = self.views[k][4]
        self.centre = np.array(self.centre, float); self.centre[a] = e.xdata; self.centre[b] = e.ydata
        self.lensAt = {}
        self.planes(); self.draw()

    def decide(self, state):
        if getattr(self, 'busy', False) or not self.top.winfo_exists():
            return
        self.busy = True
        try:
            self.decideNow(state)
        finally:
            self.busy = False

    def later(self):
        if getattr(self, 'busy', False):
            return
        self.skipped.add(self.rid)
        self.show(self.next())

    def decideNow(self, state):
        rec = self.app.coregStore().put(self.rid, state=state, decided=time.strftime('%Y-%m-%d %H:%M'), unchecked=False)
        if self.review:                                  # stays in the list: go on to the next one
            self.skipped.add(self.rid)
        if rec['plan'] in self.app.planTree.get_children():
            self.app.showSources(rec['plan'])
        self.app.showCoregState()
        if state == 'confirmed':
            self.app.trySums()
        self.show(self.next())


class FrameWindow:
    """The rod fit of a plan without its archive (frameRods.py), one plan at a time: three axial slices of its planning
    MR, with a ring where each fitted rod crosses the slice; the fit is right when the rings sit on the bright dots of
    the indicator plates.  Confirm, reject, or later; plans waiting for a look first, then the decided ones."""

    def __init__(self, app):
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        from matplotlib.figure import Figure
        self.app = app; t = app.t
        self.top = top = tk.Toplevel(app); top.title(t('frTitle')); fitScreen(top, 1300, 640)
        top.transient(app); top.bind('<Escape>', lambda e: top.destroy())   # above the window it belongs to
        head = ttk.Frame(top); head.pack(fill='x', padx=8, pady=6)
        self.title = ttk.Label(head, text='', font=uiFont(11, 'bold')); self.title.pack(side='left')
        self.count = ttk.Label(head, text='', foreground=theme.SECONDARY); self.count.pack(side='right')
        self.info = ttk.Label(top, text='', foreground=theme.TEXT_SOFT, wraplength=1250, justify='left'); self.info.pack(fill='x', padx=8)
        ttk.Label(top, text=t('frHint'), foreground=theme.SECONDARY, wraplength=1250, justify='left').pack(fill='x', padx=8, pady=(2, 0))
        btns = ttk.Frame(top); btns.pack(side='bottom', fill='x', padx=8, pady=8)
        ttk.Button(btns, text=t('frConfirm'), command=lambda: self.decide('confirmed')).pack(side='right')
        ttk.Button(btns, text=t('frReject'), command=lambda: self.decide('rejected')).pack(side='right', padx=6)
        self.laterButton = ttk.Button(btns, text=t('frLater'), command=self.later); self.laterButton.pack(side='right')
        self.fig = Figure(figsize=(12, 4.6)); self.axes = self.fig.subplots(1, 3)
        self.canvas = FigureCanvasTkAgg(self.fig, master=top); self.canvas.get_tk_widget().pack(fill='both', expand=True)
        self.skipped, self.key = set(), None
        self.show(self.next())

    def store(self):
        from . import frameRods
        return frameRods.Store(self.app.outDir())

    def order(self):
        recs = {k: r for k, r in self.store().records().items() if r.get('fit')}
        return sorted(recs, key=lambda k: (recs[k]['state'] != 'computed', not recs[k].get('unchecked'), k))

    def next(self):
        w = [k for k in self.order() if k not in self.skipped and k != self.key]
        return w[0] if w else None

    def show(self, key):
        from . import dicomrt, inventory
        app, t = self.app, self.app.t
        if key is None:
            self.top.destroy(); return
        self.key = key
        rec = self.store().get(key)
        self.count.config(text=t('frCount', n=len(self.store().byState('computed'))))
        self.laterButton.config(text=t('frLater' if rec['state'] == 'computed' else 'cfNext'))   # a decided one: on to the next
        app.config(cursor='watch'); self.top.config(cursor='watch'); self.top.update_idletasks()
        try:
            import pydicom
            row = app.rowOf(key)
            plan = inventory.planFor(row, app.inventoryDict())
            files = plan['rodSeries']['files'] if plan.get('rodSeries') else []
            if not files:
                raise ValueError(t('frNoSeries'))
            picks = [files[int(round(q * (len(files) - 1)))] for q in (0.2, 0.5, 0.8)]
            slices = [pydicom.dcmread(f) for f in picks]
            images = [dicomrt.pixels(s).astype(float) for s in slices]
        except Exception as e:  # noqa: BLE001  (moved or unreadable): say so and go on
            messagebox.showerror('BEDMAP', f'{key}: {e}', parent=self.top)
            self.skipped.add(key); self.show(self.next()); return
        finally:
            app.config(cursor='')
            if self.top.winfo_exists():
                self.top.config(cursor='')
        fit = rec['fit']
        self.title.config(text=f"{key}   [{t('frState_' + rec['state'])}]" + (f"  {t('frUnchecked')}" if rec.get('unchecked') else ''))
        self.info.config(text=t('frInfo', a=fit['angleFromDicomDeg'], p=fit['pitchDeg'], r=fit['rollDeg'], y=fit['yawDeg'],
                                rms=fit['rodRmsMm'], sep=fit['plateSeparationMm'], n=fit['nRods'], b=fit.get('bandMm', 0)))
        for ax, s, im, q in zip(self.axes, slices, images, (0.2, 0.5, 0.8)):
            ax.clear()
            hi = np.percentile(im, 99.5) or 1.0
            ax.imshow(np.clip(im / hi, 0, 1), cmap='gray', interpolation='nearest')
            ipp = np.array(s.ImagePositionPatient, float); iop = np.array(s.ImageOrientationPatient, float)
            r, c = iop[:3], iop[3:]; n = np.cross(r, c); ps = [float(v) for v in s.PixelSpacing]
            for rod in fit.get('rods', []):
                C, d = np.array(rod['centre'], float), np.array(rod['direction'], float)
                p = C + d * float(((ipp - C) @ n) / (d @ n))           # where the rod crosses the slice
                col, rw = float((p - ipp) @ r / ps[1]), float((p - ipp) @ c / ps[0])
                ax.plot(col, rw, 'o', ms=13, mfc='none', mec='#00e5ff', mew=1.4)
            ax.set_title(t('frSlice', z=float(ipp @ n)), fontsize=9)
            ax.set_xticks([]); ax.set_yticks([])
        self.fig.tight_layout(); self.canvas.draw_idle()

    def later(self):
        self.skipped.add(self.key)
        self.show(self.next())

    def decide(self, state):
        if not self.top.winfo_exists() or self.key is None:
            return
        self.store().put(self.key, state=state, decided=time.strftime('%Y-%m-%d %H:%M'), unchecked=False)
        self.skipped.add(self.key)
        self.app.showFrameState()
        self.show(self.next())
