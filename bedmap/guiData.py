# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""Tab 1 of the window, Data: the inventory, the plans, their head model, structures, image sources, sessions and
registrations."""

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
from .files import readJson
from .inventory import planId, suspect as suspectStatus
from .guiCommon import GP_PROFILE, SplitTree, TICK, attachZoomPan, copyable, fitScreen, grabWhenShown, isInside, openPath, uiFont
from .guiText import engineText
from .guiPanels import ConfirmWindow, FrameWindow


class DataTab:
    """Methods of App (bedmap.gui)."""

    # ---------------------------------------------------------------- 1 data
    def buildData(self):
        f = self.tabData
        top = ttk.Frame(f); top.pack(fill='x', padx=8, pady=6)
        self.folderWidgets, self.foldersLocked = [], None
        for r, (lab, key) in enumerate((('dataFolder', 'root'), ('outFolder', 'out'))):
            ttk.Label(top, text=self.t(lab)).grid(row=r, column=0, sticky='w')
            entry = ttk.Entry(top, textvariable=self.var(key), width=90); entry.grid(row=r, column=1, sticky='we', padx=4)
            button = ttk.Button(top, text=self.t('browse'), command=lambda k=key: self.pick(k)); button.grid(row=r, column=2)
            self.folderWidgets += [entry, button]
            ttk.Button(top, text=self.t('showFolder'), command=lambda k=key: self.showFolder(k)).grid(row=r, column=3, padx=(4, 0))
        top.columnconfigure(1, weight=1)
        bar = ttk.Frame(f); bar.pack(fill='x', padx=8)
        ttk.Button(bar, text=self.t('runInventory'), command=self.runInventory, style='Primary.TButton').pack(side='left')
        ttk.Button(bar, text=self.t('reloadInventory'), command=self.loadInventory).pack(side='left', padx=4)
        ttk.Button(bar, text=self.t('selTreated'), command=lambda: self.selectPlans('treated')).pack(side='left', padx=4)
        ttk.Button(bar, text=self.t('selAll'), command=lambda: self.selectPlans('all')).pack(side='left')
        ttk.Button(bar, text=self.t('selNone'), command=lambda: self.selectPlans('none')).pack(side='left', padx=4)
        ttk.Button(bar, text=self.t('sessTree'), command=self.showSessionTree).pack(side='left', padx=4)
        self.btnFrames = ttk.Button(bar, text=self.t('frCheck', n=0), command=self.openFrames)    # shown when a plan needs it
        info = ttk.Frame(f); info.pack(fill='x', padx=8, pady=(4, 0))         # a row of its own: never cut by the buttons
        self.inventoryInfo = ttk.Label(info, text=''); self.inventoryInfo.pack(side='left')
        cols = ('tick', 'plan', 'archive', 'status', 'date', 'shots', 'beamOn', 'coll', 'mixed', 'skull', 'rtplan', 'rtdose', 'engine',
                'session', 'objects', 'mr', 'flags')
        heads = ('', 'colPlan', 'colArchive', 'colState', 'colDate', 'colShots', 'colBeamOn', 'colColl', 'colMixed', 'colSkull', 'colRtplan',
                 'colRtdose', 'colEngine', 'colSession', 'colObjects', 'colMr', 'colFlags')
        widths = (34, 150, 150, 150, 85, 45, 80, 75, 95, 180, 60, 60, 70, 90, 300, 190, 300)
        tv = SplitTree(f, cols, 2, selectmode='none')        # tick and plan stay on the left when the rest scrolls
        tv.tag_configure('notApproved', foreground=theme.WARNING)      # not approved, may be a draft: orange
        for c, h, w in zip(cols, heads, widths):
            tv.heading(c, text=self.t(h) if h else ''); tv.column(c, width=w, stretch=(c == 'flags'), anchor='center' if c == 'tick' else 'w')
        tv.heading('tick', text=TICK[False], command=lambda: self.selectPlans('none' if len(self.ticked) == len(tv.get_children()) else 'all'))
        tv.bind('<Button-1>', self.onPlanClick)
        tv.bind('<space>', lambda e: self.tickRows([tv.focus()], tv.focus() not in self.ticked) if tv.focus() else None)
        self.ticked, self.lastTick, self.skullOf, self.skullEditor = set(), None, {}, None
        ttk.Label(f, text=self.t('skullHint'), foreground=theme.SECONDARY).pack(side='bottom', anchor='w', padx=8)
        tv.pack(side='left', fill='both', expand=True, padx=(8, 0), pady=6)
        self.planTree = tv; copyable(self, tv)

    def onPlanClick(self, e):
        """A click ticks or unticks a plan; Shift+click gives every plan from the last clicked one the same state."""
        tv, w = self.planTree, e.widget                   # w: the half of the table that was clicked
        if w.identify_region(e.x, e.y) != 'cell':
            return None
        iid = w.identify_row(e.y)
        if not iid:
            return None
        try:
            col = w['columns'][int(w.identify_column(e.x)[1:]) - 1]
        except (ValueError, IndexError):
            col = None
        if col == 'skull':
            self.editSkull(iid); return 'break'
        if col == 'objects':
            self.editObjects(iid); return 'break'
        if col == 'mr':
            self.editSources(iid); return 'break'
        if col == 'session':
            self.editSession(iid); return 'break'
        state = iid not in self.ticked
        ids = list(tv.get_children())
        if e.state & 0x0001 and self.lastTick in ids:            # Shift
            a, b = sorted((ids.index(self.lastTick), ids.index(iid)))
            self.tickRows(ids[a:b + 1], state)
        else:
            self.tickRows([iid], state)
        self.lastTick = iid; tv.focus(iid)
        return 'break'

    def skullOptions(self, iid):
        r = self.rowOf(iid)
        out = {}
        if r.get('skullStructure') and r.get('rtstruct'):
            out['export'] = self.t('skullExport')
        if r.get('skull') and r['skull'] != 'none':
            out['ssi'] = r['skull']
        if len(out) == 2:                             # both: the program picks (planrun.planSkull 'auto'), or the user
            out = {'auto': self.t('skullAuto'), **out}
        return out

    def showSkull(self, iid):
        opts = self.skullOptions(iid)
        text = opts.get(self.skullOf.get(iid), self.t('skullNone'))
        self.planTree.set(iid, 'skull', text + ('  ▾' if len(opts) > 1 else ''))

    def editSkull(self, iid):
        """A drop-down over the plan's Skull cell: the exported *Skull or the SSI radii, where the plan has both."""
        tv = self.planTree
        opts = self.skullOptions(iid)
        if len(opts) < 2:
            return
        if self.skullEditor is not None:
            self.skullEditor.destroy()
        x, y, w, h = tv.bbox(iid, 'skull')
        var = tk.StringVar(value=opts[self.skullOf.get(iid, 'auto')])
        cb = ttk.Combobox(tv.treeOf('skull'), textvariable=var, values=list(opts.values()), state='readonly')
        cb.place(x=x, y=y, width=max(w, 260), height=h)
        self.skullEditor = cb

        def done(_=None):
            self.skullOf[iid] = next(k for k, v in opts.items() if v == var.get())
            self.showSkull(iid); cb.destroy(); self.skullEditor = None
        cb.bind('<<ComboboxSelected>>', done); cb.bind('<FocusOut>', lambda e: (cb.destroy(), setattr(self, 'skullEditor', None)))
        cb.bind('<Escape>', lambda e: (cb.destroy(), setattr(self, 'skullEditor', None)))
        cb.focus_set(); cb.event_generate('<Button-1>')

    def rowOf(self, iid):
        if getattr(self, 'rowsIndexed', None) is not self.inventoryRows:     # an index per inventory read (the first row of an id)
            self.rowIndex, self.rowsIndexed = {planId(r): r for r in reversed(self.inventoryRows)}, self.inventoryRows
        return self.rowIndex[iid]

    def showObjects(self, iid, roles=None):
        """The column: the plan's structures by role; roles: the structure roles file, when many rows are shown."""
        r = self.rowOf(iid)
        if 'structures' not in r:
            self.planTree.set(iid, 'objects', self.t('objectsOld')); return
        self.planTree.set(iid, 'objects', structures.summary(structures.resolved(iid, r['structures'], self.outDir(), roles)) + '  ✎')

    def editObjects(self, iid):
        """The plan's structures: role (target, organ at risk, skull, not defined, left out) and the name shown."""
        r = self.rowOf(iid)
        if 'structures' not in r:
            messagebox.showinfo('BEDMAP', self.t('objectsOld')); return
        items = structures.resolved(iid, r['structures'], self.outDir())
        win = tk.Toplevel(self); win.title(self.t('objectsTitle', p=iid))      # not modal: "Show" opens beside it
        ttk.Label(win, text=self.t('objectsSource'), foreground=theme.SECONDARY, wraplength=600).grid(row=0, column=0, columnspan=4, sticky='w',
                                                                                             padx=10, pady=(10, 4))
        from . import structColours
        slotOf = structColours.slotsOf(items)
        fineNow = {str(s).lower() for s in self.s.get('fineSlots') or []}
        for c, h in enumerate((self.t('objName'), self.t('objType'), self.t('objRole'), self.t('objLabel'), '', self.t('objTargetNo'),
                               self.t('objTissue'), self.t('objSlot'), self.t('objFine'))):
            ttk.Label(win, text=h, font=uiFont(9, 'bold')).grid(row=1, column=c, sticky='w', padx=10)
        shown = {k: self.t('role_' + k) for k in structures.ROLES}
        rows = []
        for i, it in enumerate(items):
            ttk.Label(win, text=it['key']).grid(row=i + 2, column=0, sticky='w', padx=10, pady=2)
            ttk.Label(win, text=it.get('type') or '-', foreground=theme.SECONDARY).grid(row=i + 2, column=1, sticky='w', padx=10)
            role = tk.StringVar(value=shown[it['role']])
            ttk.Combobox(win, textvariable=role, values=list(shown.values()), state='readonly', width=16).grid(row=i + 2, column=2, padx=10)
            label = tk.StringVar(value=it['shownName'])
            ttk.Entry(win, textvariable=label, width=24).grid(row=i + 2, column=3, padx=10)
            ttk.Button(win, text=self.t('objShow'), command=lambda k=it['key']: self.showStructure(iid, k)).grid(row=i + 2, column=4, padx=(0, 10))
            number = tk.StringVar(value=str(it.get('target') or ''))
            ttk.Spinbox(win, textvariable=number, from_=1, to=50, width=4).grid(row=i + 2, column=5, padx=(0, 10))
            tissue = tk.StringVar(value=it.get('tissue') or self.t('tissueByRole'))
            ttk.Combobox(win, textvariable=tissue, values=[self.t('tissueByRole')] + sorted(self.s.get('tissues') or {}),
                         state='readonly', width=16).grid(row=i + 2, column=6, padx=(0, 10))
            slot = slotOf[i]
            sl = tk.Frame(win); sl.grid(row=i + 2, column=7, sticky='w', padx=(0, 10))
            tk.Label(sl, width=2, background=self.slotColour(slot) if slot else win.cget('background')).pack(side='left', padx=(0, 4))
            ttk.Label(sl, text=slot or '-').pack(side='left')
            fine = tk.BooleanVar(value=bool(slot) and slot in fineNow)
            fb = ttk.Checkbutton(win, variable=fine); fb.grid(row=i + 2, column=8, padx=(0, 10))
            if not (slot or '').startswith(('tgt', 'oar')):
                fb.state(['disabled'])
            rows.append((it, role, label, number, tissue, fine, slot))
        n = len(items) + 2
        ttk.Label(win, text=self.t('objNote'), foreground=theme.SECONDARY, wraplength=560).grid(row=n, column=0, columnspan=4, sticky='w', padx=10, pady=6)
        ttk.Label(win, text=self.t('objTargetNote'), foreground=theme.SECONDARY, wraplength=260).grid(row=n, column=4, columnspan=2, sticky='nw', padx=(0, 10), pady=6)
        ttk.Label(win, text=self.t('objFineNote'), foreground=theme.SECONDARY, wraplength=300).grid(row=n, column=6, columnspan=3, sticky='nw', padx=(0, 10), pady=6)

        def save():
            allRoles = structures.loadRoles(self.outDir())
            back = {v: k for k, v in shown.items()}
            entries = {}
            fine = {str(s).lower() for s in self.s.get('fineSlots') or []}
            newSlots = structColours.slotsOf([dict(role=back[r_[1].get()], target=int(r_[3].get()) if r_[3].get().strip().isdigit()
                                                   and int(r_[3].get()) > 0 else None) for r_ in rows])
            for (it, role, label, number, tissue, fineVar, was), now in zip(rows, newSlots):
                if was and was in fine and not fineVar.get():     # unticked: that slot no more (in every plan)
                    fine.discard(was)
                if fineVar.get() and (now or '').startswith(('tgt', 'oar')):
                    fine.discard(was); fine.add(now)
            if sorted(fine) != sorted(self.s.get('fineSlots') or []):
                self.s['fineSlots'] = sorted(fine); self.saveSettings()
            for it, role, label, number, tissue, _, _ in rows:
                e = dict(role=back[role.get()], label=label.get().strip() or it['name'])
                if tissue.get() != self.t('tissueByRole'):
                    e['tissue'] = tissue.get()
                num = number.get().strip()
                if e['role'] == 'target' and num.isdigit() and int(num) > 0:
                    e['target'] = int(num)
                entries[it['key']] = e
            allRoles[iid] = entries
            structures.saveRoles(self.outDir(), allRoles)
            self.showObjects(iid); win.destroy()

        def reset():
            allRoles = structures.loadRoles(self.outDir()); allRoles.pop(iid, None)
            structures.saveRoles(self.outDir(), allRoles); self.showObjects(iid); win.destroy()
        add = ttk.Frame(win); add.grid(row=n + 1, column=0, columnspan=4, sticky='w', padx=10, pady=(10, 0))
        ttk.Label(add, text=self.t('extraAdd')).pack(side='left', padx=(0, 6))
        ttk.Button(add, text=self.t('extraDraw'), command=lambda: (win.destroy(), self.startDrawing(iid))).pack(side='left', padx=2)
        ttk.Button(add, text=self.t('extraLabels'), command=lambda: self.importLabels(iid, win)).pack(side='left', padx=2)
        ttk.Button(add, text=self.t('extraStl'), command=lambda: self.importStl(iid, win)).pack(side='left', padx=2)
        bar = ttk.Frame(win); bar.grid(row=n + 2, column=0, columnspan=6, sticky='e', padx=10, pady=10)
        ttk.Button(bar, text=self.t('objDefaults'), command=reset).pack(side='left', padx=4)
        ttk.Button(bar, text=self.t('close'), command=win.destroy).pack(side='left', padx=4)
        ttk.Button(bar, text=self.t('objSave'), command=save).pack(side='left')

    # ------------------------------------------------ structures added after the plan (extra.py)
    def seriesChoices(self, iid):
        """[(shown text, series key)]: the planning images, then the follow-up series with a confirmed registration."""
        out = [(self.t('extraPlanning'), 'planning')]
        for rid, rec in sorted(self.coregStore().confirmed(iid).items(), key=lambda x: x[1].get('decided', '')):
            out.append((self.sourceLabel(rec), rid))
        return out

    def extraDone(self, iid, names, parent=None):
        """Puts newly saved extra structures into the plan's runs (in the background) and shows the list again."""
        from . import extra
        out, store, lines, box = self.outDir(), self.coregStore(), [], {}

        def work():
            try:
                box['missing'] = extra.addAll(out, iid, names, store, log=lines.append)
            except Exception as e:  # noqa: BLE001
                box['error'] = str(e)
        th = threading.Thread(target=work, daemon=True); th.start()
        self.config(cursor='watch')

        def wait():
            if th.is_alive():
                self.after(300, wait); return
            self.config(cursor='')
            for line in lines:
                self.log(line)
            if 'error' in box:
                messagebox.showerror('BEDMAP', box['error'])
            elif box.get('missing'):
                messagebox.showwarning('BEDMAP', self.t('extraNoFrame', n=', '.join(box['missing'])))
            self.planCache = {k: v for k, v in getattr(self, 'planCache', {}).items() if k != iid}
            self.showObjects(iid)
            if getattr(self, 'slicePlan', None) == iid:          # shown at once on the Slices tab
                self.sliceMaskCache = {}; self.fillStructMenu(); self.drawSlice()
            if parent is not None and parent.winfo_exists():
                parent.destroy(); self.editObjects(iid)
        wait()

    def extraOptions(self, win, iid, row0):
        """Series and role pickers of the import dialogs: (series var, role var, {shown: series}, {shown: role})."""
        choices = self.seriesChoices(iid)
        ttk.Label(win, text=self.t('extraSeries')).grid(row=row0, column=0, sticky='w', padx=10, pady=2)
        sv = tk.StringVar(value=choices[0][0])
        ttk.Combobox(win, textvariable=sv, values=[c[0] for c in choices], state='readonly', width=46).grid(row=row0, column=1, sticky='w', padx=6)
        ttk.Label(win, text=self.t('objRole')).grid(row=row0 + 1, column=0, sticky='w', padx=10, pady=2)
        shown = {k: self.t('role_' + k) for k in ('oar', 'target', 'other')}
        rv = tk.StringVar(value=shown['oar'])
        ttk.Combobox(win, textvariable=rv, values=list(shown.values()), state='readonly', width=20).grid(row=row0 + 1, column=1, sticky='w', padx=6)
        return sv, rv, dict(choices), {v: k for k, v in shown.items()}

    def importLabels(self, iid, parent=None):
        from . import extra
        path = filedialog.askopenfilename(title=self.t('extraLabelsTitle'),
                                          filetypes=[(self.t('extraLabelFiles'), '*.mgz *.mgh *.nii *.gz'), ('*', '*')])
        if not path:
            return
        try:
            labels = extra.labelsIn(path)
        except Exception as e:  # noqa: BLE001
            messagebox.showerror('BEDMAP', f'{os.path.basename(path)}: {e}'); return
        win = tk.Toplevel(self); win.title(self.t('extraLabelsTitle')); win.transient(self)
        ttk.Label(win, text=self.t('extraLabelsNote'), foreground=theme.SECONDARY, wraplength=560, justify='left').grid(
            row=0, column=0, columnspan=2, sticky='w', padx=10, pady=(10, 4))
        lb = tk.Listbox(win, selectmode='extended', width=60, height=16, exportselection=False)
        for lab, name, n in labels:
            lb.insert('end', f'{lab:5d}  {name}  ({n} voxels)')
        lb.grid(row=1, column=0, columnspan=2, sticky='nsew', padx=10)
        sv, rv, smap, rmap = self.extraOptions(win, iid, 2)

        def ok():
            pick = [labels[i][0] for i in lb.curselection()]
            if not pick:
                messagebox.showinfo('BEDMAP', self.t('extraPickLabels'), parent=win); return
            names = extra.importLabels(self.outDir(), iid, path, pick, series=smap[sv.get()], role=rmap[rv.get()])
            win.destroy(); self.extraDone(iid, names, parent)
        b = ttk.Frame(win); b.grid(row=4, column=0, columnspan=2, sticky='e', padx=10, pady=10)
        ttk.Button(b, text=self.t('close'), command=win.destroy).pack(side='left', padx=4)
        ttk.Button(b, text=self.t('extraImport'), command=ok).pack(side='left')
        grabWhenShown(win)

    def importStl(self, iid, parent=None):
        from . import extra
        paths = filedialog.askopenfilenames(title=self.t('extraStlTitle'), filetypes=[('STL', '*.stl'), ('*', '*')])
        if not paths:
            return
        win = tk.Toplevel(self); win.title(self.t('extraStlTitle')); win.transient(self)
        ttk.Label(win, text=self.t('extraStlNote', n=len(paths)), foreground=theme.SECONDARY, wraplength=560, justify='left').grid(
            row=0, column=0, columnspan=2, sticky='w', padx=10, pady=(10, 4))
        fr = tk.StringVar(value='lps')
        f = ttk.Frame(win); f.grid(row=1, column=0, columnspan=2, sticky='w', padx=10)
        ttk.Radiobutton(f, text=self.t('extraLps'), value='lps', variable=fr).pack(side='left')
        ttk.Radiobutton(f, text=self.t('extraRas'), value='ras', variable=fr).pack(side='left', padx=10)
        sv, rv, smap, rmap = self.extraOptions(win, iid, 2)

        def ok():
            names, bad = [], []
            for p in paths:
                try:
                    names.append(extra.importStl(self.outDir(), iid, p, frame=fr.get(), series=smap[sv.get()], role=rmap[rv.get()]))
                except Exception as e:  # noqa: BLE001
                    bad.append(f'{os.path.basename(p)}: {e}')
            if bad:
                messagebox.showwarning('BEDMAP', '\n'.join(bad), parent=win)
            win.destroy()
            if names:
                self.extraDone(iid, names, parent)
        b = ttk.Frame(win); b.grid(row=4, column=0, columnspan=2, sticky='e', padx=10, pady=10)
        ttk.Button(b, text=self.t('close'), command=win.destroy).pack(side='left', padx=4)
        ttk.Button(b, text=self.t('extraImport'), command=ok).pack(side='left')
        grabWhenShown(win)

    # ------------------------------------------------ other MR series of the patient: registration and confirmation
    def inventoryDict(self):
        """The loaded inventory as inventory.load gives it: a plan without an archive needs its image series (the MR to draw
        on) and the output folder (its frame from the indicator rods)."""
        return dict(plans=self.inventoryRows, root=getattr(self, 'inventoryRoot', ''), series=getattr(self, 'inventorySeries', []),
                    outDir=self.outDir())

    def coregStore(self):
        from . import coreg
        return coreg.Store(self.outDir())

    def showSources(self, iid, selected=None, records=None):
        """The column: series chosen for the plan and the state of their registrations (✓ confirmed, ? to confirm);
        selected, records: the registration store's, when many rows are shown."""
        if 'stackSlices' not in self.rowOf(iid):
            self.planTree.set(iid, 'mr', self.t('objectsOld')); return
        from . import coreg
        st = self.coregStore(); sel = (st.selected() if selected is None else selected).get(iid, [])
        records = st.records() if records is None and sel else records
        recs = [records.get(coreg.recordId(iid, k)) or {} for k in sel]
        n = {x: sum(r.get('state') == x for r in recs) for x in coreg.STATES}
        cands = coreg.candidates(self.inventoryDict(), self.rowOf(iid))
        if sel:
            text = self.t('mrCell', n=len(sel), ok=n['confirmed'], ask=n['computed'], wait=n['queued'] + n['computing'],
                          bad=n['failed'] + n['rejected'])
        else:
            text = self.t('mrNone', c=len(cands)) if cands else '-'
        self.planTree.set(iid, 'mr', text + ('  ✎' if cands or sel else ''))

    def editSources(self, iid):
        """The patient's other image series (follow-up MR, other sessions' images): which to register to this plan."""
        from . import coreg
        if 'stackSlices' not in self.rowOf(iid):
            messagebox.showinfo('BEDMAP', self.t('objectsOld')); return
        cands = coreg.candidates(self.inventoryDict(), self.rowOf(iid))
        if not cands:
            messagebox.showinfo('BEDMAP', self.t('mrNoCands')); return
        st = self.coregStore(); sel = set(st.selected().get(iid, []))
        win = tk.Toplevel(self); win.title(self.t('mrTitle', p=iid)); win.transient(self)
        ttk.Label(win, text=self.t('mrIntro'), foreground=theme.SECONDARY, wraplength=760, justify='left').grid(
            row=0, column=0, columnspan=7, sticky='w', padx=10, pady=(10, 4))
        if not coreg.sitkAvailable():
            ttk.Label(win, text=self.t('mrNoSitk'), foreground=theme.DANGER, wraplength=760, justify='left').grid(
                row=1, column=0, columnspan=7, sticky='w', padx=10, pady=(0, 4))
        for c, h in enumerate(('', self.t('mrDate'), self.t('mrDesc'), self.t('mrSlices'), self.t('mrKind'), self.t('mrState'), '')):
            ttk.Label(win, text=h, font=uiFont(9, 'bold')).grid(row=2, column=c, sticky='w', padx=6)
        vars_ = []
        for i, c in enumerate(cands):
            rec = st.get(coreg.recordId(iid, c['key'])) or {}
            v = tk.BooleanVar(value=c['key'] in sel)
            ttk.Checkbutton(win, variable=v).grid(row=i + 3, column=0, padx=(10, 2))
            ttk.Label(win, text=(c['date'] or '-') + ('' if c['after'] else '  ' + self.t('mrBefore'))).grid(row=i + 3, column=1, sticky='w', padx=6)
            ttk.Label(win, text=(self.t('mrFollowTag', m=c['followUp'] or '') + '  ' if c.get('followUp') is not None else '')
                      + (c['description'] or '-')).grid(row=i + 3, column=2, sticky='w', padx=6)
            ttk.Label(win, text=c['n']).grid(row=i + 3, column=3, sticky='e', padx=6)
            ttk.Label(win, text=self.t('mrKind_' + c['kind'])).grid(row=i + 3, column=4, sticky='w', padx=6)
            state = rec.get('state')
            ttk.Label(win, text=self.t('mrState_' + state) if state else '-',
                      foreground=theme.DANGER if state in ('failed', 'rejected') else theme.SECONDARY).grid(row=i + 3, column=5, sticky='w', padx=6)
            if state in ('computed', 'confirmed', 'rejected'):
                ttk.Button(win, text=self.t('objShow'), command=lambda k=c['key']: self.openConfirm(coreg.recordId(iid, k))).grid(
                    row=i + 3, column=6, padx=(0, 10))
            elif state == 'failed':
                ttk.Label(win, text=(rec.get('error') or '')[:90], foreground=theme.DANGER).grid(row=i + 3, column=6, sticky='w', padx=(0, 10))
            vars_.append((c['key'], v))

        def save(now=False):
            st.select(iid, [k for k, v in vars_ if v.get()])
            self.showSources(iid); win.destroy()
            if now:
                self.coregStart([iid])
        bar = ttk.Frame(win); bar.grid(row=len(cands) + 3, column=0, columnspan=7, sticky='e', padx=10, pady=10)
        ttk.Button(bar, text=self.t('close'), command=win.destroy).pack(side='left', padx=4)
        ttk.Button(bar, text=self.t('objSave'), command=save).pack(side='left', padx=4)
        ttk.Button(bar, text=self.t('mrSaveRun'), command=lambda: save(True)).pack(side='left')

    def showSession(self, iid, places=None):
        """The column: the plan's place in the patient's sessions (t, s, f); '-' when it is not in a sum; places: the
        session places file, when many rows are shown."""
        from . import sessions
        p = sessions.placeOf(self.rowOf(iid), sessions.loadPlaces(self.outDir()) if places is None else places)
        self.planTree.set(iid, 'session', (f"t{p['t']} s{p['s']} f{p['f']}" if p['include'] else '-') + '  ✎')

    def editSession(self, iid):
        """Place a plan among the patient's sessions: treatment t, stage s (volume-staged), fraction f; or leave it out."""
        from . import sessions
        p = sessions.placeOf(self.rowOf(iid), sessions.loadPlaces(self.outDir()))
        win = tk.Toplevel(self); win.title(self.t('sessTitle', p=iid)); win.transient(self); grabWhenShown(win)
        ttk.Label(win, text=self.t('sessIntro'), foreground=theme.SECONDARY, wraplength=520, justify='left').grid(
            row=0, column=0, columnspan=4, sticky='w', padx=10, pady=(10, 6))
        vals = {}
        for c, k in enumerate(('t', 's', 'f')):
            ttk.Label(win, text=self.t('sess_' + k)).grid(row=1, column=c, sticky='w', padx=10)
            vals[k] = tk.IntVar(value=p[k])
            ttk.Spinbox(win, from_=1, to=99, textvariable=vals[k], width=6).grid(row=2, column=c, sticky='w', padx=10)
        inc = tk.BooleanVar(value=p['include'])
        ttk.Checkbutton(win, text=self.t('sessInclude'), variable=inc).grid(row=3, column=0, columnspan=4, sticky='w', padx=10, pady=8)
        if not p['named']:
            ttk.Label(win, text=self.t('sessUnnamed'), foreground=theme.DANGER, wraplength=520, justify='left').grid(
                row=4, column=0, columnspan=4, sticky='w', padx=10)

        def save(back=False):
            try:
                place = None if back else dict(t=max(1, vals['t'].get()), s=max(1, vals['s'].get()), f=max(1, vals['f'].get()),
                                               include=inc.get())
            except tk.TclError:
                messagebox.showerror('BEDMAP', self.t('badNumber', f='t / s / f'), parent=win); return
            sessions.savePlace(self.outDir(), iid, place)
            r = self.rowOf(iid)
            for other in self.inventoryRows:
                if other['pseudonym'] == r['pseudonym']:
                    self.showSession(planId(other))
            win.destroy()
        bar = ttk.Frame(win); bar.grid(row=5, column=0, columnspan=4, sticky='e', padx=10, pady=10)
        ttk.Button(bar, text=self.t('sessBack'), command=lambda: save(True)).pack(side='left', padx=4)
        ttk.Button(bar, text=self.t('close'), command=win.destroy).pack(side='left', padx=4)
        ttk.Button(bar, text=self.t('objSave'), command=save).pack(side='left')

    def showSessionTree(self):
        """Every patient's plans as a tree: patient, treatment, stage, fraction, plan; with what each sum still needs."""
        from . import sessions
        if not self.inventoryRows:
            return
        inv = self.inventoryDict()
        tr = sessions.tree(inv, self.outDir())
        places = sessions.loadPlaces(self.outDir())
        win = tk.Toplevel(self); win.title(self.t('sessTree')); fitScreen(win, 900, 560)
        ttk.Label(win, text=self.t('sessTreeNote'), foreground=theme.SECONDARY, wraplength=860, justify='left').pack(anchor='w', padx=10, pady=(10, 4))
        box = ttk.Frame(win); box.pack(fill='both', expand=True, padx=10, pady=(0, 10))
        tv = ttk.Treeview(box, columns=('date', 'state'), show='tree headings')
        ys = ttk.Scrollbar(box, orient='vertical', command=tv.yview); xs = ttk.Scrollbar(box, orient='horizontal', command=tv.xview)
        tv.configure(yscrollcommand=ys.set, xscrollcommand=xs.set)
        tv.grid(row=0, column=0, sticky='nsew'); ys.grid(row=0, column=1, sticky='ns'); xs.grid(row=1, column=0, sticky='ew')
        box.rowconfigure(0, weight=1); box.columnconfigure(0, weight=1)
        tv.heading('#0', text=self.t('sessNode')); tv.heading('date', text=self.t('colDate')); tv.heading('state', text=self.t('sessState'))
        tv.column('#0', width=330); tv.column('date', width=100); tv.column('state', width=430)
        profiles = [x for x in self.current().get('profiles') or [] if x != GP_PROFILE]     # TPS values: no BED to sum
        index = sessions.runIndex(self.outDir())
        for pseud, ts in sorted(tr.items()):
            members = sessions.members(inv, self.outDir(), pseud)
            if len(members) >= 2:
                needs = []
                for prof in profiles:
                    st = sessions.status(inv, self.outDir(), pseud, prof, index)
                    if st['ready']:
                        needs.append(self.t('sessReady', p=prof))
                    else:
                        needs.append(self.t('sessWaiting', p=prof, r=len(st['runs']), c=len(st['registrations']), x=len(st['rejected']))
                                     + (self.t('sessNoStack', n=len(st['noStack'])) if st.get('noStack') else ''))
                state = '; '.join(needs)
            else:
                state = self.t('sessAlone')
            nS = sum(len(ss) for ss in ts.values()); nF = sum(len(fs) for ss in ts.values() for fs in ss.values())
            nP = sum(len(pids) for ss in ts.values() for fs in ss.values() for pids in fs.values())
            top = tv.insert('', 'end', text=f'{pseud}   (t {len(ts)} · s {nS} · f {nF} · plan {nP})', values=('', state), open=False)
            for t, ss in sorted(ts.items()):
                nt = tv.insert(top, 'end', text=f't{t}', open=True)
                for s_, fs in sorted(ss.items()):
                    ns = tv.insert(nt, 'end', text=f's{s_}', open=True)
                    for f_, pids in sorted(fs.items()):
                        nf = tv.insert(ns, 'end', text=f'f{f_}', open=True)
                        for pid in pids:
                            r = self.rowOf(pid)
                            inc = sessions.placeOf(r, places)['include']
                            tv.insert(nf, 'end', iid='plan|' + pid, text=pid, values=(r.get('treatmentDate', ''), '' if inc else self.t('sessOut')))
        tv.bind('<Double-1>', lambda e: (tv.focus().startswith('plan|') and (win.destroy(), self.editSession(tv.focus()[5:]))))
        copyable(self, tv)

        def sumNow():
            if not profiles:
                messagebox.showinfo('BEDMAP', self.t('noProfile'), parent=win); return
            groups = sessions.patients(inv, self.outDir())
            sessions.requestRegistrations(inv, self.outDir(), set(groups))
            self.coregStart([sessions.planId(m[0][0]) for m in groups.values()])
            self.pendingSums = dict(getattr(self, 'pendingSums', {}), **{p: list(profiles) for p in groups})
            win.destroy(); self.trySums()
        bar = ttk.Frame(win); bar.pack(fill='x', padx=10, pady=(0, 10))
        ttk.Button(bar, text=self.t('close'), command=win.destroy).pack(side='right')
        ttk.Button(bar, text=self.t('sessSumNow'), command=sumNow).pack(side='right', padx=6)

    def sessionPatients(self, plans):
        """Patients of the ticked plans that have two or more plans placed in sessions."""
        from . import sessions
        inv = self.inventoryDict()
        want = {self.rowOf(i)['pseudonym'] for i in plans}
        return {p: m for p, m in sessions.patients(inv, self.outDir()).items() if p in want}

    def trySums(self):
        """Start the session sums whose plans are run and whose registrations are confirmed, at once: in their own
        process beside a plan run that is still going."""
        from . import sessions
        pending = getattr(self, 'pendingSums', {})
        for p in [p for p, profs in pending.items() if not profs]:
            pending.pop(p)
        if not pending or self.sumRunner.running():
            return
        inv = self.inventoryDict()
        index = sessions.runIndex(self.outDir())
        ready = [p for p, profs in pending.items() if all(sessions.status(inv, self.outDir(), p, x, index)['ready'] for x in profs)]
        if not ready:
            return
        profs = sorted({x for p in ready for x in pending[p]})
        for p in ready:
            pending.pop(p)
        args = ['sessions', '--out', self.outDir(), '--patients'] + ready + ['--profile'] + profs + ['--reportLanguage', self.s.get('language', 'en')]
        self.log(f"\n=== {self.t('sessRun', n=len(ready))}  {time.strftime('%Y-%m-%d %H:%M:%S')}\n$ python bedmap.py {' '.join(args)}\n")
        with open(os.path.join(self.outDir(), 'gui_runs.log'), 'a', encoding='utf-8') as fh:
            fh.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {self.t('sessRun', n=len(ready))}: {' '.join(args)}\n")
        self.sumRunner.start(args, lambda code: (self.refreshResults(), self.trySums()))

    def coregStart(self, planIds=None):
        """Queue the chosen series of the plans that have no registration yet and compute them in the background; the
        confirmation window opens as soon as one is ready."""
        from . import coreg
        st = self.coregStore()
        worker = getattr(self, 'coregWorker', None)
        if worker is None or worker.store.dir != st.dir:
            if worker is not None and worker.busy():
                worker.stopping = True
            self.coregEvents = getattr(self, 'coregEvents', None) or queue.Queue()
            worker = self.coregWorker = coreg.Worker(self.outDir(), self.inventoryDict(), lambda rid, rec: self.coregEvents.put((rid, rec)),
                                                     threads=max(1, (os.cpu_count() or 2) // 2))
        if not worker.busy():                            # a run stopped while computing: back into the queue
            for rid in st.byState('computing'):
                st.put(rid, state='queued')
        worker.inv = self.inventoryDict()
        st.queue(planIds)
        if st.byState('queued'):
            worker.start()
        self.showCoregState()

    def showCoregState(self):
        if not hasattr(self, 'btnConfirm'):
            return
        st = self.coregStore()
        ask, wait = len(st.byState('computed')), len(st.byState('queued', 'computing'))
        if not ask:
            self.inputTold = False
        self.btnConfirm.config(text=self.t('mrPending', n=ask) + (self.t('mrWorking', n=wait) if wait else ''))
        self.btnConfirm.state(['!disabled'] if ask else ['disabled'])

    def coregPoll(self):
        events = getattr(self, 'coregEvents', None)
        changed = False
        while events is not None:
            try:
                rid, rec = events.get_nowait()
            except queue.Empty:
                break
            changed = True
            if rec.get('plan') in self.planTree.get_children():
                self.showSources(rec['plan'])
            if rec.get('state') == 'computed':
                self.notify('registration', self.t('notifyReg'))
            if rec.get('state') == 'computed' and self.var('autoConfirm', tk.BooleanVar).get():
                self.confirmUnchecked()
            elif rec.get('state') == 'computed':
                if not getattr(self, 'inputTold', False):    # once, until the queue is empty again
                    self.inputTold = True
                    self.notify('input', self.t('notifyInput', n=len(self.coregStore().byState('computed'))))
                win = getattr(self, 'confirmWin', None)
                if win is None or not win.top.winfo_exists():
                    self.openConfirm()
                else:
                    win.showCount()
            elif rec.get('state') == 'failed':
                self.log(self.t('mrFailedLog', p=rec.get('plan'), e=rec.get('error')) + '\n')
        worker = getattr(self, 'coregWorker', None)
        if worker is not None and not worker.busy() and not worker.stopping and time.time() - getattr(self, 'coregLook', 0) > 3:
            self.coregLook = time.time()
            if worker.store.byState('queued'):          # queued while the worker was finishing its last one
                worker.start()
        if changed:
            self.showCoregState()

    def toggleAutoConfirm(self):
        """Ticked: every registration waiting now and every one computed later is confirmed without a look (marked
        unchecked, for 'Check registrations').  Asks first."""
        v = self.var('autoConfirm', tk.BooleanVar)
        if v.get():
            if not messagebox.askyesno('BEDMAP', self.t('autoConfirmAsk'), icon='warning'):
                v.set(False); return
            self.confirmUnchecked()
        self.saveSettings()

    def confirmUnchecked(self):
        st = self.coregStore()
        done = st.confirmAll()
        if done:
            self.log(self.t('autoConfirmLog', n=len(done)) + '\n')
            for rid in done:
                plan = st.get(rid).get('plan')
                if plan in self.planTree.get_children():
                    self.showSources(plan)
            self.showCoregState(); self.trySums()

    def openReview(self):
        """The confirmation window over the registrations already decided: unchecked ones first."""
        st = self.coregStore()
        if not st.byState('confirmed', 'rejected'):
            messagebox.showinfo('BEDMAP', self.t('cfNoneDecided')); return
        win = getattr(self, 'reviewWin', None)
        if win is not None and win.top.winfo_exists():
            win.top.lift(); return
        self.reviewWin = ConfirmWindow(self, review=True)

    def frameText(self, row):
        """The state of a plan's indicator-rod frame (plans without an archive whose shots do not fix the rotation)."""
        from . import frameRods
        rec = frameRods.Store(self.outDir()).get(planId(row)) or {}
        return self.t('frState_' + rec.get('state', 'none')) + (' ' + self.t('frUnchecked') if rec.get('unchecked') else '')

    def showFrameState(self):
        """The Check frames button (with the number waiting) and the frame state in the flags of the plans that need one."""
        from . import frameRods
        need = [r for r in getattr(self, 'inventoryRows', []) if r.get('needsRods')]
        if not need:
            self.btnFrames.pack_forget(); return
        self.btnFrames.config(text=self.t('frCheck', n=len(frameRods.Store(self.outDir()).byState('computed'))))
        self.btnFrames.pack(side='left', padx=4)
        shown = set(self.planTree.get_children())
        for r in need:
            iid = planId(r)
            if iid in shown:
                rest = [x for x in (r.get('flags') or '').split(' | ') if x and not x.startswith('frame: the indicator rods')]
                self.planTree.set(iid, 'flags', ' | '.join([self.frameText(r)] + [self.flagText(x) for x in rest]))

    def openFrames(self):
        """The window over the indicator-rod frames: those waiting for a look first."""
        from . import frameRods
        if not any(r.get('fit') for r in frameRods.Store(self.outDir()).records().values()):
            messagebox.showinfo('BEDMAP', self.t('frNone')); return
        win = getattr(self, 'frameWin', None)
        if win is not None and win.top.winfo_exists():
            win.top.lift(); return
        self.frameWin = FrameWindow(self)

    def openConfirm(self, rid=None):
        """The confirmation window: the registration waiting longest, or `rid`."""
        win = getattr(self, 'confirmWin', None)
        if win is not None and win.top.winfo_exists():
            if rid:
                win.show(rid)
            win.top.lift(); return
        self.confirmWin = ConfirmWindow(self, rid)

    def planContext(self, iid):
        """The plan of an inventory row with its frame transform, structure masks and default image stack (cached)."""
        cache = getattr(self, 'planCache', {})
        if iid not in cache:
            from . import dicomrt, imaging, inventory, lgp
            r = self.rowOf(iid)
            plan = inventory.planFor(r, self.inventoryDict())
            L2D = lgp.leksellToDicom(plan) if plan['registrations'] else None
            cache[iid] = dict(plan=plan, L2D=L2D, image=imaging.ArchiveImage(plan) if plan['registrations'] else None,
                              rtss=dicomrt.structureMasks(r['rtstruct'], skipStar=False) if r.get('rtstruct') else {},
                              lgp=dicomrt.archiveMasks(plan))
            from . import extra
            cache[iid]['extra'] = extra.masks(self.outDir(), iid, L2D, self.coregStore())
            self.planCache = cache
        return cache[iid]

    def showStructure(self, iid, key):
        """A window with the plan's image on the slice where the structure is largest, its contour and the others there."""
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        from matplotlib.figure import Figure
        from . import imaging
        self.config(cursor='watch'); self.update_idletasks()
        if key.startswith('extra:'):                     # drawn or imported: on the Slices tab, ticked there
            self.config(cursor='')
            self.structShown.setdefault((iid, key), tk.BooleanVar(value=False)).set(True)
            messagebox.showinfo('BEDMAP', self.t('extraOnSlices')); return
        try:
            c = self.planContext(iid)
            if c['image'] is None:
                messagebox.showinfo('BEDMAP', self.t('noImages')); return
            view = imaging.structureView(c['plan'], c['image'], key, c['rtss'], c['lgp'], c['L2D'])
        except (OSError, KeyError, ValueError) as e:
            messagebox.showinfo('BEDMAP', self.t('mrMissing', e=e)); return
        finally:
            self.config(cursor='')
        win = tk.Toplevel(self); win.title(f'{iid}  {key}')
        fig = Figure(figsize=(6.5, 6.5)); ax = fig.add_subplot(111)
        ax.imshow(view['image'], cmap='gray', extent=view['extent'], vmin=view['window'][0], vmax=view['window'][1],
                  interpolation='bilinear')
        slots = self.planSlots(iid)                       # the colours of the Slices tab: by slot
        for j, (k, polys) in enumerate(sorted(view['contours'].items(), key=lambda x: x[0] != key)):
            for n, v in enumerate(polys):
                xy = np.vstack([v, v[:1]])
                ax.plot(xy[:, 0], xy[:, 1], color=self.slotColour(slots.get(k)), lw=2.4 if k == key else 1,
                        label=k if n == 0 else None)
        ax.legend(fontsize=8, loc='upper right'); ax.set_xlabel('mm'); ax.set_ylabel('mm')
        ax.set_title(f'{key}: {view["note"]}', fontsize=9)
        (x0, y0), (x1, y1) = view['focus']                     # opened on the structure; zoom out with the toolbar
        ax.set_xlim(x0, x1); ax.set_ylim(y1, y0); ax.set_aspect('equal')
        fig.tight_layout()
        from matplotlib.backends.backend_tkagg import NavigationToolbar2Tk
        canvas = FigureCanvasTkAgg(fig, master=win)
        NavigationToolbar2Tk(canvas, win).update()
        home = (ax.get_xlim(), ax.get_ylim())
        ttk.Button(win, text=self.t('viewReset'), command=lambda: (ax.set_xlim(home[0]), ax.set_ylim(home[1]), canvas.draw_idle())).pack(anchor='w', padx=6)
        attachZoomPan(canvas, lambda: ax)
        canvas.get_tk_widget().pack(fill='both', expand=True)
        win.lift(); win.focus_force()

    def tickRows(self, iids, state):
        for i in iids:
            (self.ticked.add if state else self.ticked.discard)(i)
            self.planTree.set(i, 'tick', TICK[state])
        self.showTickCount()

    def showTickCount(self):
        ids = self.planTree.get_children()
        self.planTree.heading('tick', text=TICK[bool(ids) and len(self.ticked) == len(ids)])
        root = getattr(self, 'inventoryRoot', '')                    # the folder's name: the whole path is cut in a narrow window
        self.inventoryInfo.config(text=self.t('inventoryInfo', n=len(ids), k=len(self.ticked), root=os.path.basename(os.path.normpath(root)) if root else ''))

    def pickScript(self):
        p = filedialog.askopenfilename(filetypes=[(self.t('notifyScripts'), '*.py *.bat *.cmd *.sh *.command'), ('*', '*')])
        if p:
            self.var('notifyScript').set(p)

    def notify(self, event, message):
        from . import notify
        c = self.current()
        notify.send(c.get('notifyMode', 'off'), event, message, c.get('ntfyTopic', ''), c.get('notifyScript', ''))

    def testNotify(self):
        from . import notify
        c = self.current()
        if not (c.get('ntfyTopic', '').strip() or c.get('notifyScript', '').strip()):
            messagebox.showinfo('BEDMAP', self.t('notifyNone')); return
        notify.send('verbose', 'test', self.t('notifyTestText'), c.get('ntfyTopic', ''), c.get('notifyScript', ''))
        messagebox.showinfo('BEDMAP', self.t('notifySent'))

    def notifyIfIdle(self):
        """'done' once nothing runs and nothing waits: plans, sums, registrations being computed."""
        busy = self.runner.running() or self.sumRunner.running() or bool(getattr(self, 'pendingSums', {}))
        try:
            busy = busy or bool(self.coregStore().byState('queued', 'computing'))
        except (OSError, ValueError) as e:                # the store unreadable: not "nothing waits", so no "done"
            print(f'registrations not read: {e}', file=sys.stderr)
            busy = True
        if not busy:
            self.notify('done', self.t('notifyDone'))

    def showFolder(self, key):
        """The folder of a setting in the system's file browser (Explorer, Finder, the Linux file manager)."""
        p = self.var(key).get().strip()
        if p and os.path.isdir(p):
            openPath(p)
        else:
            messagebox.showinfo('BEDMAP', self.t('folderMissing', p=p or '-'))

    def showBedrock(self):
        """Green with the file when BEDROCK is found (from the field, BEDROCK_HOME or next to BEDMAP), orange when a
        folder is given but BEDROCK comes from elsewhere, red with the places looked in when not found."""
        label = getattr(self, 'bedrockState', None)
        if label is None or not label.winfo_exists():
            return
        from . import bed
        given = self.var('bedrockPath').get().strip()
        try:
            module, path = bed.findBedrock(given or None)
        except Exception as e:  # noqa: BLE001  (a bedrockVoxel.py that does not import: say so, keep the window)
            label.configure(text='\u25cf ' + self.t('bedrockBroken', p=given or 'BEDROCK_HOME / BEDMAP', e=e), foreground=theme.DANGER)
            return
        inGiven = not given or isInside(given, os.path.dirname(path or ''))
        if module is not None and inGiven:
            label.configure(text='\u25cf ' + self.t('bedrockFound', p=os.path.normpath(path)), foreground=theme.SUCCESS)
        elif module is not None:
            label.configure(text='\u25cf ' + self.t('bedrockElsewhere', p=os.path.normpath(path)), foreground=theme.WARNING)
        else:
            looked = [os.path.normpath(c) for c in bed.bedrockCandidates(self.var('bedrockPath').get().strip() or None) if c]
            label.configure(text='\u25cf ' + self.t('bedrockMissing', p='; '.join(dict.fromkeys(looked))), foreground=theme.DANGER)

    def pick(self, key):
        d = filedialog.askdirectory(initialdir=self.var(key).get() or os.path.expanduser('~'))
        if d:
            self.var(key).set(d)

    def inventoryPath(self):
        return os.path.join(self.outDir(), 'inventory', 'inventory.json')

    def runInventory(self):
        root = self.var('root').get()
        if not os.path.isdir(root):
            messagebox.showerror('BEDMAP', self.t('noDataFolder', p=root)); return
        os.makedirs(self.outDir(), exist_ok=True)
        if self.startTool(['inventory', root, '--out', self.outDir()], self.t('inventory'), lambda code: self.loadInventory(), show=False):
            self.inventoryInfo.config(text=self.t('inventoryRunning'))

    def loadInventory(self, quiet=False):
        p = self.inventoryPath()
        self.planTree.delete(*self.planTree.get_children())
        if not os.path.exists(p):
            self.inventoryRows, self.inventoryRoot, self.inventorySeries, self.ticked = [], '', [], set()
            self.planCache, self.sliceMaskCache = {}, {}
            self.showTickCount()
            if not quiet:
                messagebox.showinfo('BEDMAP', self.t('inventoryMissing', p=p))
            self.inventoryInfo.config(text=self.t('noInventory')); return
        from . import inventory as invmod
        out = self.outDir()
        if not quiet and invmod.dataMissing(out) and out not in getattr(self, 'rootAsked', set()):
            self.rootAsked = getattr(self, 'rootAsked', set()) | {out}       # once per folder and session
            old = readJson(p, encoding='utf-8').get('root', '')
            if messagebox.askyesno('BEDMAP', self.t('dataElsewhere', p=old)):
                d = filedialog.askdirectory(title=self.t('dataElsewhereTitle'), initialdir=self.var('root').get() or os.path.expanduser('~'))
                if d:
                    invmod.setDataRoot(out, d)
        d = invmod.load(out)
        stamp = (p, os.path.getmtime(p))
        if stamp != getattr(self, 'inventoryStamp', None):  # a new inventory: plans parsed and masks made before may be stale
            self.planCache, self.sliceMaskCache, self.inventoryStamp = {}, {}, stamp
        self.inventoryRows = d['plans']
        for r in self.inventoryRows:
            status = r.get('planStatus')
            self.planTree.insert('', 'end', iid=planId(r), tags=('notApproved',) if suspectStatus(status) else (), values=(
                TICK[False], planId(r), r.get('archive') or os.path.basename(r.get('sectorsTable') or ''),
                self.statusText(status, r.get('planState')),
                r.get('treatmentDate', ''), r.get('nShots', ''),
                r.get('beamOnMin', ''), r.get('collimators', ''), f"{r.get('mixedShots', '')}/{r.get('blockedShots', '')}",
                '', self.t('yes') if r.get('rtplan') else '-',
                self.t('yes') if r.get('rtdose') else '-',
                engineText(r.get('doseEngine', ''), self.s.get('language', 'en')), '', '', '', self.flagText(r.get('flags', ''))))
        present = {planId(r) for r in self.inventoryRows}
        self.skullOf = {k: v for k, v in self.skullOf.items() if k in present}
        kept = set(getattr(self, 'ticked', set())) & present          # a reload or a language change keeps the choices
        self.inventoryRoot = d.get('root', ''); self.inventorySeries = d.get('series', []); self.ticked = set()
        from . import sessions
        st = self.coregStore()
        roles, selected, records, places = structures.loadRoles(out), st.selected(), st.records(), sessions.loadPlaces(out)
        for r in self.inventoryRows:                 # default head model: automatic where the plan has both, else the one
            iid = planId(r)
            opts = self.skullOptions(iid)
            if self.skullOf.get(iid) not in opts:
                self.skullOf[iid] = next(k for k in ('auto', 'export', 'ssi') if k in opts) if opts else 'ssi'
            self.showSkull(iid); self.showObjects(iid, roles); self.showSources(iid, selected, records); self.showSession(iid, places)
        if kept:
            self.tickRows(sorted(kept), True)
        else:
            self.selectPlans('treated')
        self.planTree.fitColumns([c for c in self.planTree['columns'] if c not in ('tick', 'flags')])
        self.showFrameState()

    def flagText(self, flags):
        """The flags of an inventory row (' | ' between them) in the window's language."""
        return ' | '.join(engineText(x, self.s.get('language', 'en')) for x in (flags or '').split(' | ') if x)

    def statusText(self, status, state):
        if not status:
            return self.t('stUnknown', s=state)
        if status == 'Exported':
            return self.t('stExported')
        rt = self.t('stRtMissing' if 'missing' in status else 'stRtApproved' if 'RTPLAN approved' in status else 'stRtNotApproved')
        if status.startswith('DICOM-RT'):
            return self.t('stDicom') + f' ({rt})'
        return (self.t('stDraft') if status.startswith('Draft') else self.t('stState', s=state)) + f' ({rt})'

    def selectPlans(self, how):
        ids = self.planTree.get_children()
        if how == 'treated':
            want = {planId(r) for r in self.inventoryRows
                    if 'cannot be run' not in r.get('flags', '') and not r.get('phantom')}
        else:
            want = set(ids) if how == 'all' else set()
        self.tickRows([i for i in ids if i not in want], False)
        self.tickRows([i for i in ids if i in want], True)
