# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""The settings tab's table of PKS ROI boxes (bedmap/pksRoi.py): add and remove boxes; beside each box its size and
the GPU memory its 0.25 mm grid needs (pks.roiVram, from the box's size, for the GPU the program would run PKS on).

A box given by centre and size has its memory at once, and is refused when it needs more than is free (pks.freeVram;
not checked where the free memory cannot be read).  A box around a structure has its size only when the plan is read:
its memory is told in the run's log, and the run refuses it there in the same way.
"""
from tkinter import messagebox, ttk

from . import pksRoi, theme


def describe(box, t):
    """(what, size text, memory text, memory in bytes or None) of a box for the table."""
    if 'structure' in box:
        return f"{box['structure']} + {float(box.get('marginMm', pksRoi.DEFAULT_MARGIN_MM)):g} mm", t('roiAtRun'), t('roiAtRun'), None
    what = ', '.join(f'{float(v):g}' for v in box['centre'])
    size = ' x '.join(f'{float(v):g}' for v in box['size']) + ' mm'
    try:
        from . import pks
        need = pks.roiVram(box['size'])
        if not need:
            return what, size, t('roiNoGpu'), None
        return what, size, pksRoi.vramText(need), need
    except Exception as e:  # noqa: BLE001  (no tables, no engine: told in the cell)
        return what, size, f'? ({type(e).__name__})', None


def freeText(t):
    try:
        from . import pks
        free = pks.freeVram()
        return t('roiFree', free=pksRoi.vramText(free), device=pks.deviceName()) if free is not None else t('roiFreeUnknown')
    except Exception as e:  # noqa: BLE001
        return f'? ({type(e).__name__}: {e})'


def rows(app, g, r):
    """The table from row r of panel g of the settings tab; the boxes live in app.s['pksRoiBoxes'] (saved with the
    settings, given to the run as --pksRoiBox)."""
    t = app.t
    ttk.Label(g, text=t('roiBoxes')).grid(row=r, column=0, sticky='nw', padx=6, pady=(8, 2))
    box = ttk.Frame(g); box.grid(row=r, column=1, columnspan=2, sticky='w', padx=4, pady=(8, 2))
    tv = ttk.Treeview(box, columns=('size', 'vram'), height=3, selectmode='browse')
    tv.heading('#0', text=t('roiBox')); tv.column('#0', width=230)
    tv.heading('size', text=t('roiSize')); tv.column('size', width=150)
    tv.heading('vram', text=t('roiVram')); tv.column('vram', width=130, anchor='e')
    tv.pack(side='left')
    side = ttk.Frame(box); side.pack(side='left', padx=6, anchor='n')
    entry = ttk.Entry(side, width=30); entry.pack(fill='x')
    free = ttk.Label(g, text='', foreground=theme.SECONDARY, wraplength=700, justify='left')

    def boxes():
        return list(app.s.get('pksRoiBoxes') or [])

    def refresh():
        tv.delete(*tv.get_children())
        for i, b in enumerate(boxes()):
            what, size, mem, _ = describe(b, t)
            tv.insert('', 'end', iid=str(i), text=what, values=(size, mem))
        free.configure(text=freeText(t) if boxes() else '')

    def add():
        try:
            b = pksRoi.parse(entry.get())
            if len(boxes()) >= pksRoi.MAX_BOXES:
                raise ValueError(t('roiTooMany', n=pksRoi.MAX_BOXES))
        except ValueError as e:
            messagebox.showerror(t('roiBoxes'), f"{e}\n\n{t('roiEntryHint')}", parent=app); return
        need = describe(b, t)[3]
        if need is not None:
            try:
                from . import pks
                room = pks.freeVram()
            except Exception:  # noqa: BLE001
                room = None
            if room is not None and need > room:
                messagebox.showerror(t('roiBoxes'), t('roiTooLarge', need=pksRoi.vramText(need), free=pksRoi.vramText(room)), parent=app)
                return
        app.s['pksRoiBoxes'] = boxes() + [b]
        entry.delete(0, 'end'); refresh()

    def delete():
        sel = tv.selection()
        if sel:
            all_ = boxes(); all_.pop(int(sel[0])); app.s['pksRoiBoxes'] = all_; refresh()
    ttk.Button(side, text=t('roiAdd'), command=add).pack(fill='x', pady=2)
    ttk.Button(side, text=t('roiDelete'), command=delete).pack(fill='x')
    entry.bind('<Return>', lambda e: add())
    ttk.Label(g, text=t('roiEntryHint') + ' ' + t('roiNote'), foreground=theme.SECONDARY, wraplength=700, justify='left').grid(
        row=r + 1, column=0, columnspan=3, sticky='w', padx=6, pady=(0, 2))
    free.grid(row=r + 2, column=0, columnspan=3, sticky='w', padx=6, pady=(0, 4))
    refresh()
