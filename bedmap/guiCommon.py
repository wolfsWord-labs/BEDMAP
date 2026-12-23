# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""Constants and small widgets the parts of the window share: defaults, units, the split tree, scrolling and zooming,
fonts, windows that fit the screen."""

import os
import subprocess
import sys
import tkinter as tk
from tkinter import messagebox, ttk

from . import profiles
from .planrun import SETTINGS as RUN    # the engine's defaults: the window's settings that are the same follow them


HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, '..'))


NEEDED = ('tkinter', 'numpy', 'scipy', 'pandas', 'pydicom', 'matplotlib', 'wgpu', 'imagecodecs')


TICK = {False: '☐', True: '☑'}
METRICS = ('dose', 'bed', 'sfed')        # DVH panels: physical dose, BED, SFED (the dose that given at once has the BED)


SHOT_LEVELS = {'off': None, 'bed': 'shotsBed', 'all': 'shots'}   # the window's choice -> the output of each shot's dose
TPS_CHECK_PROFILE = profiles.TPS_CHECK_PROFILE
GP_PROFILE = profiles.GP_PROFILE      # TPS values (RTDOSE, no engine)
DEFAULTS = dict(language='en', appearance='light', profiles=list(dict.fromkeys([profiles.DEFAULT_PROFILE, TPS_CHECK_PROFILE])),
                **{k: RUN[k] for k in ('alphaBeta', 'partition', 'fastHalfLife', 'slowHalfLife', 'intervalSeconds', 'pauseModel', 'couchSpeed',
                                       'couchOverheadSeconds', 'order', 'tables', 'grid', 'reach')}, spacing=str(RUN['spacing']),
                gpu=True, gamma=True, gammaCriteria=' '.join(RUN['gammaCriteria']), fullTail=not RUN['limitTail'], tailFloorPct=RUN['tailFloorPct'],
                bedrockPath='', outRtdose='rtdose' in RUN['outputs'], outHtml='html' in RUN['outputs'], sparseMaps=RUN['sparseMaps'],
                compareOrders=RUN['compareOrders'], outNrrd='nrrd' in RUN['outputs'], outShots=next((k for k, v in SHOT_LEVELS.items() if v and v in RUN['outputs']), 'off'),
                fromSaved=RUN['fromSaved'], buildup=RUN['buildup'], pksOutputFactors=RUN['pksOutputFactors'], pksRoiBoxes=[], fineSlots=[], structColours={}, tissues={}, targetTissue='', oarTissue='', jobs=0, calibrationGyPerMin='', calibrationDate='',
                **{k: RUN[k] for k in ('memory', 'dicomPatient', 'outputName', 'skipDone', 'cpuMode')},
                autoConfirm=False, outProfile='', outSums=True, notifyMode='off', ntfyTopic='', notifyScript='', desktopEntry=None,
                root=os.path.expanduser('~'), out=os.path.join(os.path.expanduser('~'), 'bedmap-output'))


def profileChoices(language='en'):
    """[(name, 'name: title')] of every profile file found, the titles in the window's language."""
    out, tr = [], language == 'tr'
    for name in profiles.available():
        try:
            title, titleTr = profiles.titles(name)
            out.append((name, f'{name}: {titleTr if tr else title}'))
        except Exception as e:  # noqa: BLE001  (a broken user file is listed, not fatal)
            out.append((name, f"{name}: {'okunamıyor' if tr else 'cannot be read'} ({e})"))
    out.append((profiles.GP_PROFILE, f'{profiles.GP_PROFILE}: {profiles.GP_TITLE_TR if tr else profiles.GP_TITLE}'))
    return out


def rounded(v):
    """Floats inside nested summary values to 4 significant digits, for display."""
    if isinstance(v, float):
        return float(f'{v:.4g}')
    if isinstance(v, dict):
        return {k: rounded(x) for k, x in v.items()}
    if isinstance(v, list):
        return [rounded(x) for x in v]
    return v


SUB = str.maketrans('0123456789.-', '₀₁₂₃₄₅₆₇₈₉.₋')


def gyAb(ab):
    """The BED unit with the alpha/beta as its subscript, as text: Gy₂.₄₇."""
    return 'Gy' + f'{ab:g}'.translate(SUB)


def gyAbTex(ab):
    """The same for matplotlib labels."""
    return 'Gy$_{' + f'{ab:g}' + '}$'


class SplitTree:
    """A table in two Treeviews side by side: the first `frozen` columns stay on the left while the others scroll
    sideways, one vertical scroll bar for both.  Offers the Treeview calls the Data tab makes, by column name."""

    def __init__(self, parent, cols, frozen, **kw):
        self.cols, self.frozenCols, self.restCols = list(cols), list(cols[:frozen]), list(cols[frozen:])
        self.frame = ttk.Frame(parent)
        self.left = ttk.Treeview(self.frame, columns=self.frozenCols, show='headings', **kw)
        self.right = ttk.Treeview(self.frame, columns=self.restCols, show='headings', **kw)
        self.ys = ttk.Scrollbar(self.frame, orient='vertical', command=self.yview)
        self.xs = ttk.Scrollbar(self.frame, orient='horizontal', command=self.right.xview)
        self.left.configure(yscrollcommand=lambda a, b: self.synced(self.left, a, b))
        self.right.configure(yscrollcommand=lambda a, b: self.synced(self.right, a, b), xscrollcommand=self.xs.set)
        self.left.grid(row=0, column=0, sticky='ns'); self.right.grid(row=0, column=1, sticky='nsew')
        self.ys.grid(row=0, column=2, sticky='ns'); self.xs.grid(row=1, column=1, sticky='ew')
        self.frame.rowconfigure(0, weight=1); self.frame.columnconfigure(1, weight=1)

    def __getitem__(self, key):
        if key == 'columns':
            return tuple(self.cols)
        return self.right[key]

    def trees(self):
        return (self.left, self.right)

    def treeOf(self, col):
        return self.left if col in self.frozenCols else self.right

    def yview(self, *args):
        self.left.yview(*args); self.right.yview(*args)

    def synced(self, source, first, last):
        self.ys.set(first, last)
        other = self.right if source is self.left else self.left
        if abs(other.yview()[0] - float(first)) > 1e-9:
            other.yview_moveto(first)

    def insert(self, parent, index, iid=None, values=(), **kw):
        v = dict(zip(self.cols, values))
        self.left.insert(parent, index, iid=iid, values=[v.get(c, '') for c in self.frozenCols], **kw)
        self.right.insert(parent, index, iid=iid, values=[v.get(c, '') for c in self.restCols], **kw)
        return iid

    def set(self, iid, col, *value):
        return self.treeOf(col).set(iid, col, *value)

    def item(self, iid, option=None, **kw):
        if kw:
            for t in self.trees():
                t.item(iid, **kw)
            return None
        if option == 'values':
            return tuple(self.left.item(iid, 'values')) + tuple(self.right.item(iid, 'values'))
        return self.right.item(iid, option) if option else self.right.item(iid)

    def heading(self, col, option=None, **kw):
        return self.treeOf(col).heading(col, option, **kw) if option else self.treeOf(col).heading(col, **kw)

    def column(self, col, **kw):
        return self.treeOf(col).column(col, **kw)

    def fitColumns(self, cols, least=40, most=360):
        """Each column of `cols` as wide as its heading and its longest cell, within `least` and `most` pixels."""
        for c in cols:
            fitColumns(self.treeOf(c), [c], least, most)

    def bbox(self, iid, col):
        return self.treeOf(col).bbox(iid, col)

    def get_children(self, item=''):
        return self.left.get_children(item)

    def delete(self, *items):
        for t in self.trees():
            t.delete(*items)

    def tag_configure(self, tag, **kw):
        for t in self.trees():
            t.tag_configure(tag, **kw)

    def bind(self, seq, fn):
        for t in self.trees():
            t.bind(seq, fn)

    def focus(self, *iid):
        if iid:
            for t in self.trees():
                t.focus(*iid)
            return None
        return self.left.focus()

    def selection(self):
        return self.left.selection()

    def see(self, iid):
        for t in self.trees():
            t.see(iid)

    def pack(self, **kw):
        self.frame.pack(**kw)


def fitColumns(tree, cols, least=40, most=360, pad=18):
    """Columns `cols` of a Treeview as wide as their heading and their longest cell, within `least` and `most` pixels."""
    from tkinter import font as tkfont
    style = ttk.Style()

    def measurer(name, fallback):
        try:
            return tkfont.Font(font=style.lookup(name, 'font') or fallback).measure
        except tk.TclError:
            return tkfont.nametofont(fallback).measure
    cell, head = measurer('Treeview', 'TkDefaultFont'), measurer('Treeview.Heading', 'TkHeadingFont')
    rows = tree.get_children()
    for c in cols:
        w = head(str(tree.heading(c, 'text'))) + pad
        for iid in rows:
            w = max(w, cell(str(tree.set(iid, c))) + pad)
        tree.column(c, width=max(least, min(most, w)))


def copyable(app, tree):
    """Ctrl+C and a right-click menu copy the rows of a Treeview as tab-separated text (headers included), for a spreadsheet."""
    def text(rows):
        cols = tree['columns']
        lines = ['\t'.join(tree.heading(c, 'text') for c in cols)]
        lines += ['\t'.join(str(v) for v in tree.item(r, 'values')) for r in rows]
        app.clipboard_clear(); app.clipboard_append('\n'.join(lines) + '\n')
    menu = tk.Menu(getattr(tree, 'frame', tree), tearoff=0)
    menu.add_command(label=app.t('copy'), command=lambda: text(tree.selection() or tree.get_children()))
    menu.add_command(label=app.t('copyAll'), command=lambda: text(tree.get_children()))
    tree.bind('<Control-c>', lambda e: text(tree.selection() or tree.get_children()))
    for button in ('<Button-3>', '<Button-2>') if sys.platform == 'darwin' else ('<Button-3>',):   # the right button on a Mac is 2
        tree.bind(button, lambda e: menu.tk_popup(e.x_root, e.y_root))
    tree.copyMenu = menu


def openPath(path, parent=None):
    """Open a file or folder with the system's default program (Windows, macOS, Linux); a message when it cannot."""
    parent = parent or tk._default_root
    try:
        if sys.platform.startswith('win'):
            os.startfile(path)
        else:
            subprocess.Popen(['open' if sys.platform == 'darwin' else 'xdg-open', path], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    except OSError as e:
        app = parent.winfo_toplevel() if parent is not None else None
        text = app.t('openFailed', p=path, e=e) if hasattr(app, 't') else f'{path}: {e}'
        messagebox.showerror('BEDMAP', text, parent=parent)


def isInside(folder, path):
    """True when `path` is `folder` or lies under it."""
    try:
        common = os.path.commonpath([os.path.abspath(folder), os.path.abspath(path)])
    except ValueError:                                     # different drives
        return False
    return os.path.normcase(common) == os.path.normcase(os.path.abspath(folder))


_FONTS = {}


def uiFont(size, weight='normal', fixed=False):
    """The system's own font (Tk's default or fixed family) at a size: the same look on Windows, macOS and Linux."""
    key = (size, weight, fixed)
    if key not in _FONTS:
        from tkinter import font as tkfont
        try:
            family = tkfont.nametofont('TkFixedFont' if fixed else 'TkDefaultFont').actual('family')
        except (tk.TclError, RuntimeError):                # no window yet
            family = 'Courier' if fixed else 'Helvetica'
        _FONTS[key] = (family, size, weight) if weight != 'normal' else (family, size)
    return _FONTS[key]


def isNumber(x):
    try:
        float(x)
        return True
    except ValueError:
        return False


SCROLL_CLASSES = ('Treeview', 'Listbox', 'Text', 'Canvas')
WHEEL_EVENTS = ('<MouseWheel>', '<Shift-MouseWheel>', '<Button-4>', '<Button-5>', '<Shift-Button-4>', '<Shift-Button-5>',
                '<TouchpadScroll>')


def wheelSteps(event):
    """(axis, steps) of a wheel or touchpad event on any platform: Windows <MouseWheel> in multiples of 120, macOS
    <MouseWheel> in small steps, X11 <Button-4>/<Button-5>, Tk 9 <TouchpadScroll> (dx, dy packed in delta); Shift (or a
    sideways swipe) scrolls sideways.  steps > 0 scrolls down or right."""
    shift = bool(event.state & 0x0001)
    num = getattr(event, 'num', None)
    if num in (4, 5):
        return ('x' if shift else 'y'), (-1 if num == 4 else 1)
    d = int(getattr(event, 'delta', 0) or 0)
    if str(event.type) in ('TouchpadScroll', '39'):          # Tk 9: dx in the high 16 bits, dy in the low (signed)
        dx, dy = d >> 16, ((d & 0xFFFF) ^ 0x8000) - 0x8000
        if dx == dy == 0:
            return 'y', 0
        return ('x', -dx) if abs(dx) > abs(dy) else ('y', -dy)
    if d == 0:
        return 'y', 0
    steps = -round(d / 120) if abs(d) >= 120 else -d
    return ('x' if shift else 'y'), (steps or (-1 if d > 0 else 1))


def wheelKind(event, root):
    """'touch': Tk 9 <TouchpadScroll> (steps are pixels); 'fine': macOS <MouseWheel> (small steps from a touchpad or
    a smooth wheel, many per swipe); 'partial': a fraction of a notch on Windows (a precision touchpad); 'notch': a
    wheel click on Windows or X11."""
    if str(event.type) in ('TouchpadScroll', '39'):
        return 'touch'
    if getattr(event, 'num', None) in (4, 5):
        return 'notch'
    try:
        aqua = root.tk.call('tk', 'windowingsystem') == 'aqua'
    except tk.TclError:
        aqua = False
    if abs(int(getattr(event, 'delta', 0) or 0)) < 120:
        return 'fine' if aqua else 'partial'               # Windows: a fraction of a notch (precision touchpad)
    return 'notch'


PIXELS = dict(notch=60, fine=12, touch=1, partial=0.5)       # a step on a scrolled page (canvas), in pixels
ROWS = dict(notch=3, fine=1, touch=0.05, partial=0.025)      # a step in a table, list or text, in rows
#                                                              (partial: a step is 1/120 of a notch)


def scrollTarget(w, axis):
    """The widget that scrolls for a wheel over `w`: itself or the nearest container that can scroll on `axis` (a
    table, list or text; a canvas only when a scroll bar drives it, so plots are left alone; a text that is a column of
    a table (inTable) scrolls with the table)."""
    while w is not None:
        try:
            cls = w.winfo_class()
            if cls in ('Treeview', 'Listbox', 'Text') and not getattr(w, 'inTable', False):
                return w
            if cls == 'Canvas' and str(w.cget('yscrollcommand' if axis == 'y' else 'xscrollcommand')):
                return w
        except (tk.TclError, AttributeError):
            return None
        w = getattr(w, 'master', None)
    return None


def installScrolling(root):
    """One mouse-wheel and touchpad behaviour on Windows, macOS and Linux for every table, list, text and scrolled
    canvas: the one under the pointer scrolls (or the scrolled page around it), three rows a step."""
    rest = {}                                          # fractions of a step left over, per widget and axis

    def onWheel(event):
        axis, steps = wheelSteps(event)
        try:
            w = root.winfo_containing(event.x_root, event.y_root) or event.widget
        except (tk.TclError, KeyError):
            w = event.widget
        target = scrollTarget(w if isinstance(w, tk.Misc) else None, axis)
        if target is None:
            return None                                    # nothing to scroll here: a plot may zoom with it
        if steps:
            kind = wheelKind(event, root)
            canvas = target.winfo_class() == 'Canvas'
            if canvas:                                     # a scrolled page: pixels (its own unit is a tenth of the view)
                try:
                    target.configure(**{'yscrollincrement' if axis == 'y' else 'xscrollincrement': 1})
                except tk.TclError:
                    pass
                amount = steps * PIXELS[kind]
            else:                                          # rows; sideways a table moves in pixels
                amount = steps * (ROWS[kind] if axis == 'y' else PIXELS[kind] / 2)
            key = (str(target), axis)
            amount += rest.get(key, 0.0)
            n = int(amount)
            rest[key] = amount - n
            if n:
                try:
                    (target.yview_scroll if axis == 'y' else target.xview_scroll)(n, 'units')
                except tk.TclError:
                    pass
        return 'break'
    for seq in WHEEL_EVENTS:
        try:
            for cls in SCROLL_CLASSES:
                root.bind_class(cls, seq, onWheel)
            root.bind_all(seq, onWheel, add='+')
        except tk.TclError:                                    # <TouchpadScroll> before Tk 9
            pass


def attachZoomPan(canvas, getAx, remember=None, panButton=lambda: 1):
    """A plot zooms with the wheel about the pointer and moves with a drag of button panButton() (the left one; the
    middle one while drawing); remember(xlim, ylim) is told every new view (so a redraw can keep it)."""
    state = {}

    def tell(ax):
        if remember:
            remember(ax.get_xlim(), ax.get_ylim())
        canvas.draw_idle()

    def onScroll(ev):
        ax = getAx()
        if ax is None or ev.inaxes is not ax or ev.xdata is None:
            return
        f = 1 / 1.25 if ev.button == 'up' else 1.25
        (x0, x1), (y0, y1) = ax.get_xlim(), ax.get_ylim()
        ax.set_xlim(ev.xdata + (x0 - ev.xdata) * f, ev.xdata + (x1 - ev.xdata) * f)
        ax.set_ylim(ev.ydata + (y0 - ev.ydata) * f, ev.ydata + (y1 - ev.ydata) * f)
        tell(ax)

    def onPress(ev):
        ax = getAx()
        if ax is not None and ev.button == panButton() and ev.inaxes is ax:
            state.update(x=ev.x, y=ev.y, xlim=ax.get_xlim(), ylim=ax.get_ylim())

    def onMove(ev):
        ax = getAx()
        if 'x' not in state or ax is None or ev.x is None:
            return
        bb = ax.get_window_extent()
        (x0, x1), (y0, y1) = state['xlim'], state['ylim']
        dx = (ev.x - state['x']) * (x1 - x0) / bb.width
        dy = (ev.y - state['y']) * (y1 - y0) / bb.height
        ax.set_xlim(x0 - dx, x1 - dx); ax.set_ylim(y0 - dy, y1 - dy)
        tell(ax)
    canvas.mpl_connect('scroll_event', onScroll)
    canvas.mpl_connect('button_press_event', onPress)
    canvas.mpl_connect('motion_notify_event', onMove)
    canvas.mpl_connect('button_release_event', lambda ev: state.clear())


def wrapToWidth(root, minChars=40):
    """Every long label under `root` (and every one given a wrap length) wraps at the width its parent leaves it, so that
    a narrow window or a wider font puts the text on more lines instead of off the edge."""
    labels = []

    def walk(w):
        for c in w.winfo_children():
            heading = w.winfo_manager() not in ('pack', 'grid', 'place')     # a panel's heading (its label widget)
            if isinstance(c, (ttk.Label, tk.Label)) and not heading and (len(str(c.cget('text'))) >= minChars or int(float(str(c.cget('wraplength')) or 0)) > 0):
                labels.append(c)
            walk(c)
    walk(root)

    def fit(lab):
        try:
            avail = lab.master.winfo_width() - lab.winfo_x() - 24
            if avail > 120 and int(float(str(lab.cget('wraplength')) or 0)) != avail:
                lab.configure(wraplength=avail)
        except tk.TclError:
            pass
    for master in {lab.master for lab in labels}:
        mine = [lab for lab in labels if lab.master is master]
        master.bind('<Configure>', lambda e, mine=mine: [fit(lab) for lab in mine], add='+')


def fitScreen(win, width, height):
    """The window at width x height, or smaller where the screen has less room: the taskbar, title bar, a top bar and a
    dock take their share (90 px on Windows, 150 px elsewhere)."""
    room = win.winfo_screenheight() - (90 if sys.platform == 'win32' else 150)
    win.geometry(f'{min(width, win.winfo_screenwidth() - 20)}x{min(height, room)}')


def grabWhenShown(win):
    """Modal grab once the window is mapped (Linux refuses a grab on a window not yet viewable)."""
    try:
        win.wait_visibility(); win.grab_set()
    except tk.TclError:
        pass


def hms(seconds):
    """Elapsed time as h:mm:ss (m:ss under an hour)."""
    m, sec = divmod(int(seconds), 60)
    h, m = divmod(m, 60)
    return f'{h}:{m:02d}:{sec:02d}' if h else f'{m}:{sec:02d}'
