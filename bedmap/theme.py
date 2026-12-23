# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""The look of the window: Tk's clam theme, so that it is the same on Windows, macOS and Linux, in two appearances
(default and dark); the platform's own font for the interface and a fixed-width one for numbers, paths and printed
output; capitals for panel titles; the BEDMAP mark as the window icon.

The window takes its colours by name (theme.SURFACE, theme.TEXT ...) when it is built, so a change of appearance
rebuilds it, as a change of language does.  Each group of colours sits beside the widgets it dresses."""
import os
import sys
import tkinter as tk
from tkinter import font as tkfont, ttk

HERE = os.path.dirname(os.path.abspath(__file__))
ICON = os.path.join(HERE, 'assets', 'bedmap.ico')
MARKS = [os.path.join(HERE, 'assets', f) for f in ('bedmapMark.png', 'bedmapMark64.png')]
DOCK = os.path.join(HERE, 'assets', 'bedmapDock.png')      # macOS: the mark on a rounded tile, as the Dock shows apps
MARK48 = os.path.join(HERE, 'assets', 'bedmapMark48.png')
NAME = 'Biologically Effective Dose Mapping & Analysis Package'

language = 'en'                  # set by the window: Turkish capitals keep dotted and dotless i apart
appearance = 'light'
SURFACE = SUNKEN = HEAD = HEAD_SOFT = HOVER = PRESS = BORDER = FIELD_BORDER = CONTROL_BORDER = FILL_DISABLED = TROUGH = None
TEXT = TEXT_SOFT = SECONDARY = MUTED = DISABLED = ACCENT = LINK = FOCUS = FOCUS_SOFT = SELECTED = SELECTED_TEXT = None
ACTIVE_SOFT = PRIMARY = PRIMARY_HOVER = PRIMARY_PRESSED = ON_PRIMARY = CHECK = SCROLL = SCROLL_ACTIVE = PROGRESS = None
SUCCESS = WARNING = DANGER = DANGER_SOFT = WARNING_SOFT = SERIES = None
_GROUPS = []


def colours(group):
    """Register a group of colours: a function returning {name: (default, dark)}."""
    _GROUPS.append(group)
    return group


def use(name):
    """Take the colours of an appearance ('light' or 'dark'; anything else is light)."""
    global appearance
    appearance = 'dark' if name == 'dark' else 'light'
    for group in _GROUPS:                          # the colours become names of this module (theme.TEXT, ...): set
        globals().update({k: v[appearance == 'dark'] for k, v in group().items()})   # here, unseen by static tools


def caps(text):
    if language == 'tr':
        text = text.replace('i', 'İ').replace('ı', 'I')
    return text.upper()


def firstFamily(names, root):
    have = set(tkfont.families(root))
    return next((n for n in names if n in have), None)


@colours
def groundColours():
    return dict(TROUGH=('#EDF1F3', '#2A3B46'), SURFACE=('#FFFFFF', '#1B2A34'), FILL_DISABLED=('#EDF1F3', '#2A3B46'),
                SUNKEN=('#FBFBFB', '#0D161D'))


def apply(root):
    """Style every ttk widget and set the defaults the plain Tk widgets take, in the current appearance; before the
    widgets are made (again)."""
    if not hasattr(root, 'bedmapFonts'):
        mono = firstFamily(['JetBrains Mono', 'SF Mono', 'Menlo', 'Consolas', 'DejaVu Sans Mono'], root)
        if mono:
            tkfont.nametofont('TkFixedFont').configure(family=mono)
        base = tkfont.nametofont('TkDefaultFont').actual()
        size = tkfont.nametofont('TkDefaultFont').cget('size')    # points, or pixels when negative (Windows)
        root.bedmapFonts = [                                       # kept: a named font goes when its Font object does
            tkfont.Font(root, name='BedmapMicro', family=base['family'], size=size + 1 if size < 0 else size - 1, weight='bold'),
            tkfont.Font(root, name='BedmapHeading', family=base['family'], size=size, weight='bold')]
    root.configure(background=SURFACE)
    plainWidgets(root)
    s = ttk.Style(root)
    s.theme_use('clam')
    s.configure('.', background=SURFACE, foreground=TEXT, bordercolor=FIELD_BORDER, lightcolor=SURFACE, darkcolor=SURFACE,
                troughcolor=TROUGH, focuscolor=FOCUS, selectbackground=SELECTED, selectforeground=SELECTED_TEXT,
                fieldbackground=SURFACE, insertcolor=TEXT, arrowcolor=SECONDARY)
    s.map('.', foreground=[('disabled', DISABLED)])
    buttonStyles(s)
    fieldStyles(s)
    tableStyles(s)
    plotStyle()


def plainWidgets(root):
    """The option-database defaults of the plain Tk widgets (Text, Listbox, Entry, Canvas, menus)."""
    for key, value in (('*Toplevel.background', SURFACE), ('*Frame.background', SURFACE), ('*Label.background', SURFACE),
                       ('*Label.foreground', TEXT), ('*Canvas.background', SURFACE), ('*Canvas.highlightThickness', 0),
                       ('*Entry.background', SURFACE), ('*Entry.foreground', TEXT), ('*Entry.insertBackground', TEXT),
                       ('*Entry.readonlyBackground', SURFACE), ('*Entry.disabledBackground', FILL_DISABLED),
                       ('*Entry.selectBackground', SELECTED), ('*Entry.selectForeground', SELECTED_TEXT),
                       ('*Listbox.background', SURFACE), ('*Listbox.foreground', TEXT), ('*Listbox.relief', 'flat'),
                       ('*Listbox.borderWidth', 0), ('*Listbox.highlightThickness', 1),
                       ('*Listbox.highlightBackground', FIELD_BORDER), ('*Listbox.highlightColor', FOCUS),
                       ('*Listbox.selectBackground', SELECTED), ('*Listbox.selectForeground', SELECTED_TEXT),
                       ('*Listbox.activeStyle', 'none'),
                       ('*Text.background', SURFACE), ('*Text.foreground', TEXT), ('*Text.relief', 'flat'),
                       ('*Text.borderWidth', 0), ('*Text.highlightThickness', 1), ('*Text.highlightBackground', FIELD_BORDER),
                       ('*Text.highlightColor', FOCUS), ('*Text.selectBackground', SELECTED),
                       ('*Text.selectForeground', SELECTED_TEXT), ('*Text.insertBackground', TEXT),
                       ('*Text.padX', 6), ('*Text.padY', 4),
                       ('*Menu.background', SURFACE), ('*Menu.foreground', TEXT), ('*Menu.activeBackground', SELECTED),
                       ('*Menu.activeForeground', SELECTED_TEXT),
                       ('*TCombobox*Listbox.background', SURFACE), ('*TCombobox*Listbox.foreground', TEXT),
                       ('*TCombobox*Listbox.selectBackground', SELECTED), ('*TCombobox*Listbox.selectForeground', SELECTED_TEXT),
                       ('*TCombobox*Listbox.highlightThickness', 0)):
        root.option_add(key, value)


@colours
def buttonColours():
    return dict(PRIMARY_PRESSED=('#30566D', '#1AA3D6'), HOVER=('#F4F7F9', '#2A3B46'), PRIMARY=('#335B74', '#1CADE4'),
                FOCUS=('#1CADE4', '#1CADE4'), ON_PRIMARY=('#FFFFFF', '#0D161D'), PRESS=('#E7EDF1', '#3C4C57'),
                PRIMARY_HOVER=('#3D6B87', '#3BBDEB'))


def buttonStyles(s):
    """Buttons: plain ones, the one committing action of a tab (Primary), and the joined toggles of a switch."""
    flat = lambda states: {k: states for k in ('background', 'lightcolor', 'darkcolor')}   # noqa: E731
    s.configure('TButton', padding=(10, 3), foreground=TEXT, background=SURFACE, lightcolor=SURFACE, darkcolor=SURFACE,
                bordercolor=FIELD_BORDER, anchor='center')
    s.map('TButton', foreground=[('disabled', DISABLED)], bordercolor=[('disabled', BORDER), ('active', FOCUS), ('focus', FOCUS)],
          **flat([('disabled', FILL_DISABLED), ('pressed', PRESS), ('active', HOVER)]))
    s.configure('Primary.TButton', foreground=ON_PRIMARY, background=PRIMARY, bordercolor=PRIMARY, lightcolor=PRIMARY,
                darkcolor=PRIMARY)
    s.map('Primary.TButton', foreground=[('disabled', DISABLED)], bordercolor=[('disabled', BORDER), ('focus', FOCUS)],
          **flat([('disabled', FILL_DISABLED), ('pressed', PRIMARY_PRESSED), ('active', PRIMARY_HOVER)]))
    s.configure('Toolbutton', padding=(12, 3), foreground=SECONDARY, background=SURFACE, bordercolor=FIELD_BORDER,
                lightcolor=SURFACE, darkcolor=SURFACE, relief='solid', anchor='center')
    s.map('Toolbutton', foreground=[('selected', TEXT)], bordercolor=[('selected', FOCUS), ('active', FOCUS)],
          **flat([('selected', HEAD), ('active', HOVER)]))


@colours
def fieldColours():
    return dict(SELECTED_TEXT=('#1B2A34', '#FFFFFF'), CHECK=('#335B74', '#8FD8F2'), FIELD_BORDER=('#C3CCD2', '#555555'),
                FOCUS_SOFT=('#BFE8F8', '#335B74'), CONTROL_BORDER=('#9AA6AD', '#777777'), SELECTED=('#BFE8F8', '#335B74'))


def fieldStyles(s):
    """Entries, spin boxes, drop-downs, tick boxes and radio buttons."""
    for w in ('TEntry', 'TSpinbox', 'TCombobox'):
        s.configure(w, padding=(4, 2), arrowsize=12, foreground=TEXT, fieldbackground=SURFACE, background=SURFACE)
        s.map(w, bordercolor=[('focus', FOCUS)], lightcolor=[('focus', FOCUS_SOFT)],
              fieldbackground=[('disabled', FILL_DISABLED), ('readonly', SURFACE if w == 'TCombobox' else SUNKEN)])
    s.map('TCombobox', selectbackground=[('readonly', SURFACE)], selectforeground=[('readonly', TEXT)],
          background=[('active', HOVER)])
    for w in ('TCheckbutton', 'TRadiobutton'):
        s.configure(w, indicatorbackground=SURFACE, indicatorforeground=CHECK, upperbordercolor=CONTROL_BORDER,
                    lowerbordercolor=CONTROL_BORDER, indicatormargin=(0, 0, 6, 0))
        s.map(w, background=[('active', SURFACE)], indicatorbackground=[('disabled', FILL_DISABLED), ('pressed', HOVER)],
              upperbordercolor=[('focus', FOCUS), ('active', FOCUS)], lowerbordercolor=[('focus', FOCUS), ('active', FOCUS)])
    s.configure('TScale', background=SURFACE, troughcolor=TROUGH, bordercolor=FIELD_BORDER, lightcolor=SURFACE,
                darkcolor=SURFACE)
    s.map('TScale', background=[('active', HOVER)])


@colours
def tableColours():
    return dict(SCROLL=('#DFE3E5', '#3C4C57'), HEAD_SOFT=('#F4F7F9', '#2A3B46'), PROGRESS=('#1CADE4', '#1CADE4'),
                BORDER=('#DFE3E5', '#3C4C57'), SCROLL_ACTIVE=('#C3CCD2', '#555555'), HEAD=('#E7EDF1', '#3C4C57'))


def tableStyles(s):
    """Tabs, panels, tables and their headings, scroll bars, progress bars, separators."""
    s.configure('TNotebook', bordercolor=BORDER, lightcolor=SURFACE, darkcolor=SURFACE, tabmargins=(14, 6, 14, 0))
    s.configure('TNotebook.Tab', padding=(14, 5), background=HEAD_SOFT, foreground=SECONDARY, bordercolor=BORDER,
                lightcolor=HEAD_SOFT, darkcolor=BORDER)
    s.map('TNotebook.Tab', background=[('selected', SURFACE), ('active', HEAD)], foreground=[('selected', TEXT)],
          lightcolor=[('selected', FOCUS)], expand=[('selected', (0, 2, 0, 0))])
    s.configure('TLabelframe', bordercolor=BORDER, lightcolor=SURFACE, darkcolor=SURFACE, padding=(10, 4, 10, 8))
    s.configure('TLabelframe.Label', foreground=MUTED, font='BedmapMicro')
    s.configure('Treeview', background=SURFACE, fieldbackground=SURFACE, foreground=TEXT, bordercolor=BORDER,
                lightcolor=SURFACE, darkcolor=SURFACE, rowheight=tkfont.nametofont('TkDefaultFont').metrics('linespace') + 6)
    s.map('Treeview', background=[('selected', SELECTED)], foreground=[('selected', SELECTED_TEXT)])
    s.configure('Treeview.Heading', background=HEAD_SOFT, foreground=TEXT_SOFT, bordercolor=BORDER, lightcolor=HEAD_SOFT,
                darkcolor=BORDER, font='BedmapHeading', padding=(6, 3))
    s.map('Treeview.Heading', background=[('active', HEAD)], lightcolor=[('active', HEAD)])
    for o in ('Vertical', 'Horizontal'):
        s.configure(f'{o}.TScrollbar', background=SCROLL, troughcolor=SURFACE, bordercolor=SURFACE, lightcolor=SCROLL,
                    darkcolor=SCROLL, arrowcolor=MUTED, gripcount=0, arrowsize=13)
        s.map(f'{o}.TScrollbar', background=[('active', SCROLL_ACTIVE)], lightcolor=[('active', SCROLL_ACTIVE)],
              darkcolor=[('active', SCROLL_ACTIVE)])
    s.configure('Horizontal.TProgressbar', background=PROGRESS, troughcolor=TROUGH, bordercolor=BORDER,
                lightcolor=PROGRESS, darkcolor=PROGRESS)
    s.configure('TSeparator', background=BORDER)
    s.configure('TPanedwindow', background=SURFACE)
    s.configure('Sash', sashthickness=6, gripcount=0, background=SURFACE, bordercolor=SURFACE, lightcolor=SURFACE,
                darkcolor=SURFACE)


@colours
def plotColours():
    return dict(SERIES=(['#2683C6', '#1CADE4', '#42BA97', '#335B74', '#27CED7', '#3E8853', '#62A39F', '#777777'],
                        ['#8FD8F2', '#1CADE4', '#42BA97', '#27CED7', '#62A39F', '#A9EDF1', '#C3CCD2', '#9AA6AD']))


def plotStyle():
    """matplotlib's defaults for the plots drawn in the window (curves in SERIES order)."""
    try:
        import matplotlib as mpl
        from cycler import cycler
    except ImportError:
        return
    mpl.rcParams.update({'axes.prop_cycle': cycler(color=SERIES), 'axes.edgecolor': CONTROL_BORDER,
                         'axes.labelcolor': TEXT_SOFT, 'axes.titlecolor': TEXT, 'text.color': TEXT,
                         'xtick.color': SECONDARY, 'ytick.color': SECONDARY, 'grid.color': BORDER,
                         'legend.edgecolor': BORDER, 'legend.facecolor': SURFACE, 'figure.facecolor': SURFACE,
                         'axes.facecolor': SURFACE, 'savefig.facecolor': SURFACE})


def setIcon(root):
    """The BEDMAP mark on the window, its dialogs, the Windows taskbar and the macOS Dock (Tk's iconphoto sets the
    application icon there)."""
    try:
        if sys.platform == 'win32' and os.path.exists(ICON):
            root.iconbitmap(default=ICON)
        else:
            files = [DOCK] if sys.platform == 'darwin' and os.path.exists(DOCK) else MARKS
            root.iconImages = [tk.PhotoImage(master=root, file=p) for p in files if os.path.exists(p)]
            if root.iconImages:
                root.iconphoto(True, *root.iconImages)
    except tk.TclError:
        pass


@colours
def statusColours():
    return dict(WARNING_SOFT=('#FFF4E5', '#433815'), ACCENT=('#2683C6', '#8FD8F2'), DANGER=('#B4443A', '#E0786D'),
                ACTIVE_SOFT=('#E1F4FC', '#335B74'), SUCCESS=('#3E8853', '#5CC4A2'), LINK=('#2683C6', '#8FD8F2'),
                DANGER_SOFT=('#FDECEC', '#4A2925'), WARNING=('#A88400', '#D9B441'))


def panel(parent, text):
    """A labelled panel: the title in small capitals; a part in brackets stays as written, beside it."""
    title, _, rest = text.partition(' (')
    head = ttk.Frame(parent)
    ttk.Label(head, text=caps(title), font='BedmapMicro', foreground=MUTED).pack(side='left')
    if rest:
        ttk.Label(head, text=rest.rstrip(')'), foreground=MUTED).pack(side='left', padx=(8, 0))
    return ttk.LabelFrame(parent, labelwidget=head)


@colours
def textColours():
    return dict(MUTED=('#777777', '#9AA6AD'), TEXT=('#1B2A34', '#EDF1F3'), DISABLED=('#9AA6AD', '#777777'),
                SECONDARY=('#555555', '#C3CCD2'), TEXT_SOFT=('#3C4C57', '#DFE3E5'))


def wordmark(parent):
    """BEDMAP in Copperplate Gothic Light, the logo's lettering: the font where it is installed (Windows with Office,
    macOS), else the same word drawn in advance (assets/bedmapWordmark*.png, 2x on screens at twice Tk's base
    scaling), else the default font."""
    text = ' '.join('BEDMAP')
    family = firstFamily(['Copperplate Gothic Light', 'Copperplate'], parent)
    if family:
        return ttk.Label(parent, text=text, font=(family, 20), foreground=TEXT_SOFT)
    big = float(parent.tk.call('tk', 'scaling')) >= 2.4
    name = 'bedmapWordmark' + ('Dark' if appearance == 'dark' else '') + ('2x' if big else '') + '.png'
    try:
        image = tk.PhotoImage(master=parent, file=os.path.join(HERE, 'assets', name))
    except tk.TclError:
        return ttk.Label(parent, text=text, font=(tkfont.nametofont('TkDefaultFont').actual('family'), 20),
                         foreground=TEXT_SOFT)
    label = ttk.Label(parent, image=image)
    label.image = image                                       # keep a reference, or Tk drops the image
    return label


def header(parent, version):
    """The window's top line: the mark, the name and its expansion, the version."""
    row = ttk.Frame(parent)
    if os.path.exists(MARK48):
        row.mark = tk.PhotoImage(master=row, file=MARK48)        # keep a reference, or Tk drops the image
        ttk.Label(row, image=row.mark).pack(side='left', padx=(0, 12))
    words = ttk.Frame(row); words.pack(side='left')
    top = ttk.Frame(words); top.pack(anchor='w')
    wordmark(top).pack(side='left')
    ttk.Label(top, text=version, font='TkFixedFont', foreground=MUTED).pack(side='left', padx=(10, 0), pady=(6, 0))
    ttk.Label(words, text=NAME, foreground=SECONDARY).pack(anchor='w')
    return row


def switch(parent, variable, options, command):
    """A row of joined toggle buttons, one per (value, label); `command` gets the value chosen."""
    row = ttk.Frame(parent)
    for value, label in options:
        ttk.Radiobutton(row, text=label, value=value, variable=variable, style='Toolbutton',
                        command=lambda: command(variable.get())).pack(side='left')
    return row


use('light')
