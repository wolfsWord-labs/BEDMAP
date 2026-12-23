# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""Structure colours by slot: the skull, the SSI skull model, target 1, target 2 ..., organ at risk 1 ... and the
structures not defined have the same colour in every plan and everywhere (Slices and DVH tabs, the structure view, the
plan report).  A structure's slot is its place among the plan's targets (the target numbers of the Output tab), its
organs at risk or its structures not defined, in list order; left-out structures have none.

    setting structColours: {}            ({slot: '#rrggbb'}: the user's colours, the others as DEFAULTS)
    command line --structColour tgt1=#ff0000 --structColour oar2=#00ff00

Slots past the sixth of a kind take the colours of the first six again."""
import re

DEFAULTS = {'skull': '#a8a8a8', 'ssi': '#4fc3f7',
            'tgt1': '#ff3030', 'tgt2': '#ff9f1c', 'tgt3': '#e040fb', 'tgt4': '#ffc400', 'tgt5': '#ff6f91', 'tgt6': '#c62828',
            'oar1': '#00c853', 'oar2': '#2979ff', 'oar3': '#1de9b6', 'oar4': '#aeea00', 'oar5': '#7c4dff', 'oar6': '#00b8d4',
            'other1': '#f48fb1', 'other2': '#bcaaa4', 'other3': '#ce93d8', 'other4': '#ffab91', 'other5': '#80cbc4',
            'other6': '#b0bec5'}
PER_KIND = 6
HEX = re.compile(r'#[0-9a-fA-F]{6}')
SLOT = re.compile(r'(tgt|oar|other)(\d+)')


def slotsOf(items):
    """The slot of each structure (dicts with 'role' and the number the user gave: 'target' for a target, 'oar' for an
    organ at risk, if any), aligned with `items`: 'skull', 'tgt<n>', 'oar<n>', 'other<n>', None (left out)."""
    from .structures import targetNumbers
    out = [None] * len(items)
    for role, prefix in (('target', 'tgt'), ('oar', 'oar'), ('other', 'other')):
        idx = [i for i, it in enumerate(items) if it['role'] == role]
        for i, n in zip(idx, targetNumbers([items[i].get(role) if role in ('target', 'oar') else None for i in idx])):
            out[i] = f'{prefix}{n}'
    for i, it in enumerate(items):
        if it['role'] == 'skull':
            out[i] = 'skull'
    return out


def table(custom=None):
    """DEFAULTS with the user's colours (valid '#rrggbb' only)."""
    return dict(DEFAULTS, **{k: v.lower() for k, v in (custom or {}).items() if k in DEFAULTS and HEX.fullmatch(str(v))})


def colour(slot, custom=None):
    """The colour of a slot; a slot past the sixth of its kind: the one six before; no slot: the last 'other'."""
    t = table(custom)
    if slot in t:
        return t[slot]
    m = SLOT.fullmatch(slot or '')
    if m:
        return t[f'{m.group(1)}{(int(m.group(2)) - 1) % PER_KIND + 1}']
    return t[f'other{PER_KIND}']


def parse(text):
    """'SLOT=#rrggbb' (command line) -> (slot, colour)."""
    slot, _, c = str(text).partition('=')
    slot, c = slot.strip().lower(), c.strip()
    if slot not in DEFAULTS or not HEX.fullmatch(c):
        raise ValueError(f'--structColour {text!r}: SLOT=#rrggbb, SLOT one of {", ".join(DEFAULTS)}')
    return slot, c.lower()
