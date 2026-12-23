# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""The voxel maps of a run folder (dose, bed, bed_t<n> of a session sum): each the whole grid flattened (its shape in
grid.json), written either as <name>.npy or, compact, as <name>.sparse.npz with the flat indices of the voxels that are
not +0 and their values.  Most of a grid holds no dose (the engine computes near the shots), so the compact form is a
small part of the full one.  load() gives the same array, bit for bit, from either form; tools/mapFiles.py turns the
maps of an output folder from one form into the other."""
import glob
import os

import numpy as np

SPARSE = '.sparse.npz'


def path(folder, name, sparse):
    return os.path.join(folder, name + (SPARSE if sparse else '.npy'))


def save(folder, name, values, sparse=True):
    """Write the map `name` (a flat array) into `folder` in the form asked for; the other form, if there, is removed."""
    v = np.asarray(values)
    if sparse:
        keep = np.flatnonzero((v != 0) | np.signbit(v))        # -0 and NaN kept as they are
        np.savez(path(folder, name, True), size=np.int64(v.size),
                 index=keep.astype(np.int32 if v.size < 2 ** 31 else np.int64), values=v[keep])
    else:
        np.save(path(folder, name, False), v)
    other = path(folder, name, not sparse)
    if os.path.exists(other):
        os.remove(other)


def exists(folder, name):
    return os.path.exists(path(folder, name, False)) or os.path.exists(path(folder, name, True))


def isSparse(folder, name):
    return os.path.exists(path(folder, name, True)) and not os.path.exists(path(folder, name, False))


def load(folder, name, mmap=True):
    """The map `name` of `folder` as the full flat array (a read-only memory map of a .npy when mmap), or None."""
    full = path(folder, name, False)
    if os.path.exists(full):
        return np.load(full, mmap_mode='r' if mmap else None)
    sparse = path(folder, name, True)
    if not os.path.exists(sparse):
        return None
    with np.load(sparse) as z:
        out = np.zeros(int(z['size']), z['values'].dtype)
        out[z['index']] = z['values']
    return out


def names(folder):
    """The maps of a run folder, by name."""
    found = {os.path.basename(f)[:-len(SPARSE)] for f in glob.glob(os.path.join(folder, '*' + SPARSE))}
    found |= {os.path.basename(f)[:-4] for f in glob.glob(os.path.join(folder, '*.npy'))
              if os.path.basename(f) not in ('shots.npy', 'shotIndex.npy', 'nearDose.npy', 'farShots.npy')}
    return sorted(found)


def convert(folder, sparse):
    """Every map of a run folder into one form (sparse or full); returns the names converted."""
    done = []
    for name in names(folder):
        if isSparse(folder, name) != sparse:
            save(folder, name, load(folder, name, mmap=False), sparse)
            done.append(name)
    return done
