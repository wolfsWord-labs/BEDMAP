# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""A 3-D complex FFT on any GPU through WebGPU (wgpu, WGSL compute shaders), single precision.

Stockham's autosort FFT, axis by axis: a pass of radix r turns the r values x[q + s (p + k m)], k = 0 .. r - 1, of every
line into y[q + s (r p + j)] = w^(j p) sum_k x_k e^(-2 pi i j k / r), w = e^(-2 pi i / (r m)); the passes of an axis
leave the line in its natural order, no bit reversal.  Each pass reads one buffer and writes the other, so a pass
costs the memory it moves: a line is split into the fewest radices up to MAX_RADIX (192 = 16 x 12, 270 = 18 x 15,
405 = 27 x 15), each a small direct transform inside the shader; twice as fast as radix 4 (192^3: 2.4 ms against
4.4 ms on an RTX 3060).  The twiddle factors come from a table made in double precision (a GPU's own sin and cos are
not accurate enough).  Sizes: any product of factors up to MAX_RADIX per axis (nextFast gives the next product of 2, 3
and 5, as scipy.fft.next_fast_len(n, real=True)).  The inverse is not scaled (numpy's ifftn times the number of
elements).

A real input goes in as the real part; two real arrays of one shape go in as the real and the imaginary part of one
transform (their own transforms: (Z(k) +- conj Z(-k)) / 2, as bedmap/pksWgpu.py uses them).

    plan = wgpuFft.plan(shape)                 # kept per shape
    where = plan.encode(computePass, a, b)     # a -> ... -> the buffer returned (a or b), inside the caller's pass
    wgpuFft.fftn(x)                            # a numpy array through the GPU and back (tests)
"""
import functools

import numpy as np

WORKGROUP = 64
ROW = 32768 * WORKGROUP                       # invocations along x of a dispatch; more go to further rows (y)
MAX_RADIX = 32

_HEAD = """
struct P { stride: u32, s: u32, m: u32, twOff: u32, twStep: u32, count: u32, row: u32, sgn: f32 };
@group(0) @binding(0) var<uniform> p: P;
@group(0) @binding(1) var<storage, read> src: array<vec2<f32>>;
@group(0) @binding(2) var<storage, read_write> dst: array<vec2<f32>>;
@group(0) @binding(3) var<storage, read> tw: array<vec2<f32>>;

fn mul(a: vec2<f32>, b: vec2<f32>) -> vec2<f32> { return vec2<f32>(a.x * b.x - a.y * b.y, a.x * b.y + a.y * b.x); }
fn twid(k: u32) -> vec2<f32> { let t = tw[p.twOff + k * p.twStep]; return vec2<f32>(t.x, t.y * p.sgn); }

@compute @workgroup_size(64)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
    let g = gid.x + gid.y * p.row;
    if (g >= p.count) { return; }
    let lo = g % p.stride; let g1 = g / p.stride;
    let sm = p.s * p.m;
    let w = g1 % sm; let hi = g1 / sm;
    let q = w % p.s; let pp = w / p.s;
    let base = hi * (sm * RADIX * p.stride) + lo;
    let i0 = base + (q + p.s * pp) * p.stride;          // the inputs: i0 + k m s stride
    let di = p.m * p.s * p.stride;
    let o0 = base + (q + p.s * RADIX * pp) * p.stride;  // the outputs: o0 + j s stride
    let dout = p.s * p.stride;
"""


def _shader(r):
    """The WGSL of one pass of radix r."""
    body = [_HEAD.replace('RADIX', f'{r}u')]
    add = body.append
    for k in range(r):
        add(f'    let x{k} = src[i0 + {k}u * di];')
    if r == 2:
        add('    dst[o0] = x0 + x1;')
        add('    dst[o0 + dout] = mul(x0 - x1, twid(pp));')
    elif r == 4:
        add('    let a = x0 + x2; let b = x0 - x2; let c = x1 + x3; let e = x1 - x3;')
        add('    let d = vec2<f32>(e.y, -e.x) * p.sgn;')          # -i e (forward), +i e (inverse)
        add('    dst[o0] = a + c;')
        add('    dst[o0 + dout] = mul(b + d, twid(pp));')
        add('    dst[o0 + 2u * dout] = mul(a - c, twid(2u * pp));')
        add('    dst[o0 + 3u * dout] = mul(b - d, twid(3u * pp));')
    else:
        for k in range(1, r):                                     # e^(-2 pi i k / r), the sign of the direction
            ang = -2.0 * np.pi * k / r
            add(f'    let c{k} = vec2<f32>({np.cos(ang):.17g}, {np.sin(ang):.17g} * p.sgn);')
        add('    dst[o0] = ' + ' + '.join(f'x{k}' for k in range(r)) + ';')
        for j in range(1, r):
            terms = ['x0'] + [f'mul(x{k}, c{(j * k) % r})' if (j * k) % r else f'x{k}' for k in range(1, r)]
            add(f'    dst[o0 + {j}u * dout] = mul(' + ' + '.join(terms) + f', twid({j}u * pp));')
    add('}')
    return '\n'.join(body)


@functools.lru_cache(maxsize=None)
def _split(n):
    """n as the fewest factors of 2 .. MAX_RADIX (then the smallest sum of their squares: the work of the passes),
    largest first; None when n has a prime factor beyond MAX_RADIX."""
    if n == 1:
        return ()
    best = None
    for r in range(2, MAX_RADIX + 1):
        if n % r == 0:
            rest = _split(n // r)
            if rest is not None:
                cand = tuple(sorted((r,) + rest, reverse=True))
                if best is None or (len(cand), sum(c * c for c in cand)) < (len(best), sum(c * c for c in best)):
                    best = cand
    return best


def factors(n):
    """The radices of the passes of a line of n; ValueError when n has a prime factor beyond MAX_RADIX."""
    if int(n) < 1:
        raise ValueError(f'FFT size {n}')
    out = _split(int(n))
    if out is None:
        raise ValueError(f'FFT size {n}: a prime factor beyond {MAX_RADIX}')
    return list(out)


def nextFast(n):
    """The smallest product of 2, 3 and 5 that is >= n."""
    n = int(n)
    best = None
    p5 = 1
    while best is None or p5 < best:
        p35 = p5
        while best is None or p35 < best:
            v = p35
            while v < n:
                v *= 2
            if best is None or v < best:
                best = v
            p35 *= 3
        p5 *= 5
    return best


def dispatch(cp, count):
    """Dispatch `count` invocations of a shader that takes its index as gid.x + gid.y * ROW (workgroups of 64)."""
    groups = (int(count) + WORKGROUP - 1) // WORKGROUP
    gx = min(groups, ROW // WORKGROUP)
    cp.dispatch_workgroups(gx, (groups + gx - 1) // gx, 1)


class _Shared:
    """The pipelines (one per radix) and their bind group layout on a device."""

    def __init__(self, eng):
        wgpu = eng.wgpu
        self.eng = eng
        B = wgpu.BufferBindingType
        entry = lambda i, kind: {'binding': i, 'visibility': wgpu.ShaderStage.COMPUTE, 'buffer': {'type': kind}}
        self.layout = eng.device.create_bind_group_layout(entries=[
            entry(0, B.uniform), entry(1, B.read_only_storage), entry(2, B.storage), entry(3, B.read_only_storage)])
        self.pipelineLayout = eng.device.create_pipeline_layout(bind_group_layouts=[self.layout])
        self.pipelines = {}

    def pipeline(self, r):
        if r not in self.pipelines:
            module = self.eng.device.create_shader_module(code=_shader(r))
            self.pipelines[r] = self.eng.device.create_compute_pipeline(
                layout=self.pipelineLayout, compute={'module': module, 'entry_point': 'main'})
        return self.pipelines[r]


_SHARED, _PLANS = {}, {}


def _shared(eng):
    if id(eng) not in _SHARED:
        _SHARED[id(eng)] = (eng, _Shared(eng))
    return _SHARED[id(eng)][1]


class Plan:
    """The passes of a 3-D transform of `shape` (z, y, x; element (z, y, x) at (z ny + y) nx + x, a complex number as
    two float32)."""

    def __init__(self, eng, shape):
        self.eng, self.shape = eng, tuple(int(n) for n in shape)
        self.shared = _shared(eng)
        self.count = int(np.prod(self.shape))
        tables, offs = [], {}
        for n in sorted(set(self.shape)):
            offs[n] = sum(len(t) for t in tables)
            ang = -2.0 * np.pi * np.arange(n) / n
            tables.append(np.column_stack([np.cos(ang), np.sin(ang)]).astype(np.float32))
        self.tw = eng.buffer(np.concatenate(tables))
        self.passes = []                                     # (radix, uniform forward, uniform inverse)
        strides = (self.shape[1] * self.shape[2], self.shape[2], 1)
        for axis in (2, 1, 0):
            n, s = self.shape[axis], 1
            for r in factors(n):
                m = n // (s * r)
                per = self.count // r
                u = [eng.buffer(np.frombuffer(np.array([strides[axis], s, m, offs[n], s, per, ROW], np.uint32).tobytes()
                                              + np.array([sgn], np.float32).tobytes(), np.uint8), eng.wgpu.BufferUsage.UNIFORM)
                     for sgn in (1.0, -1.0)]
                self.passes.append((r, u[0], u[1], per))
                s *= r
        self.groups = {}

    def _groups(self, a, b, inverse):
        key = (a, b, bool(inverse))
        if key not in self.groups:
            while len(self.groups) >= 8:
                self.groups.pop(next(iter(self.groups)))
            dev, out, bufs = self.eng.device, [], (a, b)
            for i, (r, uf, ui, per) in enumerate(self.passes):
                out.append(dev.create_bind_group(layout=self.shared.layout, entries=[
                    {'binding': 0, 'resource': {'buffer': ui if inverse else uf}},
                    {'binding': 1, 'resource': {'buffer': bufs[i % 2]}},
                    {'binding': 2, 'resource': {'buffer': bufs[(i + 1) % 2]}},
                    {'binding': 3, 'resource': {'buffer': self.tw}}]))
            self.groups[key] = out
        return self.groups[key]

    def encode(self, cp, a, b, inverse=False):
        """The transform of buffer a (with b as the other buffer of every pass) added to the compute pass cp; the buffer
        that holds the result (a for an even number of passes).  Both hold at least 8 bytes per element."""
        groups = self._groups(a, b, inverse)
        for (r, _, _, per), group in zip(self.passes, groups):
            cp.set_pipeline(self.shared.pipeline(r)); cp.set_bind_group(0, group)
            dispatch(cp, per)
        return a if len(self.passes) % 2 == 0 else b

    def release(self):
        self.groups.clear()
        self.eng.release(self.tw, [(uf, ui) for _, uf, ui, _ in self.passes])


def plan(shape, eng=None):
    """The plan of `shape` on the engine's device (bedmap.wgpuEngine.engine() when None); a few kept."""
    if eng is None:
        from . import wgpuEngine
        eng = wgpuEngine.engine()
    key = (id(eng), tuple(int(n) for n in shape))
    if key not in _PLANS:
        while len(_PLANS) >= 12:
            _PLANS.pop(next(iter(_PLANS))).release()
        _PLANS[key] = Plan(eng, shape)
    return _PLANS[key]


def fftn(x, inverse=False, eng=None):
    """The 3-D transform of x (real or complex, made complex64) on the GPU, back as a numpy array; the inverse
    unscaled (numpy.fft.ifftn(x) * x.size)."""
    if eng is None:
        from . import wgpuEngine
        eng = wgpuEngine.engine()
    x = np.ascontiguousarray(x, np.complex64)
    if x.ndim != 3:
        raise ValueError('fftn: a 3-D array')
    wgpu = eng.wgpu
    usage = wgpu.BufferUsage.STORAGE | wgpu.BufferUsage.COPY_SRC | wgpu.BufferUsage.COPY_DST
    a = eng.device.create_buffer_with_data(data=x.view(np.float32), usage=usage)
    b = eng.device.create_buffer(size=x.nbytes, usage=usage)
    pl = plan(x.shape, eng)
    enc = eng.device.create_command_encoder()
    cp = enc.begin_compute_pass()
    where = pl.encode(cp, a, b, inverse)
    cp.end()
    eng.device.queue.submit([enc.finish()])
    out = np.frombuffer(eng.device.queue.read_buffer(where), np.float32).view(np.complex64).reshape(x.shape).copy()
    pl.groups.clear()
    eng.release(a, b)
    return out
