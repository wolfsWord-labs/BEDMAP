# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""The plan report: one self-contained HTML file per plan (no internet connection or extra software needed to open it).

  summary      plan, profile, BED constants, delivery order and pauses, BEDROCK check, flags, the check against
               the TPS's RTDOSE when there is one
  structures   dose and BED statistics per structure
  histograms   cumulative dose-volume and BED-volume histograms; a cursor moved with the slider, the arrow keys or the
               mouse reads off every shown structure at one dose (or BED); structures can be hidden; volume in % or cm3;
               the chart is saved as SVG (vector) and the curves as CSV
"""
import html
import json
import math

from .bed import DEFAULTS as BED_DEFAULTS
from .files import SFED_LEVELS

TEXT = {
    'en': dict(title='BEDMAP plan report', plan='Plan', profile='Single-beam profile', constants='BED constants',
               order='Delivery order', pauses='Pause model', bedrock='BEDROCK check',
               v12='V12 Gy, all / outside the targets', vsfed='V(SFED ≥ {lv} Gy), all / outside the targets', flags='Flags', none='none',
               check='Check against the TPS RTDOSE', structures='Structures', histograms='Histograms',
               dose='Dose', bed='BED', volumePct='% volume', volumeCc='cm³', at='at',
               saveSvg='Save chart (SVG)', saveCsv='Save curves (CSV)', structure='Structure', role='Role', roles=dict(target='target', oar='organ at risk', skull='skull', other='not defined'), contour='Contour (cm³)',
               notDevice='Research use only. Not a medical device; not for clinical decisions.', generated='Generated',
               bedNote='Gy<sub>{ab:g}</sub>: BED for alpha/beta = {ab:g} Gy; not physical dose.', all='all',
               keys='Slider, value box, arrow keys (Shift: x10) or a click on the chart.', voxels='voxels', instant='at once',
               bands='|E − G| / G, median: {b50:.2f} / {b25:.2f} / {b10:.2f} % (where G > 50 / 25 / 10 % of its maximum)',
               dice='Dice of the 50 % isodose: {dice:.3f}; best single scale factor {k:.4f}',
               shift='Dice as an equivalent shift: {s:.2f} mm (a sphere of the 50 % isodose volume, {v:.2f} cm³, moved by this much has the same Dice)',
               reference='The same check with the profile {p} (the default profile in the form of the TPS\'s exported doses), for comparison:',
               tail='Full check down to {f:g} % of the maximum, per level band (a stress test of the engine; not for clinical '
                    'work). Gamma pass rates in %, global / local.',
               band='Band (% of max)', medianDiff='(E − G) / G, median %',
               rxTitle='BED on the prescription isodose', rxTarget='Target', rxDose='Rx (Gy)', rxArea='Surface (cm²)',
               rxPoints='Points', rxSpread='Spread (P95 − P5) / P50', rxGap='Mean BED / BED of the mean dose',
               rxNote='The voxel BED where the dose of the course equals the prescription, sampled by area: the same physical '
                      'dose, a different BED where the shots give it in other shares and at other times. {whole}',
               rxWhole='No target structure: the whole prescription surface of the plan.'),
    'tr': dict(title='BEDMAP plan raporu', plan='Plan', profile='Tek ışın profili', constants='BED sabitleri',
               order='Uygulama sırası', pauses='Boşluk modeli', bedrock='BEDROCK kontrolü',
               v12='V12 Gy, tümü / hedef dışı', vsfed='V(SFED ≥ {lv} Gy), tümü / hedef dışı', flags='Uyarılar', none='yok',
               check='TPS RTDOSE ile karşılaştırma', structures='Yapılar', histograms='Histogramlar',
               dose='Doz', bed='BED', volumePct='% hacim', volumeCc='cm³', at='değerinde',
               saveSvg='Grafiği kaydet (SVG)', saveCsv='Eğrileri kaydet (CSV)', structure='Yapı', role='Tanım', roles=dict(target='hedef', oar='risk organı', skull='kafatası', other='tanımsız'), contour='Kontur (cm³)',
               notDevice='Yalnız araştırma içindir. Tıbbi cihaz değildir; klinik karar için kullanılmaz.', generated='Oluşturulma',
               bedNote='Gy<sub>{ab:g}</sub>: alfa/beta = {ab:g} Gy ile hesaplanan BED; fiziksel doz değildir.', all='hepsi',
               keys='Sürgü, değer kutusu, ok tuşları (Shift: x10) ya da grafiğe tıklama.', voxels='voksel', instant='anlık',
               bands='|E − G| / G medyanı: {b50:.2f} / {b25:.2f} / {b10:.2f} % (G, maksimumunun %50 / %25 / %10\'undan büyük)',
               dice='%50 izodoz Dice: {dice:.3f}; en iyi tek ölçek çarpanı {k:.4f}',
               shift='Dice eşdeğer kayması: {s:.2f} mm (%50 izodoz hacmindeki ({v:.2f} cm³) bir küre bu kadar kaydırılınca aynı Dice değerini verir)',
               reference='Aynı kontrol, {p} profiliyle (varsayılan profil, TPS\'nin dışa aktardığı dozların biçiminde), karşılaştırma için:',
               tail='En yüksek dozun %{f:g}\'ine kadar tam kontrol, doz bandı başına (motorun stres testi; klinik çalışma için '
                    'değildir). Gamma geçme oranları %, global / yerel.',
               band='Bant (% en yüksek)', medianDiff='(E − G) / G, medyan %',
               rxTitle='Reçete izodozunda BED', rxTarget='Hedef', rxDose='Reçete (Gy)', rxArea='Yüzey (cm²)',
               rxPoints='Nokta', rxSpread='Yayılım (P95 − P5) / P50', rxGap='Ortalama BED / ortalama dozun BED’i',
               rxNote='Toplam dozun reçeteye eşit olduğu yüzeyde, alana göre örneklenmiş voksel BED’i: fiziksel doz aynı, '
                      'atışların payı ve zamanı farklı olduğu için BED farklı. {whole}',
               rxWhole='Hedef yapısı tanımlı değil: planın bütün reçete yüzeyi.'),
}


def csvField(text):
    """A CSV field: quoted when the text holds a comma, a quote or a line break (structure names can)."""
    text = str(text)
    return '"' + text.replace('"', '""') + '"' if any(c in text for c in ',"\r\n') else text


def curves(values, voxelMm3, points=400):
    """Cumulative histogram of `values` on `points` levels from 0 to the maximum: (levels, volume cm3).  `voxelMm3`
    is one volume for all values or one per value (values from two grids)."""
    import numpy as np
    v = np.asarray(values, float)
    w = np.broadcast_to(np.asarray(voxelMm3, float), v.shape)
    order = np.argsort(v)
    v, w = v[order], w[order]
    after = np.concatenate([np.cumsum(w[::-1])[::-1], [0.0]])     # volume at or above each sorted value
    top = float(v[-1]) if len(v) else 0.0
    levels = np.linspace(0.0, top, points)
    above = after[np.searchsorted(v, levels, side='left')]
    return [round(float(x), 4) for x in levels], [round(float(a / 1000.0), 5) for a in above]


def dvhLines(label, metric, values, voxelMm3, levels=200):
    """The dvh.csv rows of one structure and metric: the volume (mm3) at or above each of `levels` levels from 0 up to
    the maximum (the maximum itself left out), from one sort of the values (as curves)."""
    import numpy as np
    edges = np.linspace(0, np.asarray(values).max(), levels + 1)[:-1]          # the maximum in the values' own precision
    v = np.asarray(values, float)
    w = np.broadcast_to(np.asarray(voxelMm3, float), v.shape)
    order = np.argsort(v, kind='stable')
    v, w = v[order], w[order]
    after = np.concatenate([np.cumsum(w[::-1])[::-1], [0.0]])     # volume at or above each sorted value
    return [f'{csvField(label)},{metric},{e:.4f},{a:.5f}' for e, a in zip(edges, after[np.searchsorted(v, edges, side='left')])]


def finite(o):
    """o with NaN and infinities as None: the page reads its data with JSON.parse, which takes no NaN (a skull from the
    SSI has no contour volume)."""
    if isinstance(o, float):
        return o if math.isfinite(o) else None
    if isinstance(o, dict):
        return {k: finite(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [finite(v) for v in o]
    return o


def write(path, summary, structures, histograms, language='en'):
    """structures: rows of structures.csv; histograms: {name: {'dose': (x, cc), 'bed': (x, cc), 'contourCc': float}}."""
    t = TEXT.get(language, TEXT['en'])
    s = summary
    check = s.get('check')
    from . import structColours                       # the curves in their slots' colours, as in the GUI
    slots = s.get('structureSlots') or {}
    data = dict(t=t, ab=s.get('settings', {}).get('alphaBeta', BED_DEFAULTS['alphaBeta']), plan=s.get('plan', ''), histograms=histograms,
                colours={n: structColours.colour(slots.get(n), s.get('structColours')) for n in histograms if slots.get(n)})
    rows = ''.join(
        '<tr>' + ''.join(f'<td>{html.escape(str(v))}</td>' for v in (
            r['structure'], t['roles'].get(r.get('role', ''), r.get('role', '')), f"{r['voxels']}", f"{r['contourMm3'] / 1000:.3f}", f"{r['Dmin']:.2f}", f"{r['Dmean']:.2f}",
            f"{r['Dmax']:.2f}", f"{r['D98']:.2f}", f"{r['D2']:.2f}", f"{r['V12mm3'] / 1000:.3f}", f"{r['BEDmin']:.1f}",
            f"{r['BEDmean']:.1f}", f"{r['BEDmax']:.1f}", f"{r.get('SFEDmin', float('nan')):.2f}", f"{r.get('SFEDmean', float('nan')):.2f}",
            f"{r.get('SFEDmax', float('nan')):.2f}", f"{r['protraction']:.3f}")) + '</tr>' for r in structures)
    checkHtml = ''
    if check:
        b = {str(k): v for k, v in check['bands'].items()}
        g = ''.join(f'<li>gamma {html.escape(k)}: {100 * v["passRate"]:.1f} %</li>' for k, v in check.get('gamma', {}).items())
        checkHtml = (f"<h2>{t['check']}</h2><ul><li>"
                     + html.escape(t['bands'].format(b50=100 * b['0.5'], b25=100 * b['0.25'], b10=100 * b['0.1']))
                     + '</li><li>' + html.escape(t['dice'].format(dice=check['dice50'], k=check['bestScalar']))
                     + ('</li><li>' + html.escape(t['shift'].format(s=check['diceShiftMm'], v=check['v50Mm3'] / 1000)) if 'diceShiftMm' in check else '')
                     + f'</li>{g}</ul>')
        tail = check.get('tail')
        if tail:
            crit = list(check.get('gamma', {}))
            head = ''.join(f'<th>{html.escape(x)}</th>' for x in [t['band'], t['voxels'], t['medianDiff']] + [f'gamma {k}' for k in crit])
            body = ''
            for band, v in tail['bands'].items():
                cells = [band, f"{v['n']}", f"{v['medianPct']:+.2f}"]
                for k in crit:
                    gk = check['gamma'][k]
                    cells.append(f"{100 * gk['bands'][band]:.1f} / {100 * gk['local']['bands'][band]:.1f}" if 'bands' in gk else '')
                body += '<tr>' + ''.join(f'<td>{html.escape(x)}</td>' for x in cells) + '</tr>'
            checkHtml += f"<p>{html.escape(t['tail'].format(f=tail['floorPct']))}</p><table><tr>{head}</tr>{body}</table>"
        ref = s.get('checkReference')
        if ref and ref.get('check'):
            rc = ref['check']; rb = {str(k): v for k, v in rc['bands'].items()}
            rg = ''.join(f'<li>gamma {html.escape(k)}: {100 * v["passRate"]:.1f} %</li>' for k, v in rc.get('gamma', {}).items())
            checkHtml += (f"<p>{html.escape(t['reference'].format(p=ref['profile']))}</p><ul><li>"
                          + html.escape(t['bands'].format(b50=100 * rb['0.5'], b25=100 * rb['0.25'], b10=100 * rb['0.1']))
                          + '</li><li>' + html.escape(t['dice'].format(dice=rc['dice50'], k=rc['bestScalar'])) + f'</li>{rg}</ul>')
    rxHtml = ''
    if s.get('rxSurface'):
        gy = f"Gy<sub>{data['ab']:g}</sub>"
        rhead = ''.join(f'<th>{h}</th>' for h in (t['rxTarget'], t['rxDose'], t['rxArea'], t['rxPoints'], f'BED P5 ({gy})',
                                                   f'BED P50 ({gy})', f'BED P95 ({gy})', t['rxSpread'], t['rxGap']))
        rbody = ''.join('<tr>' + ''.join(f'<td>{html.escape(v)}</td>' for v in (
            str(r['target']), f"{r['rxGy']:g}", f"{r['areaMm2'] / 100:.2f}", f"{r['points']}", f"{r['bedP5']:.1f}",
            f"{r['bedMedian']:.1f}", f"{r['bedP95']:.1f}", f"{r['spreadPct']:.1f} %", f"{r['meanGapPct']:+.1f} %")) + '</tr>'
            for r in s['rxSurface'])
        whole = t['rxWhole'] if any(r.get('wholeSurface') for r in s['rxSurface']) else ''
        rxHtml = (f"<h2>{t['rxTitle']}</h2><div class=\"scroll\"><table class=\"num\"><thead><tr>{rhead}</tr></thead>"
                  f"<tbody>{rbody}</tbody></table></div><p class=\"muted\">{html.escape(t['rxNote'].format(whole=whole).strip())}</p>")
    flags = ''.join(f'<li>{html.escape(f)}</li>' for f in s.get('flags', [])) or f"<li>{t['none']}</li>"
    const = s.get('settings', {})
    gyAb = f"Gy<sub>{data['ab']:g}</sub>"
    page = PAGE.format(
        lang=language, title=t['title'], plan=html.escape(s.get('plan', '')), notDevice=t['notDevice'],
        info=''.join(f'<tr><th>{k}</th><td>{html.escape(str(v))}</td></tr>' for k, v in (
            (t['plan'], s.get('plan', '')), (t['profile'], f"{s.get('profile', '')} ({s.get('profileSha', '')})"),
            (t['constants'], ', '.join(f'{k} {v:g}' for k, v in const.items())),
            (t['order'], s.get('order', '')), (t['pauses'], f"{s.get('pauseModel', '')}, {s.get('intervalSeconds', '')} s"),
            (t['bedrock'], s.get('bedrock', '')),
            *[(t['v12'], f"{s['V12totalMm3'] / 1000:.3f} / {s['V12minusTargetsMm3'] / 1000:.3f} cm³")] * ('V12totalMm3' in s),
            *[(t['vsfed'].format(lv=lv), f"{s[f'Vsfed{lv}totalMm3'] / 1000:.3f} / {s[f'Vsfed{lv}minusTargetsMm3'] / 1000:.3f} cm³")
              for lv in SFED_LEVELS if f'Vsfed{lv}totalMm3' in s],
            (t['generated'], s.get('generated', '')))),
        flagsTitle=t['flags'], flags=flags, check=checkHtml, structuresTitle=t['structures'],
        head=''.join(f'<th>{h}</th>' for h in (t['structure'], t['role'], t['voxels'], t['contour'], 'Dmin', 'Dmean', 'Dmax', 'D98', 'D2',
                                                  'V12 (cm³)', f'BEDmin ({gyAb})', f'BEDmean ({gyAb})', f'BEDmax ({gyAb})',
                                                  'SFEDmin (Gy)', 'SFEDmean (Gy)', 'SFEDmax (Gy)',
                                                  f"BED / BED ({t['instant']})")),
        rows=rows, rx=rxHtml, histTitle=t['histograms'], bedNote=t['bedNote'].format(ab=data['ab']),
        data=json.dumps(finite(data), ensure_ascii=False, allow_nan=False).replace('</', '<\\/'))
    with open(path, 'w', encoding='utf-8') as f:
        f.write(page)
    return path


PAGE = """<!doctype html>
<html lang="{lang}"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title}: {plan}</title>
<style>
:root {{ --fg:#1d1d1f; --muted:#6b6b70; --line:#d9d9de; --bg:#fff; --panel:#f6f6f8; --accent:#0b5cad; }}
body {{ font: 14px/1.45 -apple-system, "Segoe UI", Roboto, Arial, sans-serif; color: var(--fg); background: var(--bg);
       margin: 0 auto; max-width: 1180px; padding: 20px 16px 40px; }}
h1 {{ font-size: 22px; margin: 0 0 4px; }} h2 {{ font-size: 16px; margin: 26px 0 8px; }}
.warn {{ color: #a00; margin: 2px 0 14px; }}
table {{ border-collapse: collapse; }} th, td {{ padding: 4px 8px; border-bottom: 1px solid var(--line); text-align: left; }}
table.info th {{ color: var(--muted); font-weight: normal; padding-right: 18px; }}
table.num td:not(:first-child), table.num th:not(:first-child) {{ text-align: right; }}
.scroll {{ overflow-x: auto; }}
.panel {{ background: var(--panel); border: 1px solid var(--line); border-radius: 8px; padding: 12px; }}
.controls {{ display: flex; flex-wrap: wrap; gap: 14px; align-items: center; margin-bottom: 8px; }}
.controls label {{ white-space: nowrap; }} .seg button {{ border: 1px solid var(--line); background: #fff; padding: 4px 10px;
  cursor: pointer; }} .seg button.on {{ background: var(--accent); color: #fff; border-color: var(--accent); }}
.legend {{ display: flex; flex-wrap: wrap; gap: 4px 14px; margin: 6px 0; }}
.legend label {{ cursor: pointer; }} .sw {{ display: inline-block; width: 14px; height: 3px; vertical-align: middle; margin-right: 5px; }}
#chart {{ width: 100%; height: auto; background: #fff; border: 1px solid var(--line); border-radius: 6px; cursor: crosshair; }}
.cursorbar {{ display: flex; align-items: center; gap: 8px; }} #slider {{ flex: 1; }}
#value {{ width: 6em; font: inherit; padding: 2px 4px; }} .readout td {{ padding: 2px 10px; }} .muted {{ color: var(--muted); }}
button.act {{ border: 1px solid var(--accent); color: var(--accent); background: #fff; padding: 5px 12px; border-radius: 5px; cursor: pointer; }}
</style></head><body>
<h1>{title}</h1><div class="warn">{notDevice}</div>
<table class="info">{info}</table>
<h2>{flagsTitle}</h2><ul>{flags}</ul>
{check}
<h2>{structuresTitle}</h2><div class="scroll"><table class="num"><thead><tr>{head}</tr></thead><tbody>{rows}</tbody></table></div>
{rx}
<h2>{histTitle}</h2>
<div class="panel">
 <div class="controls">
  <span class="seg" id="metric"></span><span class="seg" id="units"></span>
  <button class="act" id="svg"></button><button class="act" id="csv"></button>
 </div>
 <div class="legend" id="legend"></div>
 <svg id="chart" viewBox="0 0 900 470" xmlns="http://www.w3.org/2000/svg"></svg>
 <div class="cursorbar"><input type="range" id="slider" min="0" max="1000" value="400">
  <input type="text" id="value" inputmode="decimal" autocomplete="off"> <span id="unit"></span></div>
 <div class="muted" id="keys"></div>
 <table class="readout num" id="readout"></table>
 <p class="muted" id="bednote">{bedNote}</p>
</div>
<script id="data" type="application/json">{data}</script>
<script>
(function () {{
  const D = JSON.parse(document.getElementById('data').textContent), T = D.t, H = D.histograms;
  const names = Object.keys(H);
  const COLORS = ['#0b5cad','#d1495b','#2e933c','#edae49','#7b2cbf','#00798c','#f18f01','#6c757d','#c2185b','#4e342e'];
  const colourOf = (n, i) => (D.colours || {{}})[n] || COLORS[i % COLORS.length];
  const state = {{ metric: 'dose', units: 'pct', shown: new Set(names), x: null }};
  const W = 900, Hh = 470, m = {{ l: 64, r: 18, t: 16, b: 46 }};
  const svg = document.getElementById('chart'), NS = 'http://www.w3.org/2000/svg';
  const el = (tag, attrs, parent) => {{ const e = document.createElementNS(NS, tag);
    for (const k in attrs) e.setAttribute(k, attrs[k]); (parent || svg).appendChild(e); return e; }};
  function seg(id, items, key) {{
    const box = document.getElementById(id); box.innerHTML = '';
    for (const [v, label] of items) {{ const b = document.createElement('button'); b.innerHTML = label;
      b.className = state[key] === v ? 'on' : ''; b.onclick = () => {{ state[key] = v; if (key === 'metric') state.x = null; draw(); }};
      box.appendChild(b); }}
  }}
  function curve(n) {{ const c = H[n][state.metric];
    return {{ x: c[0], y: state.units === 'pct' ? c[1].map(v => 100 * v / c[1][0]) : c[1] }}; }}
  function interp(c, x) {{ const xs = c.x, ys = c.y; if (x <= xs[0]) return ys[0]; if (x >= xs[xs.length - 1]) return 0;
    let lo = 0, hi = xs.length - 1; while (hi - lo > 1) {{ const mid = (lo + hi) >> 1; if (xs[mid] <= x) lo = mid; else hi = mid; }}
    const f = (x - xs[lo]) / (xs[hi] - xs[lo]); return ys[lo] + f * (ys[hi] - ys[lo]); }}
  function quantity(node, before, after) {{
    // "<before>Gy<after>" for dose; for BED the alpha/beta as a subscript of the unit: "<before>Gy_2.47<after>"
    node.textContent = before + 'Gy';
    if (state.metric === 'bed') {{ const sub = document.createElementNS(NS, 'tspan'); sub.setAttribute('baseline-shift', 'sub');
      sub.setAttribute('font-size', '75%'); sub.textContent = D.ab; node.appendChild(sub); }}
    if (after) {{ const t = document.createElementNS(NS, 'tspan'); t.textContent = after; node.appendChild(t); }}
    return node;
  }}
  const unitHtml = () => state.metric === 'bed' ? 'Gy<sub>' + D.ab + '</sub>' : 'Gy';
  const qName = () => state.metric === 'dose' ? T.dose : state.metric === 'bed' ? 'BED' : 'SFED';
  function nice(max) {{ const p = Math.pow(10, Math.floor(Math.log10(max))), r = max / p;
    const step = (r <= 2 ? 0.25 : r <= 5 ? 0.5 : 1) * p; return {{ step, top: Math.ceil(max / step) * step }}; }}
  function draw() {{
    seg('metric', [['dose', T.dose + ' (Gy)'], ['bed', 'BED (Gy<sub>' + D.ab + '</sub>)'], ['sfed', 'SFED (Gy)']], 'metric');
    seg('units', [['pct', T.volumePct], ['cc', T.volumeCc]], 'units');
    const shown = names.filter(n => state.shown.has(n));
    let xmax = 0, ymax = state.units === 'pct' ? 100 : 0;
    for (const n of shown) {{ const c = curve(n); xmax = Math.max(xmax, c.x[c.x.length - 1]); if (state.units === 'cc') ymax = Math.max(ymax, c.y[0]); }}
    xmax = xmax || 1; ymax = ymax || 1;
    const X = nice(xmax), Y = state.units === 'pct' ? {{ step: 10, top: 100 }} : nice(ymax);
    const sx = v => m.l + (W - m.l - m.r) * v / X.top, sy = v => Hh - m.b - (Hh - m.t - m.b) * v / Y.top;
    if (state.x === null) state.x = X.top * 0.4;
    svg.innerHTML = '';
    svg.setAttribute('font-family', 'Segoe UI, Roboto, Arial, sans-serif');
    el('rect', {{ x: 0, y: 0, width: W, height: Hh, fill: '#fff' }});
    for (let v = 0; v <= X.top + 1e-9; v += X.step) {{ el('line', {{ x1: sx(v), x2: sx(v), y1: m.t, y2: Hh - m.b, stroke: '#ececf0' }});
      el('text', {{ x: sx(v), y: Hh - m.b + 18, 'text-anchor': 'middle', 'font-size': 12, fill: '#444' }}).textContent = +v.toFixed(2); }}
    for (let v = 0; v <= Y.top + 1e-9; v += Y.step) {{ el('line', {{ x1: m.l, x2: W - m.r, y1: sy(v), y2: sy(v), stroke: '#ececf0' }});
      el('text', {{ x: m.l - 8, y: sy(v) + 4, 'text-anchor': 'end', 'font-size': 12, fill: '#444' }}).textContent = +v.toFixed(3); }}
    el('rect', {{ x: m.l, y: m.t, width: W - m.l - m.r, height: Hh - m.t - m.b, fill: 'none', stroke: '#999' }});
    quantity(el('text', {{ x: (m.l + W - m.r) / 2, y: Hh - 8, 'text-anchor': 'middle', 'font-size': 13 }}),
             qName() + ' (', ')');
    el('text', {{ x: 16, y: (m.t + Hh - m.b) / 2, 'text-anchor': 'middle', 'font-size': 13,
      transform: 'rotate(-90 16 ' + (m.t + Hh - m.b) / 2 + ')' }}).textContent = state.units === 'pct' ? T.volumePct : T.volumeCc;
    names.forEach((n, i) => {{ if (!state.shown.has(n)) return; const c = curve(n);
      el('polyline', {{ points: c.x.map((x, k) => sx(x).toFixed(1) + ',' + sy(c.y[k]).toFixed(1)).join(' '), fill: 'none',
        stroke: colourOf(n, i), 'stroke-width': 2 }}); }});
    const cx = sx(Math.min(state.x, X.top));
    el('line', {{ x1: cx, x2: cx, y1: m.t, y2: Hh - m.b, stroke: '#111', 'stroke-dasharray': '4 3' }});
    quantity(el('text', {{ x: cx + 4, y: m.t + 14, 'font-size': 12 }}), state.x.toFixed(2) + ' ', '');
    const ro = document.getElementById('readout');
    const qHtml = qName() + ' (' + unitHtml() + ')';
    ro.innerHTML = '<tr><th>' + T.structure + '</th><th>' + qHtml + '</th><th>' + T.volumePct + '</th><th>' + T.volumeCc + '</th></tr>';
    names.forEach((n, i) => {{ if (!state.shown.has(n)) return; const c = H[n][state.metric];
      const cc = interp({{ x: c[0], y: c[1] }}, state.x), pct = 100 * cc / (c[1][0] || 1);
      el('circle', {{ cx: cx, cy: sy(state.units === 'pct' ? pct : cc), r: 3.5, fill: colourOf(n, i) }});
      ro.insertAdjacentHTML('beforeend', '<tr><td><span class="sw" style="background:' + colourOf(n, i) + '"></span>' +
        n.replace(/&/g, '&amp;').replace(/</g, '&lt;') + '</td><td>' + state.x.toFixed(2) + '</td><td>' + pct.toFixed(1) + '</td><td>' +
        cc.toFixed(3) + '</td></tr>'); }});
    const sl = document.getElementById('slider'); sl.max = 1000; sl.value = Math.round(1000 * state.x / X.top);
    sl.oninput = () => {{ state.x = X.top * sl.value / 1000; draw(); }};
    const box = document.getElementById('value');
    if (document.activeElement !== box) box.value = state.x.toFixed(2);
    document.getElementById('unit').innerHTML = unitHtml();
    box.onchange = () => {{ const v = parseFloat(box.value.replace(',', '.'));
      if (isFinite(v)) {{ state.x = Math.max(0, Math.min(X.top, v)); box.value = state.x.toFixed(2); draw(); }} }};
    svg.onclick = ev => {{ const r = svg.getBoundingClientRect(), px = (ev.clientX - r.left) * W / r.width;
      state.x = Math.max(0, Math.min(X.top, (px - m.l) / (W - m.l - m.r) * X.top)); draw(); }};
    svg._xtop = X.top;
  }}
  function legend() {{
    const box = document.getElementById('legend'); box.innerHTML = '';
    names.forEach((n, i) => {{ const l = document.createElement('label'), cb = document.createElement('input');
      cb.type = 'checkbox'; cb.checked = state.shown.has(n);
      cb.onchange = () => {{ cb.checked ? state.shown.add(n) : state.shown.delete(n); draw(); }};
      l.appendChild(cb); l.insertAdjacentHTML('beforeend', '<span class="sw" style="background:' + colourOf(n, i) + '"></span>');
      l.appendChild(document.createTextNode(n)); box.appendChild(l); }});
  }}
  function save(name, text, type) {{ const a = document.createElement('a');
    a.href = URL.createObjectURL(new Blob([text], {{ type }})); a.download = name; a.click(); setTimeout(() => URL.revokeObjectURL(a.href), 1000); }}
  const base = (D.plan || 'plan').replace(/[^A-Za-z0-9_-]+/g, '_');
  document.getElementById('svg').textContent = T.saveSvg;
  document.getElementById('svg').onclick = () => save(base + '_' + state.metric + 'VH.svg',
    '<?xml version="1.0" encoding="UTF-8"?>\\n' + new XMLSerializer().serializeToString(svg), 'image/svg+xml');
  document.getElementById('csv').textContent = T.saveCsv;
  document.getElementById('csv').onclick = () => {{ let out = 'structure,metric,level,volume_cm3,volume_pct\\n';
    for (const n of names) for (const k of ['dose', 'bed', 'sfed']) {{ const c = H[n][k]; if (!c) continue;
      c[0].forEach((x, j) => out += '"' + n.replace(/"/g, '""') + '",' + k + ',' + x + ',' + c[1][j] + ',' + (100 * c[1][j] / (c[1][0] || 1)).toFixed(3) + '\\n'); }}
    save(base + '_histograms.csv', out, 'text/csv'); }};
  document.getElementById('keys').textContent = T.keys;
  document.addEventListener('keydown', ev => {{ if (!['ArrowLeft', 'ArrowRight'].includes(ev.key) || ev.target.tagName === 'INPUT') return;
    const step = (svg._xtop || 1) / 1000 * (ev.shiftKey ? 10 : 1);
    state.x = Math.max(0, Math.min(svg._xtop, state.x + (ev.key === 'ArrowRight' ? step : -step))); draw(); ev.preventDefault(); }});
  legend(); draw();
}})();
</script></body></html>
"""
