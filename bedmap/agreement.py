# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""DICOM RT agreement over many plans: how closely BEDMAP reproduces the exported RTDOSE and RTPLAN at one centre,
from the plans run so far.  It checks BEDMAP, not the plans.

Every plan run with the TPS-check profile (profiles.TPS_CHECK_PROFILE, 'physicsTps': the planning system's dose
imitated) carries a check against the
TPS RTDOSE (summary.json, 'check').  This module collects those checks from one or more output folders and writes
agreement.html and agreement.csv: medians, ranges, the trend over time and the plans to look at.  The set grows as plans are run.

Which runs count (so that trials left in an output folder do not lower the result):
  standard     profile 'physicsTps' as shipped (checked by the checksum of its numbers), RTDOSE grid, gamma 2 %/1 mm
               computed, reach and dose floor at their defaults; anything else is "not standard" and left out
  one per plan the same RTPLAN (SOPInstanceUID) in several runs or output folders counts once, the latest run
  excluded     plans the user leaves out on purpose (phantom, test or deliberately altered plans): unticked in the DICOM RT
               agreement tab or written in <output>/agreementExclude.json ({"<plan folder or RTPLAN UID>": "reason"})
Everything left out can be listed at the end of the report.  Plans beyond the review limits are flagged, never removed:
a low value is a finding to look at (frame, skull, calibration date, an unusual plan).  The limits are the constants in
LIMITS below; they do not follow the data (no limit is a percentile of the plans run).
"""
import csv
import html
import json
import math
import os
import re
import statistics
import time

from .files import SUM_KIND, failedRuns, readJson, runOrder, runSummaries, writeText
from . import __version__, profiles

TPS_CHECK_PROFILE = profiles.TPS_CHECK_PROFILE
STANDARD = dict(reach=30.0, doseFloor=1.0)          # numeric dose settings that change the comparison (notStandard: the others);
                                                    # planrun.SETTINGS' defaults (a test keeps them equal)
LIMITS = dict(gamma21=0.95, shiftMm=1.0, scale=0.03, frameMm=0.5)
EXCLUDE_FILE = 'agreementExclude.json'
MIN_PLANS = 10                                      # fewer plans: the summary is indicative only
ORDERS = ('analysed', 'treated')                    # plans sorted, and the trend drawn, by treatment or analysis date
TREND = ('gamma21', 'shiftMm', 'scale', 'band50')

METRICS = [  # key, format: pct = fraction shown in %, fN = N decimals
    ('gamma21', 'pct'), ('gamma31', 'pct'), ('dice50', 'f3'), ('shiftMm', 'f2'), ('scale', 'f4'),
    ('band50', 'pct'), ('band25', 'pct'), ('band10', 'pct'), ('focusPct', 'f2'), ('frameMm', 'f2')]
KIND = dict(METRICS)

TEXT = {
    'en': dict(
        title='BEDMAP: DICOM RT agreement', otherTitle='BEDMAP: DICOM RT comparison, profile {p}',
        notStandardProfile='Not the DICOM RT agreement: processed with a different profile ({p}), not physicsTps, the profile of the comparison with the TPS.',
        introOther="How closely BEDMAP {version} with the profile '{p}' agrees with the TPS RTDOSE, in the same "
                   "form as the DICOM RT agreement. This profile is not meant to reproduce the TPS; differences are expected.", gamma21='gamma 2 %/1 mm (%)', gamma31='gamma 3 %/1 mm (%)', dice50='Dice50',
        shiftMm='equivalent shift (mm)', scale='best scale factor', band50='|E − G| / G, G > 50 % (%)',
        band25='|E − G| / G, G > 25 % (%)', band10='|E − G| / G, G > 10 % (%)', focusPct='focus rate vs RTPLAN (%)',
        frameMm='isocentres reproduced (mm)', plan='plan', folder='folder', treated='treated', analysed='analysed',
        shots='shots', review='review', measure='measure', plans='plans', median='median', iqr='IQR', range='range',
        intro="How closely BEDMAP reproduces the exported RTDOSE and RTPLAN. It checks BEDMAP, not the plan. "
              "BEDMAP {version}, profile '{p}', the plans run so far. A measure of reproducing the TPS, not of the true dose. Research use only.",
        folders='Output folders', few='{n} plans: fewer than {m}, the summary is indicative only.',
        counts='<b>{n}</b> plans counted (one run per plan); {r} beyond a review limit. Left out: {x} excluded by the user, '
               '{o} runs not standard, {d} older runs of the same plans, {f} runs that failed (no result).',
        summary='Summary', units='E: BEDMAP dose, G: TPS RTDOSE.', trend='Trend', trendBy='by {o} date',

        slopeCi='slope per year {k} (95 % CI {lo} to {hi}, least squares); Theil-Sen {tk} ({tlo} to {thi})', plansTitle='Plans', limitsNote='Review limits, fixed in advance: {l}. '
        'A plan beyond a limit is shown, not removed.', limits='gamma 2 %/1 mm below {g} %, equivalent shift above {s} mm, '
        'best scale factor beyond ±{k} %, RTPLAN isocentres off by more than {f} mm',
        leftOut='Left out of the summary', flagExcluded='excluded', flagOther='not standard', flagOlder='older run',
        orderNote='Sorted by {o} date.', none='none', excludedHere='left out in the DICOM RT agreement tab',
        rv_gamma21='gamma 2 %/1 mm {v} % < {l} %', rv_shiftMm='shift {v} mm > {l} mm', rv_scale='scale {v} (beyond ±{l} %)',
        rv_frameMm='isocentres off by {v} mm'),
    'tr': dict(
        title='BEDMAP: DICOM RT uyumu', otherTitle='BEDMAP: DICOM RT karşılaştırması, {p} profili',
        notStandardProfile="DICOM RT uyumu değildir: farklı bir profil ({p}) ile işlenmiştir, TPS ile karşılaştırmanın profili physicsTps ile değil.",
        introOther="BEDMAP {version}, '{p}' profiliyle TPS RTDOSE'una ne kadar yakın; DICOM RT uyumuyla aynı biçimde. "
                   "Bu profil TPS'yi yeniden üretmek için değildir; fark beklenir.", gamma21='gamma 2 %/1 mm (%)', gamma31='gamma 3 %/1 mm (%)', dice50='Dice50',
        shiftMm='eşdeğer kayma (mm)', scale='en iyi ölçek çarpanı', band50='|E − G| / G, G > %50 (%)',
        band25='|E − G| / G, G > %25 (%)', band10='|E − G| / G, G > %10 (%)', focusPct='odak doz hızı / RTPLAN (%)',
        frameMm='izomerkez uyumu (mm)', plan='Plan', folder='klasör', treated='tedavi', analysed='analiz',
        shots='atış', review='inceleme', measure='ölçüt', plans='Plan sayısı', median='medyan', iqr='IQR', range='aralık',
        intro="BEDMAP'in dışa aktarılan RTDOSE ve RTPLAN'ı ne kadar yakından yeniden ürettiği. Planı değil, BEDMAP'i denetler. "
              "BEDMAP {version}, '{p}' profili, şimdiye kadar çalıştırılan planlar. Gerçek dozun değil, TPS'yi yeniden üretmenin ölçüsüdür. Yalnız araştırma içindir.",
        folders='Çıktı klasörleri', few='{n} plan: {m} altında, özet yalnız gösterge niteliğinde.',
        counts='<b>{n}</b> plan sayıldı (her plan bir kez); {r} tanesi bir inceleme sınırının ötesinde. Dışarıda kalan: '
               'kullanıcının dışladığı {x}, standart olmayan {o} çalıştırma, aynı planların {d} eski çalıştırması, başarısız '
               '{f} çalıştırma (sonuçsuz).',
        summary='Özet', units='E: BEDMAP dozu, G: TPS RTDOSE.', trend='Zamana göre eğilim', trendBy='{o} tarihine göre',

        slopeCi='yıllık eğim {k} (%95 GA {lo} ile {hi}, en küçük kareler); Theil-Sen {tk} ({tlo} ile {thi})', plansTitle='Planlar', limitsNote='Önceden sabitlenmiş inceleme sınırları: {l}. '
        'Sınırı aşan plan gösterilir, çıkarılmaz.', limits='gamma 2 %/1 mm %{g} altında, eşdeğer kayma {s} mm üstünde, '
        'en iyi ölçek çarpanı ±%{k} dışında, RTPLAN izomerkezleri {f} mm üstünde sapmış',
        leftOut='Özete girmeyenler', flagExcluded='dışlandı', flagOther='standart değil', flagOlder='eski çalıştırma',
        orderNote='{o} tarihine göre sıralı.', none='yok', excludedHere='DICOM RT uyumu sekmesinde dışlandı',
        rv_gamma21='gamma 2 %/1 mm %{v} < %{l}', rv_shiftMm='kayma {v} mm > {l} mm', rv_scale='ölçek {v} (±%{l} dışında)',
        rv_frameMm='izomerkez sapması {v} mm'),
}
ORDER_TEXT = {'en': dict(treated='treatment', analysed='analysis'), 'tr': dict(treated='Tedavi', analysed='Analiz')}


def text(language):
    return TEXT.get(language, TEXT['en'])


def profileSha(profile=TPS_CHECK_PROFILE):
    """Checksum of the shipped profile (profiles.digest, as summary.json stores it)."""
    return profiles.digest(profiles.load(profile).path)[:8]


def collect(outDirs):
    """Every finished plan run in the output folders: [dict(outDir, folder, res, mtime)]."""
    runs = []
    for out in outDirs:
        for d, p, res in runSummaries(out):
            runs.append(dict(outDir=out, folder=d, res=res, mtime=os.path.getmtime(p), order=runOrder(res, p)))
    return runs


def notStandard(res, sha):
    """Reasons why a run does not count (empty: it counts)."""
    why = []
    if res.get('profileSha') != sha:
        why.append(f"profile file changed (checksum {res.get('profileSha')}, shipped {sha})")
    if res.get('grid') != 'rtdose':
        why.append('no RTDOSE grid (no comparison)')
    if '2%/1mm' not in ((res.get('check') or {}).get('gamma') or {}):
        why.append('gamma 2 %/1 mm not computed')
    ds = res.get('doseSettings')
    if ds and ds.get('pksOutputFactors', 'own') != 'own':
        why.append("the published ring output factors (Yuan 2016) imposed on PKS (not the standard dose)")
    if ds and ds.get('buildup'):
        why.append('build-up below the skin on (not the standard dose)')
    if (res.get('doseSettings') or {}).get('pksRoiBoxes'):
        why.append('PKS ROI boxes on a 0.25 mm grid (not the standard dose)')
    if res.get('tablesUsed'):
        why.append(f"{', '.join(res['tablesUsed'])} from the tables beside the export in place of the archive's (setting tables 'use')")
    if ds and ds.get('tpsCoarseExport') is not None:
        why.append(f"the TPS export form set to {'coarse' if ds['tpsCoarseExport'] else 'fine'} (not read from the RTDOSE)")
    if ds and ds.get('skull', 'auto') != 'auto':
        why.append(f"skull set to {ds['skull']!r} (not auto)")
    if str(res.get('device') or '').startswith('CPU (fast'):
        why.append('the fast CPU mode (single precision, coarser skull entry)')
    for k, v in STANDARD.items():
        if ds and float(ds.get(k, v)) != v:
            why.append(f'{k} {ds[k]} (default {v})')
    return why


def identity(res):
    """The plan behind a run: its RTPLAN UID; without one, its date, shots and RTDOSE maximum."""
    if res.get('rtplanUid'):
        return res['rtplanUid']
    c = res.get('check') or {}
    return f"{res.get('treatmentDate')}|{res.get('nShots')}|{round(float((c.get('maxGy') or {}).get('rtdose', 0)), 3)}"


def metrics(res):
    c = res.get('check') or {}; b = c.get('bands') or {}; g = c.get('gamma') or {}
    return dict(gamma21=(g.get('2%/1mm') or {}).get('passRate'), gamma31=(g.get('3%/1mm') or {}).get('passRate'),
                dice50=c.get('dice50'), shiftMm=c.get('diceShiftMm'), scale=c.get('bestScalar'),
                band50=b.get('0.5'), band25=b.get('0.25'), band10=b.get('0.1'),
                focusPct=(res.get('focusVsRtplanPct') or {}).get('median'), frameMm=res.get('frameCheckMm'))


def review(m):
    """The review limits a plan is beyond: [(key, value text, limit text)]."""
    out = []
    if m['gamma21'] is not None and m['gamma21'] < LIMITS['gamma21']:
        out.append(('gamma21', f"{100 * m['gamma21']:.1f}", f"{100 * LIMITS['gamma21']:.0f}"))
    if m['shiftMm'] is not None and not m['shiftMm'] <= LIMITS['shiftMm']:       # NaN (Dice 0): beyond the limit
        out.append(('shiftMm', f"{m['shiftMm']:.2f}", f"{LIMITS['shiftMm']:g}"))
    if m['scale'] is not None and abs(m['scale'] - 1) > LIMITS['scale']:
        out.append(('scale', f"{m['scale']:.3f}", f"{100 * LIMITS['scale']:.0f}"))
    if m['frameMm'] is not None and m['frameMm'] > LIMITS['frameMm']:
        out.append(('frameMm', f"{m['frameMm']:.2f}", f"{LIMITS['frameMm']:g}"))
    return out


def reviewText(items, language='en'):
    t = text(language)
    return ' | '.join(t['rv_' + k].format(v=v, l=lim) for k, v, lim in items)


def loadExcluded(outDir):
    p = os.path.join(outDir, EXCLUDE_FILE)
    try:
        return readJson(p, encoding='utf-8')
    except (OSError, ValueError):
        return {}


def setExcludedMany(outDir, changes):
    """Leave plan folders of one output folder out of the summary or take them back in, [(folder, reason, uid)] written
    once: a reason leaves the folder out, None takes it back in (an exclusion of its RTPLAN UID written by hand goes
    too)."""
    ex = loadExcluded(outDir)
    for folder, reason, uid in changes:
        if reason:
            ex[folder] = reason
        else:
            ex.pop(folder, None)
            if uid:
                ex.pop(uid, None)
    from . import files
    with files.atomic(os.path.join(outDir, EXCLUDE_FILE), encoding='utf-8') as f:
        json.dump(ex, f, indent=1, ensure_ascii=False)


def analysed(run):
    """When the plan was analysed: the end of its run, else the report date, else the file time."""
    r = run['res']
    return r.get('finished') or r.get('generated') or time.strftime('%Y-%m-%d %H:%M', time.localtime(run['mtime']))


def gather(outDirs, profile=TPS_CHECK_PROFILE):
    """The plans of the DICOM RT agreement (runs of `profile`), each once (dicts with res, m, review, treated, analysed, excluded = reason or
    None), and the runs that do not count: not standard, older runs of a plan."""
    sha = profileSha(profile)
    excluded = {}                                     # folder names count in their own output folder, RTPLAN UIDs everywhere
    for out in outDirs:
        for k, v in loadExcluded(out).items():
            excluded[k if re.fullmatch(r'\d+(\.\d+){3,}', k) else (out, k)] = v
    plans, other, older = {}, [], []
    for r in sorted(collect(outDirs), key=lambda r: r['order'], reverse=True):
        res = r['res']
        if res.get('profile') != profile or res.get('kind') == SUM_KIND:
            continue
        r.update(treated=str(res.get('treatmentDate') or ''), analysed=analysed(r))
        why = notStandard(res, sha)
        if why:
            other.append(dict(r, why=why)); continue
        uid = identity(res)
        if uid in plans:
            older.append(dict(r, why=[f"older run of {plans[uid]['folder']}"])); continue
        m = metrics(res)
        plans[uid] = dict(r, m=m, review=review(m), excluded=excluded.get((r['outDir'], r['folder'])) or excluded.get(uid))
    return list(plans.values()), other, older


def ordered(rows, order='analysed'):
    return sorted(rows, key=lambda r: (r[order] or '9999', r['res']['plan']))


def stats(values):
    """Median, quartiles and range of the finite values; 'nan': how many values were not finite (a check that could
    not be computed, e.g. the equivalent shift of a plan with Dice 0), counted, not left out silently."""
    vals = [x for x in values if x is not None]
    v = sorted(x for x in vals if math.isfinite(x))
    nan = len(vals) - len(v)
    if not v:
        return dict(n=0, nan=nan, median=None, q1=None, q3=None, lo=None, hi=None) if nan else None
    q = statistics.quantiles(v, n=4, method='inclusive') if len(v) > 1 else [v[0]] * 3    # within the data
    return dict(n=len(v), nan=nan, median=statistics.median(v), q1=q[0], q3=q[2], lo=v[0], hi=v[-1])


def count(s):
    """The plans a statistic counts, with those whose value could not be computed."""
    return f"{s['n']} (+{s['nan']} n/a)" if s.get('nan') else str(s['n'])


def summary(rows):
    """[(key, stats)] over the plans not excluded."""
    used = [r for r in rows if not r['excluded']]
    return [(k, stats(r['m'][k] for r in used)) for k, _ in METRICS]


def fmt(v, kind):
    if v is None:
        return '-'
    return f'{100 * v:.1f}' if kind == 'pct' else f'{v:.{kind[1]}f}'


def year(date):
    """'YYYY-MM-DD[ HH:MM]' as a decimal year (None when it cannot be read)."""
    try:
        t = time.strptime(date[:16], '%Y-%m-%d %H:%M') if len(date) > 10 else time.strptime(date[:10], '%Y-%m-%d')
    except (TypeError, ValueError):
        return None
    return t.tm_year + (t.tm_yday - 1 + (t.tm_hour + t.tm_min / 60) / 24) / daysInYear(t.tm_year)


def daysInYear(year):
    return 366 if (year % 4 == 0 and year % 100 != 0) or year % 400 == 0 else 365


def trendLine(xs, ys):
    """Least-squares slope and intercept (None with fewer than 3 points or one date)."""
    if len(xs) < 3 or max(xs) - min(xs) < 1e-6:
        return None
    mx, my = statistics.fmean(xs), statistics.fmean(ys)
    sxx = sum((x - mx) ** 2 for x in xs)
    k = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
    return k, my - k * mx


def slopeStats(xs, ys):
    """The slope per year two ways, each with its 95 % confidence interval: least squares (t with n - 2 degrees of
    freedom) and Theil-Sen (the median of the pairwise slopes, robust to the odd outlier).  dict(ols=(k, lo, hi),
    theilSen=(k, lo, hi)); None with fewer than 3 points or one date."""
    line = trendLine(xs, ys)
    if line is None:
        return None
    import numpy as np
    from scipy import stats
    x, y = np.asarray(xs, float), np.asarray(ys, float)
    k, b = line
    n = len(x)
    se = float(np.sqrt(((y - (k * x + b)) ** 2).sum() / (n - 2) / ((x - x.mean()) ** 2).sum()))
    q = float(stats.t.ppf(0.975, n - 2))
    ts = stats.theilslopes(y, x, alpha=0.95)
    return dict(ols=(k, k - q * se, k + q * se), theilSen=(float(ts[0]), float(ts[2]), float(ts[3])))


def slopeText(t, xs, ys):
    s = slopeStats(xs, ys)
    if s is None:
        return ''
    f = lambda v: f'{v:+.3g}'                               # noqa: E731
    return t['slopeCi'].format(k=f(s['ols'][0]), lo=f(s['ols'][1]), hi=f(s['ols'][2]), tk=f(s['theilSen'][0]),
                               tlo=f(s['theilSen'][1]), thi=f(s['theilSen'][2]))


def outliers(pts, key, most=8):
    """Indices of the points worth a name on the chart: beyond a review limit, or more than 3 robust standard deviations
    (1.4826 x the median absolute deviation) from the median; the farthest first, at most `most`."""
    ys = [p[1] for p in pts]
    if not ys:
        return []
    med = statistics.median(ys)
    mad = 1.4826 * statistics.median([abs(y - med) for y in ys])
    lims = limitLines(key)

    def beyond(y):
        if key == 'gamma21':
            return y < lims[0]
        if key == 'scale':
            return not lims[0] <= y <= lims[1]
        return bool(lims) and y > lims[0]
    far = [i for i, y in enumerate(ys) if beyond(y) or (mad > 0 and abs(y - med) > 3 * mad)]
    return sorted(far, key=lambda i: -abs(ys[i] - med))[:most]


def points(rows, key, order):
    """(x in decimal years, y in display units, plan) of the plans not excluded."""
    scale = 100 if KIND[key] == 'pct' else 1
    out = []
    for r in rows:
        x = year(r[order]); y = r['m'][key]
        if not r['excluded'] and x is not None and y is not None and y == y and abs(y) != float('inf'):   # no NaN
            out.append((x, y * scale, r['res']['plan']))
    return out


def limitLines(key):
    if key == 'gamma21':
        return [100 * LIMITS['gamma21']]
    if key == 'shiftMm':
        return [LIMITS['shiftMm']]
    if key == 'scale':
        return [1 - LIMITS['scale'], 1 + LIMITS['scale']]
    return []


def svgTrend(rows, key, order, language):
    """A small scatter chart (inline SVG) of one measure against the treatment or analysis date, with its LS line."""
    t = text(language)
    pts = points(rows, key, order)
    if not pts:
        return ''
    W, H, L, R, T, B = 420, 180, 46, 10, 10, 26
    xs = [p[0] for p in pts]; ys = [p[1] for p in pts]
    x0, x1 = min(xs), max(xs)
    if x1 - x0 < 1e-6:
        x0, x1 = x0 - 0.01, x1 + 0.01
    lims = limitLines(key)                                    # always in the frame, however far the data are from it
    y0, y1 = min(ys + lims), max(ys + lims)
    pad = 0.08 * (y1 - y0 or abs(y1) or 1); y0, y1 = y0 - pad, y1 + pad
    X = lambda x: L + (x - x0) / (x1 - x0) * (W - L - R)       # noqa: E731
    Y = lambda y: T + (y1 - y) / (y1 - y0) * (H - T - B)       # noqa: E731
    e = html.escape
    parts = [f'<line x1="{L}" y1="{H - B}" x2="{W - R}" y2="{H - B}" class="ax"/>',
             f'<line x1="{L}" y1="{T}" x2="{L}" y2="{H - B}" class="ax"/>']
    for v in (y0 + pad, y1 - pad):
        parts.append(f'<text x="{L - 6}" y="{Y(v) + 4:.1f}" text-anchor="end">{v:.{3 if key == "scale" else 2 if key == "shiftMm" else 1}f}</text>')
    for v in lims:
        parts.append(f'<line x1="{L}" y1="{Y(v):.1f}" x2="{W - R}" y2="{Y(v):.1f}" class="lim"/>')
    def dateText(x):
        yr = int(x); day = int((x - yr) * daysInYear(yr)) + 1
        return time.strftime('%Y-%m-%d', time.strptime(f'{yr} {min(day, daysInYear(yr))}', '%Y %j'))
    parts.append(f'<text x="{L}" y="{H - 8}">{dateText(min(xs))}</text>')
    parts.append(f'<text x="{W - R}" y="{H - 8}" text-anchor="end">{dateText(max(xs))}</text>')
    for x, y, plan in pts:
        parts.append(f'<circle cx="{X(x):.1f}" cy="{Y(y):.1f}" r="3.2"><title>{e(plan)}: {y:.3f}</title></circle>')
    for i in outliers(pts, key):                               # the odd ones out carry their name
        x, y, plan = pts[i]
        anchor = 'end' if X(x) > W / 2 else 'start'
        parts.append(f'<text x="{X(x) + (-5 if anchor == "end" else 5):.1f}" y="{Y(y) - 4:.1f}" text-anchor="{anchor}" '
                     f'class="lab">{e(plan)}</text>')
    line = trendLine(xs, ys)
    note = ''
    if line:
        k, b = line
        parts.append(f'<line x1="{X(x0):.1f}" y1="{Y(k * x0 + b):.1f}" x2="{X(x1):.1f}" y2="{Y(k * x1 + b):.1f}" class="fit"/>')
        note = slopeText(t, xs, ys)
    return (f'<figure><figcaption>{e(t[key])} <span class=muted>— {e(note)}</span></figcaption>'
            f'<svg viewBox="0 0 {W} {H}" role="img">{"".join(parts)}</svg></figure>')


def fileStem(profile=TPS_CHECK_PROFILE):
    return 'agreement' if profile == TPS_CHECK_PROFILE else f'agreement_{profile}'


def write(outPath, outDirs, language='en', order='analysed', listExcluded=True, profile=TPS_CHECK_PROFILE):
    """agreement.html and agreement.csv in the folder outPath (agreement_<profile>.* for another profile: the same
    comparison, but not the DICOM RT agreement); returns the plans of the summary (not excluded)."""
    t = text(language); e = html.escape
    rows, other, older = gather(outDirs, profile)
    rows = ordered(rows, order)
    used = [r for r in rows if not r['excluded']]
    os.makedirs(outPath, exist_ok=True)
    with open(os.path.join(outPath, fileStem(profile) + '.csv'), 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['outDir', 'folder', 'plan', 'treated', 'analysed', 'nShots', 'skull', 'frameSource', 'version', 'profileSha']
                   + [k for k, _ in METRICS] + ['review', 'excluded'])
        for r in rows if listExcluded else used:
            res = r['res']
            w.writerow([r['outDir'], r['folder'], res['plan'], r['treated'], r['analysed'], res.get('nShots'), res.get('skull'),
                        res.get('frameSource'), res.get('version', ''), res.get('profileSha', '')]
                       + [r['m'][k] for k, _ in METRICS] + [reviewText(r['review']), r['excluded'] or ''])
    statRows = ''.join(
        f"<tr><td>{e(t[k])}</td><td>{count(s)}</td><td>{fmt(s['median'], KIND[k])}</td>"
        f"<td>{fmt(s['q1'], KIND[k])} – {fmt(s['q3'], KIND[k])}</td><td>{fmt(s['lo'], KIND[k])} – {fmt(s['hi'], KIND[k])}</td></tr>"
        for k, s in summary(rows) if s)
    shown = ['gamma21', 'gamma31', 'dice50', 'shiftMm', 'scale', 'band50']
    orderName = ORDER_TEXT.get(language, ORDER_TEXT['en'])[order]

    def planRow(r, flag=''):
        res = r['res']
        return (f"<tr{' class=flag' if r.get('review') else ''}><td>{e(res['plan'])}</td><td>{e(r['folder'])}</td>"
                f"<td>{e(r['treated'] or '-')}</td><td>{e(r['analysed'])}</td><td>{res.get('nShots')}</td>"
                + ''.join(f"<td>{fmt(metrics(res)[k], KIND[k])}</td>" for k in shown)
                + f"<td>{e(flag or reviewText(r.get('review') or [], language) or '-')}</td></tr>")
    leftOut = ''
    if listExcluded:
        items = ([(r, f"{t['flagExcluded']}: {r['excluded']}") for r in rows if r['excluded']]
                 + [(r, f"{t['flagOther']}: {'; '.join(r['why'])}") for r in ordered(other, order)]
                 + [(r, f"{t['flagOlder']}: {'; '.join(r['why'])}") for r in ordered(older, order)])
        leftOut = (f"<h2>{e(t['leftOut'])}</h2><div class=scroll><table class='num excl'>{head(t, shown)}"
                   + (''.join(planRow(r, flag) for r, flag in items) or f"<tr><td>{e(t['none'])}</td></tr>") + '</table></div>')
    n = len(used)
    page = PAGE.format(
        lang=language, title=e(t['title'] if profile == TPS_CHECK_PROFILE else t['otherTitle'].format(p=profile)),
        banner='' if profile == TPS_CHECK_PROFILE else (f"<div class=banner><div class=pname>{e(profile)}</div>"
                                                         f"<div>{e(t['notStandardProfile'].format(p=profile))}</div></div>"),
        intro=e((t['intro'] if profile == TPS_CHECK_PROFILE else t['introOther']).format(version=__version__, p=profile)), foldersTitle=e(t['folders']),
        folders=''.join(f'<li>{e(d)}</li>' for d in outDirs),
        few=f"<p class=warn>{e(t['few'].format(n=n, m=MIN_PLANS))}</p>" if n < MIN_PLANS else '',
        counts=t['counts'].format(n=n, r=sum(bool(r['review']) for r in used), x=len(rows) - n, o=len(other), d=len(older),
                                  f=sum(f.get('profile') == profile for d in outDirs for f in failedRuns(d))),
        summaryTitle=e(t['summary']), measure=e(t['measure']), plansHead=e(t['plans']), median=e(t['median']), iqr=e(t['iqr']),
        range=e(t['range']), stats=statRows, units=e(t['units']),
        trendTitle=e(t['trend'] + ', ' + t['trendBy'].format(o=orderName)),
        trend=''.join(svgTrend(rows, k, order, language) for k in TREND),
        plansTitle=e(t['plansTitle']), orderNote=e(t['orderNote'].format(o=orderName)),
        limits=e(t['limitsNote'].format(l=t['limits'].format(g=f"{100 * LIMITS['gamma21']:.0f}", s=f"{LIMITS['shiftMm']:g}",
                                                            k=f"{100 * LIMITS['scale']:.0f}", f=f"{LIMITS['frameMm']:g}"))),
        head=head(t, shown), plans=''.join(planRow(r) for r in used), leftOut=leftOut)
    writeText(os.path.join(outPath, fileStem(profile) + '.html'), page)
    return used


def head(t, shown):
    return ('<tr>' + ''.join(f'<th>{html.escape(t[k])}</th>' for k in ('plan', 'folder', 'treated', 'analysed', 'shots'))
            + ''.join(f'<th>{html.escape(t[k])}</th>' for k in shown) + f"<th>{html.escape(t['review'])}</th></tr>")


PAGE = """<!doctype html>
<html lang="{lang}"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title}</title>
<style>
:root {{ --fg:#1d1d1f; --muted:#6b6b70; --line:#d9d9de; --bg:#fff; --flag:#fff4e5; --dot:#0b5cad; --lim:#c0392b; }}
body {{ font: 14px/1.45 -apple-system, "Segoe UI", Roboto, Arial, sans-serif; color: var(--fg); background: var(--bg);
       margin: 0 auto; max-width: 1180px; padding: 20px 16px 40px; }}
h1 {{ font-size: 22px; margin: 0 0 4px; }} h2 {{ font-size: 16px; margin: 26px 0 8px; }}
.warn {{ color: #a00; }} .muted {{ color: var(--muted); }}
table {{ border-collapse: collapse; }} th, td {{ padding: 4px 8px; border-bottom: 1px solid var(--line); text-align: left; }}
table.num td:not(:first-child), table.num th:not(:first-child) {{ text-align: right; }}
table.num td:last-child, table.num th:last-child {{ text-align: left; }}
td {{ white-space: nowrap; }} tr.flag td {{ background: var(--flag); }} table.excl td {{ color: var(--muted); }} .scroll {{ overflow-x: auto; }}
.trend {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(320px, 1fr)); gap: 10px 24px; }}
figure {{ margin: 0; }} figcaption {{ font-size: 13px; margin-bottom: 2px; }}
.banner {{ border: 2px solid #c0392b; border-radius: 8px; padding: 10px 14px; margin: 0 0 14px; color: #a00; }}
.banner .pname {{ font-size: 30px; font-weight: 700; line-height: 1.2; }}
svg {{ width: 100%; height: auto; font-size: 11px; fill: var(--muted); }}
svg circle {{ fill: var(--dot); fill-opacity: .75; }} svg .ax {{ stroke: var(--line); }}
svg .lim {{ stroke: var(--lim); stroke-dasharray: 4 3; }} svg .fit {{ stroke: var(--fg); stroke-width: 1.2; }}
svg text.lab {{ fill: var(--lim); font-size: 9px; }}
</style></head><body>
{banner}<h1>{title}</h1>
<p class=muted>{intro}</p>
<p>{foldersTitle}:</p><ul>{folders}</ul>
{few}
<p>{counts}</p>
<h2>{summaryTitle}</h2>
<table class=num><tr><th>{measure}</th><th>{plansHead}</th><th>{median}</th><th>{iqr}</th><th>{range}</th></tr>{stats}</table>
<p class=muted>{units}</p>
<h2>{trendTitle}</h2>
<div class=trend>{trend}</div>
<h2>{plansTitle}</h2>
<p class=muted>{orderNote} {limits}</p>
<div class=scroll><table class=num>{head}{plans}</table></div>
{leftOut}
</body></html>
"""
