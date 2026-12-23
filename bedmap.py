# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""BEDMAP: per-shot dose and voxel BED for Leksell Gamma Knife plans.

    python bedmap.py profiles                                  list the single-beam profiles found in profiles/
    python bedmap.py inventory DATA_FOLDER --out OUTPUT        what the data folder holds, plan by plan
    python bedmap.py run --out OUTPUT --all                    every plan of the inventory
    python bedmap.py run --out OUTPUT --plans P-001:Plan1 ...  chosen plans
    python bedmap.py bedrock                                   check that BEDROCK is found and agrees
    python bedmap.py register --out OUTPUT                     compute the registrations chosen in the window (confirmed there)
    python bedmap.py register --out OUTPUT --confirmAll        ... and confirm them unchecked (a server; check them later)
    python bedmap.py sessions --out OUTPUT [--patients P-001]  sum the BED of each patient's sessions (t, s, f)
    python bedmap.py export --out OUTPUT [--runs NAME ...]     DICOM RT Dose (or --outputs nrrd) of finished runs, from their maps
    python bedmap.py agreement --out OUTPUT [--also OTHER ...] DICOM RT agreement: the RTDOSE checks of every plan run so far
    python bedmap.py agreement --out OUTPUT --run 20           first compute up to 20 plans not yet checked (physicsTps)
    python bedmap.py frames --out OUTPUT [--confirmAll]        the indicator-rod frames of plans without an archive
    python bedmap.py gui                                       the desktop window

Options of `run` (defaults in brackets): --profile NAME [NAME ...] [physicsTmr10], --alphaBeta [2.47], --partition [0.98],
--fastHalfLife [0.19 h], --slowHalfLife [2.16 h], --intervalSeconds [3.5], --pauseModel fixed|couch [fixed], --couchSpeed [10],
--couchOverheadSeconds [3], --order auto|table|rtplan|nearest|archive|shortest [auto], --skull auto|ssi|export [auto],
--grid auto|rtdose|leksell [auto],
--tables ignore|use [ignore: the sectors / SSI tables beside the export of a plan with an archive are not used],
--spacing MM|auto [auto: 0.5 mm when the smallest target is below 4 cm3, else 1 mm; Leksell grids], --margin [25 mm], --reach [30 mm], --gpu / --cpu, --cpuMode reference|fast [reference: double precision; fast: single
precision and a 2 mm skull entry grid, 1.3 to 2 times faster (by the computer), within 0.01 %; on the CPU only],
--gamma 2,1 3,1 (or --noGamma), --doseFloor [1 Gy, on the course total],
--calibrationGyPerMin RATE with --calibrationDate YYYY-MM-DD (plans without an archive: the unit's calibration dose rate;
without them the RTPLAN's focus dose rates), --buildup (the build-up below the skin for a profile of
your own without it; the shipped profiles have theirs, so for them it changes nothing; off), --coarseExport / --fineExport (the form of the RTDOSE physicsTps imitates; measured from the RTDOSE
without either), --pksOutputFactors own|published [own], --pksRoiBox STRUCTURE[:MARGIN] | x,y,z,sx,sy,sz (PKS: a 0.25 mm
dose box; repeatable),
--fullTail PCT (gamma global and local per level band down to PCT % of the maximum, at any distance from the shots: long,
for research and stress tests of the engine only; off by default, the check then covers 10 % and above),
--bedrockPath FOLDER, --outputs rtdose html nrrd shots shotsBed [html] (shots: each shot's dose wherever it was computed;
shotsBed: where the BED is computed), --fromSaved (BED, structures and outputs again from each shot's dose saved by an earlier
run with shots or shotsBed, with the BED settings given now: no engine for shots, the 2 mm head grid only for shotsBed),
--tissue NAME=AB[,PARTITION,FAST,SLOW] (BED constants of a tissue; repeatable) with --targetTissue NAME and --oarTissue NAME
(the tissue of the targets / organs at risk; a structure's own in the structure table goes first; the BED map and the
head keep the run's own constants; the other tissue's BED is written for its structures only, bed_tissue_<name>),
--compareOrders (also the BED of the other delivery orders: the median voxel change
and their maps, bed_order_<order>; longer), --fullMaps (dose and BED maps as full grids, dose.npy and bed.npy,
not only the voxels with a dose), --dicomPatient pseudonym|source, --reportLanguage en|tr,
--planSkull ID=export|ssi|auto ... (the skull of single plans, over --skull), --jobs N [0: automatic, 2 on a GPU when the memory holds them],
--memory auto|low|normal [auto: low below 12 GB of memory; low keeps the largest arrays of a plan in temporary files beside
the output and runs one plan at a time; the numbers are the same], --workers N [CPU processes of one plan; automatic],
--outputName pseudonym|archive [pseudonym], --skipDone, --settings FILE.json (the settings above as keys, by their
names without the dashes; gamma criteria as gammaCriteria; not --plans, --jobs, --planSkull or the notifications; a file
saved by the window reads as well; a key that is not a setting, or a value the equations are not defined for, stops the
run),
--notify silent|verbose with --ntfy TOPIC and/or --notifyScript FILE.
Several profiles: every plan is computed with each, into <output>/plans/<plan>__<profile>.  The comparison with the
TPS RTDOSE (gamma) needs the profile 'physicsTps', the planning system's dose imitated (physicsTmr10's tables in the form the
TPS's exports take); it is added when missing, and its check is shown beside the others'.
--profile gp is not a profile: the TPS's own dose, the RTDOSE export read as it is (no dose engine, no BED; minutes on
any computer), into <plan>__gp; the Output tab shows it as the TPS values (columns ending in _gp).  Alone it
needs no 'physicsTps' run.
A plan's folder is replaced only when its new run has finished; --skipDone keeps plans already computed (resume).
A file stop.request in OUTPUT stops the run safely: the plans running finish, no new plan starts, exit code 3.
DICOM RT agreement (agreement.html, agreement.csv in OUTPUT, or --report FOLDER): only standard runs of the profile 'physicsTps' count,
each plan once (its latest run); plans can be left out on purpose in OUTPUT/agreementExclude.json with a reason
({"<plan folder or RTPLAN UID>": "phantom plan"}, or unticked in the DICOM RT agreement tab); the report lists everything left out and why (--noExcludedList: not)
at the end; --order analysed|treated sorts the plans and draws the trend by that date; --language en|tr.
"""
import argparse
import time
import json
import os
import sys


def missingPackages():
    """The packages BEDMAP cannot start without that this Python lacks; with any of them missing, a message (a window
    for the GUI: pythonw has no console) and exit."""
    import importlib.util
    missing = [m for m in ('numpy', 'scipy', 'pandas', 'pydicom', 'matplotlib') if importlib.util.find_spec(m) is None]
    if not missing:
        return
    try:
        with open(os.path.join(os.path.expanduser('~'), '.bedmap.json'), encoding='utf-8') as f:
            tr = json.load(f).get('language') == 'tr'
    except (OSError, ValueError, AttributeError):
        tr = False
    text = (f"Bu Python ({sys.executable}) BEDMAP'in gerektirdiği {', '.join(missing)} paketlerini içermiyor.\n\n"
            "BEDMAP'in klasöründeki venvCreator'ı bir kez çalıştırın ya da paketleri bu Python'a kurun: "
            "pip install -r requirements.txt" if tr else
            f"This Python ({sys.executable}) lacks {', '.join(missing)}, which BEDMAP needs.\n\n"
            "Run venvCreator in BEDMAP's folder once, or install the packages into this Python: pip install -r requirements.txt")
    if sys.stderr:
        print(text, file=sys.stderr)
    if sys.argv[1:2] == ['gui']:
        try:
            import tkinter
            from tkinter import messagebox
            root = tkinter.Tk(); root.withdraw()
            messagebox.showerror('BEDMAP', text)
            root.destroy()
        except Exception:  # noqa: BLE001  (no Tk either: the message above is all there is)
            pass
    sys.exit(1)


missingPackages()
from bedmap import bed, inventory, planrun, profiles  # noqa: E402


def listProfiles():
    """Print the single-beam profiles of profiles/ (name, title, path; the default marked) and the TPS entry."""
    for name, path in profiles.available().items():
        p = profiles.load(name)
        flags = '   (default)' if name == profiles.DEFAULT_PROFILE else ''
        print(f"{name:12s} {p.title}{flags}\n{'':12s} {path}")
    print(f"{profiles.GP_PROFILE:12s} {profiles.GP_TITLE}")


def exportVolumes(a):
    """Command `export`: the DICOM RT Dose files (or NRRD volumes) of finished runs written from their saved maps."""
    base = os.path.join(a.out, 'plans')
    names = a.runs or sorted(d for d in os.listdir(base) if os.path.exists(os.path.join(base, d, 'summary.json')))
    failed = 0
    for name in names:
        try:
            files = planrun.volumesOfRun(os.path.join(base, name), a.out, a.outputs, a.dicomPatient)
            print(f"{name}: {', '.join(files)}")
        except (ValueError, KeyError, OSError) as e:
            print(f'{name}: not written ({e})'); failed += 1
    return 1 if failed else 0


WINDOW_KEYS = {'appearance', 'autoConfirm', 'desktopEntry', 'fullTail', 'gamma', 'jobs', 'language', 'notifyMode',
               'notifyScript', 'ntfyTopic', 'out', 'outHtml', 'outNrrd', 'outProfile', 'outRtdose', 'outShots', 'outSums',
               'profiles', 'root'}       # the window's own keys (guiCommon.DEFAULTS beyond planrun.SETTINGS): not run settings


def windowSettings(settings):
    """A settings file of the window (Save to file...) or one written by hand read as run settings: the gamma criteria
    '2,1 3,1' as a list (none with gamma off, or noGamma), the out* ticks as outputs, the window's language as the
    report's, its full-check tick as limitTail off (a number: the floor of the full check, as --fullTail), a ticked GPU
    as 'the GPU when there is one' (the window offers the tick on every machine); the options' own names as the
    options give them: fullMaps, coarseExport / fineExport, pksRoiBox, tissue.  The window's other keys (WINDOW_KEYS)
    are left out; any other key is not a setting and stops the run (a misspelt key would run with the default).  An
    empty calibration field is no calibration, a comma a decimal point, as in the window."""
    for key in ('calibrationGyPerMin', 'calibrationDate'):
        value = str(settings.get(key) if settings.get(key) is not None else '').strip()
        if key in settings and not value:
            settings.pop(key)
        elif key == 'calibrationDate' and value:
            settings[key] = value
    if isinstance(settings.get('calibrationGyPerMin'), str):
        try:
            settings['calibrationGyPerMin'] = float(settings['calibrationGyPerMin'].strip().replace(',', '.'))
        except ValueError:
            raise SystemExit(f"settings: calibrationGyPerMin {settings['calibrationGyPerMin']!r} is not a number")
    if settings.get('gpu') is True:
        settings['gpu'] = None
    if isinstance(settings.get('gammaCriteria'), str):
        settings['gammaCriteria'] = settings['gammaCriteria'].split()
    if settings.get('gamma') is False:
        settings['gammaCriteria'] = []
    ticks = (('rtdose', 'outRtdose'), ('html', 'outHtml'), ('nrrd', 'outNrrd'))
    if 'outputs' not in settings and any(k in settings for _, k in ticks + ((None, 'outShots'),)):
        level = {'bed': 'shotsBed', 'all': 'shots'}.get(settings.get('outShots'))
        settings['outputs'] = [o for o, k in ticks if settings.get(k)] + ([level] if level else [])
    if 'language' in settings:
        settings.setdefault('reportLanguage', settings['language'])
    if 'fullTail' in settings:                           # the window's tick for the full low-dose check, or a floor
        tail = settings.pop('fullTail')
        if isinstance(tail, bool):
            settings.setdefault('limitTail', not tail)
        else:
            settings.setdefault('limitTail', False); settings.setdefault('tailFloorPct', tail)
    if settings.pop('noGamma', False):
        settings['gammaCriteria'] = []
    if 'fullMaps' in settings:
        settings.setdefault('sparseMaps', not settings.pop('fullMaps'))
    coarse, fine = settings.pop('coarseExport', False), settings.pop('fineExport', False)
    if coarse and fine:
        raise SystemExit('settings: coarseExport and fineExport: give one')
    if coarse or fine:
        settings.setdefault('tpsCoarseExport', bool(coarse))
    if 'pksRoiBox' in settings:
        from bedmap import pksRoi
        boxes = settings.pop('pksRoiBox')
        try:
            settings.setdefault('pksRoiBoxes', [pksRoi.parse(b) for b in ([boxes] if isinstance(boxes, str) else boxes)])
        except ValueError as e:
            raise SystemExit(f'settings: pksRoiBox: {e}')
    if 'tissue' in settings:
        tissues = settings.pop('tissue')
        for t in [tissues] if isinstance(tissues, str) else tissues:
            settings.setdefault('tissues', {}).update(tissueSetting(t, settings))
    for k in WINDOW_KEYS & set(settings) - {'profiles'}:
        settings.pop(k)
    return settings


def tissueSetting(text, settings):
    """{name: constants} of one NAME=alphaBeta[,partition,fastHalfLife,slowHalfLife] (--tissue): the constants not
    given are the run's."""
    name, _, values = text.partition('=')
    try:
        v = [float(x) for x in values.split(',') if x.strip()]
    except ValueError:
        v = []
    if not name or not 1 <= len(v) <= 4:
        raise SystemExit(f'--tissue {text}: give NAME=alphaBeta[,partition,fastHalfLife,slowHalfLife]')
    base = [float(settings.get(k, planrun.SETTINGS[k])) for k in planrun.TISSUE_KEYS]
    return {name: dict(zip(planrun.TISSUE_KEYS, v + base[len(v):]))}


def runSettings(a):
    """(settings, profile names) of the parsed `run` options (settings from --settings and the options): what the plan
    run takes (planrun.SETTINGS' keys), as the window's options give them (gui.runArguments)."""
    settings = {}
    if a.settings:
        with open(a.settings, encoding='utf-8') as f:
            settings = windowSettings(json.load(f))
    for key in ('alphaBeta', 'partition', 'fastHalfLife', 'slowHalfLife', 'intervalSeconds', 'pauseModel', 'couchSpeed',
                'couchOverheadSeconds', 'order', 'skull', 'grid', 'spacing', 'margin', 'reach', 'doseFloor', 'bedrockPath', 'workers',
                'outputs', 'dicomPatient', 'reportLanguage', 'outputName', 'memory', 'tables', 'cpuMode', 'calibrationGyPerMin',
                'calibrationDate'):
        if getattr(a, key, None) is not None:
            settings[key] = getattr(a, key)
    if a.gpu is not None:
        settings['gpu'] = a.gpu
    if a.skipDone:
        settings['skipDone'] = True
    if a.fullMaps:
        settings['sparseMaps'] = False
    if a.compareOrders:
        settings['compareOrders'] = True
    if a.fromSaved:
        settings['fromSaved'] = True
    if a.buildup:
        settings['buildup'] = True
    if a.coarseExport and a.fineExport:
        raise SystemExit('--coarseExport and --fineExport: give one')
    if a.coarseExport or a.fineExport:
        settings['tpsCoarseExport'] = bool(a.coarseExport)
    if a.pksOutputFactors:
        settings['pksOutputFactors'] = a.pksOutputFactors
    if a.fineSlots:
        settings['fineSlots'] = [s.lower() for s in a.fineSlots]
    if a.structColour:
        from bedmap import structColours
        try:
            settings['structColours'] = dict(structColours.parse(x) for x in a.structColour)
        except ValueError as e:
            sys.exit(str(e))
    if a.pksRoiBox:
        from bedmap import pksRoi
        try:
            settings['pksRoiBoxes'] = [pksRoi.parse(b) for b in a.pksRoiBox]
        except ValueError as e:
            raise SystemExit(f'--pksRoiBox: {e}')
    for t in a.tissue or []:                           # NAME=alphaBeta[,partition,fastHalfLife,slowHalfLife]
        settings.setdefault('tissues', {}).update(tissueSetting(t, settings))
    for key in ('targetTissue', 'oarTissue'):
        if getattr(a, key, None) is not None:
            settings[key] = getattr(a, key)
    for key in ('targetTissue', 'oarTissue'):
        if settings.get(key) and settings[key] not in settings.get('tissues', {}):
            raise SystemExit(f"--{key} {settings[key]}: no such tissue (give it with --tissue {settings[key]}=...)")
    filed, one = settings.pop('profiles', None), settings.pop('profile', None)
    names = a.profile or filed or [one or profiles.DEFAULT_PROFILE]
    names = [names] if isinstance(names, str) else list(dict.fromkeys(names))
    if a.noGamma:
        settings['gammaCriteria'] = []
    elif a.gamma:
        settings['gammaCriteria'] = a.gamma
    elif a.gamma is not None:
        raise SystemExit('--gamma needs criteria, e.g. --gamma 2,1 3,1; --noGamma turns the comparison off')
    if a.fullTail is not None:
        if not 0 < a.fullTail < 10:
            raise SystemExit('--fullTail takes the floor of the full check in % of the maximum dose, above 0 and below 10')
        settings['limitTail'], settings['tailFloorPct'] = False, a.fullTail
    try:
        planrun.checkSettings(settings)
    except ValueError as e:
        raise SystemExit(f'settings: {e}')
    return settings, names


SUMMARY_EVERY_SECONDS = 30.0      # runs.csv and runs.md during a run: at most this often, and after the last plan


def runPlans(a):
    """Command `run`: every chosen plan of the inventory computed with each profile (runSettings), several plans at a
    time when the memory allows; the TPS-check profile of the gamma comparison (planrun.TPS_CHECK_PROFILE) added when missing."""
    settings, names = runSettings(a)
    inv = inventory.load(a.out)
    rows = inv['plans']
    if a.plans:
        known = {inventory.planId(r) for r in rows}
        unknown = [p for p in a.plans if p not in known]
        if unknown:                                       # a misspelled name is an error, not left out unsaid
            raise SystemExit(f"no plan of the inventory is {' or '.join(unknown)} (names as PSEUDONYM:KEY, see inventory/plans.csv)")
        rows = [r for r in rows if inventory.planId(r) in set(a.plans)]
    elif not a.all:
        raise SystemExit('give --plans or --all')
    engine = [n for n in names if n != profiles.GP_PROFILE]            # gp alone: no engine, so no gamma check
    if settings.get('gammaCriteria', planrun.SETTINGS['gammaCriteria']) and engine and planrun.TPS_CHECK_PROFILE not in names:
        print(f"profile '{planrun.TPS_CHECK_PROFILE}' added: the gamma comparison with the RTDOSE is made with it")
        names.append(planrun.TPS_CHECK_PROFILE)
    planSkull = {}
    for x in a.planSkull or []:
        key, _, value = x.partition('=')
        if value not in ('auto', 'export', 'ssi'):
            raise SystemExit(f'--planSkull {x}: give PLAN=export, PLAN=ssi or PLAN=auto')
        planSkull[key] = value
    names.sort(key=lambda n: n != planrun.TPS_CHECK_PROFILE)        # the TPS-check profile first (runRow orders the
                                                                      # profiles of a plan again for the check)
    if engine:                                             # BEDROCK checked once, before any dose is computed
        try:
            print(bed.stamp(bed.requireBedrock(dict(planrun.SETTINGS, **settings), settings.get('bedrockPath'))))
        except bed.BedrockError as e:
            raise SystemExit(str(e))
    from bedmap.arrays import autoJobs, gpuAvailable, memoryMode
    gpu = settings['gpu'] if settings.get('gpu') is not None else gpuAvailable()
    if not a.jobs:                                              # 0 or not given: by the free memory
        jobs, free = autoJobs(gpu, len(rows), settings.get('memory', 'auto'))
        print(f"plans at the same time: {jobs} (automatic; free memory {free:.0f} GB)" if free is not None else
              f"plans at the same time: {jobs} (automatic)")
    else:
        jobs = a.jobs
    jobs = max(1, min(jobs, len(rows)))
    if jobs > 1 and memoryMode(settings.get('memory', 'auto')) == 'low':
        print('memory low: one plan at a time')
        jobs = 1
    if jobs > 1 and not gpu:                              # on the CPU the dose of one plan already uses every core
        settings.setdefault('workers', max(1, (os.cpu_count() or 2) // jobs))
    print(f"{len(rows)} plans x {len(names)} profiles ({', '.join(names)}); {jobs} plan(s) at a time")
    from bedmap import notify

    def tell(event, message):                             # --notify silent|verbose with --ntfy and/or --notifyScript
        notify.send(a.notify or 'off', event, message, a.ntfy or '', a.notifyScript or '', wait=True)
    skullOf = lambda row: planSkull.get(inventory.planId(row))        # noqa: E731
    stopFile = os.path.join(a.out, planrun.STOP_FILE)
    if os.path.exists(stopFile):                          # a request left from an earlier run
        os.remove(stopFile)
    failed = 0
    try:
        import threading
        import multiprocessing
        from concurrent.futures import ProcessPoolExecutor, as_completed
        from concurrent.futures.process import BrokenProcessPool
        from multiprocessing.managers import SyncManager
        from bedmap.arrays import exitWithParent
        # the log lines' queue in a process of its own, which ends with this one (a run stopped from outside)
        manager = SyncManager(ctx=multiprocessing.get_context('spawn')); manager.start(exitWithParent)
        with manager:
            q = manager.Queue()                       # the workers' log lines, printed here

            def relay():
                while True:
                    line = q.get()
                    if line is None:
                        break
                    print(line, flush=True)
            printer = threading.Thread(target=relay, daemon=True); printer.start()
            try:
                # never fork a GPU; one plan per process (max_tasks_per_child): its memory all given back when the plan
                # ends, so a long run does not grow
                with ProcessPoolExecutor(max_workers=jobs, initializer=planrun.workerInit, initargs=(q,),
                                         mp_context=multiprocessing.get_context('spawn'), max_tasks_per_child=1) as ex:
                    futures = [ex.submit(planrun.runRow, row, inv, settings, names, a.out, skullOf(row), True) for row in rows]
                    try:
                        summarised = time.monotonic()
                        for n, f in enumerate(as_completed(futures), start=1):
                            tag, bad = f.result(); failed += bad
                            print(f'{time.strftime("%H:%M:%S")} {tag}' + ('' if tag.endswith('stop asked)') else ': done'), flush=True)
                            if n == len(rows) or time.monotonic() - summarised > SUMMARY_EVERY_SECONDS:
                                planrun.summarise(a.out); summarised = time.monotonic()   # runs.csv reads every plan
                            tell('plan', f'BEDMAP: {n}/{len(rows)} plans finished')
                    except bed.BedrockError:
                        ex.shutdown(cancel_futures=True)       # the plans not started stay so
                        raise
            except BrokenProcessPool:
                raise SystemExit('ERROR: a worker process stopped without finishing its plan (most often the computer ran '
                                 'out of memory). Run again' + (' with fewer plans at a time (--jobs 1)' if jobs > 1 else '')
                                 + '; plans already done are kept (--skipDone).')
            finally:
                q.put(None); printer.join(timeout=5)
    except bed.BedrockError as e:
        tell('done', 'BEDMAP stopped with an error (see the log)')
        raise SystemExit(str(e))
    if os.path.exists(stopFile):                          # stopped on request after the plans that were running
        os.remove(stopFile)
        done = sum(all(os.path.exists(os.path.join(a.out, 'plans', planrun.planFolder(row, inv, settings.get('outputName', 'pseudonym'), n),
                                                   'summary.json')) for n in names) for row in rows)
        print(f'STOPPED on request: {done} of {len(rows)} plans have every profile done, {len(rows) - done} left. Run the same '
              'plans again with --skipDone (the window: Resume) to compute the rest; the plans done are kept.', flush=True)
        tell('done', f'BEDMAP: stopped on request, {done}/{len(rows)} plans done')
        raise SystemExit(planrun.STOPPED_CODE)
    if failed:                                            # a non-zero exit code: scripts and the window see the failure
        tell('done', f'BEDMAP: finished, {failed} of {len(rows) * len(names)} runs failed (see the log)')
        raise SystemExit(f'ERROR: {failed} of {len(rows) * len(names)} runs (plan x profile) failed; see the log above')
    tell('done', f'BEDMAP: all finished ({len(rows)} plans)')


def agreementReport(a):
    """Command `agreement`: with --run, first the plans not yet checked computed with the TPS-check profile (physicsTps); then the
    DICOM RT agreement report over OUTPUT and the --also folders, written to --report or OUTPUT."""
    from bedmap import agreement
    dirs = [a.out] + list(a.also or [])
    if a.run:
        import pydicom
        inv = inventory.load(a.out)
        done = {r['res'].get('rtplanUid') for r in agreement.collect(dirs)} - {None}

        def uid(row):                                    # the inventory's, else read from the file
            if row.get('rtplanSop'):
                return row['rtplanSop']
            try:
                return str(pydicom.dcmread(row['rtplan'], stop_before_pixels=True).SOPInstanceUID)
            except Exception:  # noqa: BLE001
                return None
        def computed(row):                               # a run of this plan in OUTPUT already (any output naming)
            return any(os.path.exists(os.path.join(a.out, 'plans', planrun.planFolder(row, inv, n, agreement.TPS_CHECK_PROFILE), 'summary.json'))
                       for n in ('pseudonym', 'archive'))
        todo = [r for r in inv['plans'] if r.get('rtplan') and r.get('rtdose') and not computed(r) and uid(r) not in done][:a.run]
        print(f'DICOM RT agreement: {len(todo)} plans to compute with the profile {agreement.TPS_CHECK_PROFILE}')
    failure = None
    if a.run and todo:
        try:                                              # a failed plan stays out of the report, which is written anyway
            runPlans(agreementRunArguments(a.out, [inventory.planId(r) for r in todo], a.jobs))
        except SystemExit as e:
            failure = e
    counted = agreement.write(a.report or a.out, dirs, a.language, a.order, not a.noExcludedList, a.profile)
    print(f"{len(counted)} plans counted -> {os.path.join(a.report or a.out, agreement.fileStem(a.profile) + '.html')}")
    if failure is not None:
        raise failure


def register(a):
    """Command `register`: the queued registrations computed (those left computing queued again first), with
    --confirmAll confirmed unchecked; returns 1 when any failed, else 0."""
    from bedmap import coreg
    st = coreg.Store(a.out)
    for rid in st.byState('computing'):
        st.put(rid, state='queued')
    queued = st.queue(a.plans or None)
    todo = st.byState('queued')
    print(f'{len(todo)} registrations to compute ({len(queued)} newly queued)')
    w = coreg.Worker(a.out, inventory.load(a.out), lambda rid, rec: print(f"{rid}: {rec['state']}"
                                                                         + (f" ({rec.get('method')})" if rec['state'] == 'computed' else '')
                                                                         + (f" {rec.get('error')}" if rec['state'] == 'failed' else ''), flush=True))
    w.start()
    if w.thread:
        w.thread.join()
    if a.confirmAll:
        n = len(st.confirmAll())
        print(f'WARNING: {n} registrations confirmed without a look (--confirmAll); check them later in the window '
              f'(Run tab, "Check registrations") before the sums are used')
    print(f"waiting for confirmation in the window: {len(st.byState('computed'))}")
    failed = st.byState('failed')
    if failed:
        print(f"failed: {', '.join(failed)}")
    return 1 if failed else 0


def frames(a):
    """Command `frames`: the indicator-rod fits of the plans without an archive that need one (measured where missing),
    their states, and with --confirmAll the waiting ones confirmed unchecked; returns 0."""
    from bedmap import frameRods
    inv = inventory.load(a.out)
    for row in inv['plans']:
        if row.get('source') == 'dicom':
            inventory.planFor(row, inv)                       # measures the rods where they are needed and missing
    st = frameRods.Store(a.out)
    if a.confirmAll:
        n = len(st.confirmAll())
        print(f'WARNING: {n} frame fits confirmed without a look (--confirmAll); check them later in the window '
              f'(Data tab, "Check frames")')
    for k, r in sorted(st.records().items()):
        fit = r.get('fit') or {}
        print(f"{k}: {r['state']}" + (' (unchecked)' if r.get('unchecked') else '')
              + (f", tilt {fit['angleFromDicomDeg']:.2f} deg, rod rms {fit['rodRmsMm']:.2f} mm, plates {fit['plateSeparationMm']:.1f} mm"
                 if fit else ''))
    return 0


def sumSessions(a):
    """Command `sessions`: the BED of each patient's sessions summed per profile where the runs and registrations are
    ready, else what is missing printed; returns 1 when any patient waits or fails, else 0."""
    from bedmap import sessions
    inv = inventory.load(a.out)
    groups = sessions.patients(inv, a.out)
    if a.patients:
        groups = {p: m for p, m in groups.items() if p in a.patients}
    if not groups:
        print('no patient with two or more placed sessions (name the archives <code>-t1-s1-f1, or place them in the window)')
    sessions.requestRegistrations(inv, a.out, set(groups))
    code = 0
    for p, m in groups.items():
        profs = [x for x in a.profile or sessions.profilesRun(a.out, {sessions.planId(r) for r, _ in m})
                 if x != profiles.GP_PROFILE]                        # TPS values: no BED to sum
        for prof in profs:
            try:
                st = sessions.status(inv, a.out, p, prof)
                if st['ready']:
                    sessions.compute(inv, a.out, p, prof, language=a.reportLanguage)
                    continue
            except Exception as e:  # noqa: BLE001  (one patient failing does not stop the others)
                import traceback
                print(f'{p} ({prof}): ERROR {e!r}'); print(traceback.format_exc()); code = 1; continue
            code = 1
            print(f"{p} ({prof}): waiting - plans to run: {st['runs'] or 'none'}; registrations: "
                  f"{st['registrations'] or 'confirmed'}{'; rejected: ' + ', '.join(st['rejected']) if st['rejected'] else ''}"
                  f"{'; no registered image stack (cannot be summed): ' + ', '.join(st['noStack']) if st['noStack'] else ''}")
    return code


def agreementRunArguments(out, plans, jobs=None):
    """The `run` options of `agreement --run`: the plans with the TPS-check profile, an HTML report each, the rest as `run`
    takes them by default."""
    from bedmap import agreement
    args = ['run', '--out', out, '--plans', *plans, '--profile', agreement.TPS_CHECK_PROFILE, '--skipDone', '--outputs', 'html']
    return parser().parse_args(args + (['--jobs', str(jobs)] if jobs else []))


def parser():
    """Command line: profiles, inventory, run, bedrock, register, frames, sessions, export, agreement, gui."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0], epilog="each command's options: bedmap.py COMMAND --help")
    sub = ap.add_subparsers(dest='cmd', required=True)
    sub.add_parser('profiles')
    sub.add_parser('bedrock').add_argument('--bedrockPath')
    sub.add_parser('gui')
    p = sub.add_parser('inventory'); p.add_argument('data'); p.add_argument('--out', required=True)
    p = sub.add_parser('run', epilog=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--out', required=True); p.add_argument('--plans', nargs='*'); p.add_argument('--all', action='store_true')
    p.add_argument('--settings'); p.add_argument('--profile', nargs='+')
    p.add_argument('--notify', choices=['off', 'silent', 'verbose'], help='notifications: silent (the end), verbose (every plan)')
    p.add_argument('--ntfy', help='ntfy topic (sent to https://ntfy.sh/<topic>) or the full URL of an ntfy server')
    p.add_argument('--notifyScript', help='a script of your own, given the event and the message (.py .bat .cmd .sh .command)')
    p.add_argument('--outputName', choices=['pseudonym', 'archive']); p.add_argument('--skipDone', action='store_true')
    p.add_argument('--planSkull', nargs='*', help='ID=export|ssi|auto for single plans')
    p.add_argument('--jobs', type=int, help='plans computed at the same time (2 keeps the GPU busy while the CPU works)')
    numbers = {'alphaBeta': 'alpha/beta (Gy)', 'partition': 'partition coefficient c: weight of the slow repair component '
               'against the fast one', 'fastHalfLife': 'repair half-life, fast component (h)', 'slowHalfLife': 'repair '
               'half-life, slow component (h)', 'intervalSeconds': 'pause between shots (s), pauseModel fixed',
               'couchSpeed': 'couch speed (mm/s), pauseModel couch', 'couchOverheadSeconds': 'time of a couch move besides '
               'the travel (s), pauseModel couch', 'margin': 'margin of a '
               'Leksell grid around the shots (mm)', 'reach': 'dose computed within this distance of a shot (mm)',
               'doseFloor': 'BED computed where the dose of the course is at least this (Gy)'}
    for k, text in numbers.items():
        p.add_argument('--' + k, type=float, help=f'{text} [{planrun.SETTINGS[k]:g}]')
    p.add_argument('--spacing', type=lambda v: v if v == 'auto' else float(v), metavar='MM|auto',
                   help=f'voxel size of a Leksell grid (mm), or auto: {planrun.FINE_SPACING_MM:g} mm when the smallest target is '
                        f'below {planrun.SMALL_TARGET_CM3:g} cm3, else {planrun.SETTINGS_SPACING_MM:g} mm [auto]')
    p.add_argument('--calibrationGyPerMin', type=float, help="plans without an archive: the unit's calibration dose rate "
                   '(Gy/min, 16 mm, at the centre of the 80 mm phantom), decayed to each treatment date; with --calibrationDate')
    p.add_argument('--calibrationDate', metavar='YYYY-MM-DD', help='the date of that dose rate')
    p.add_argument('--pauseModel', choices=['fixed', 'couch'],
                   help='the pause between shots: fixed (intervalSeconds) or couch (from the couch travel) [fixed]')
    p.add_argument('--order', choices=['auto', 'table', 'rtplan', 'nearest', 'archive', 'shortest'],
                   help='delivery order: auto takes an order table (the order column of a sectors table, or <archive>.order.csv '
                        'beside an archive), else the RTPLAN, else from the lowest shot to the nearest [auto]')
    p.add_argument('--tables', choices=['ignore', 'use'],
                   help="sectors / SSI tables beside the export of a plan WITH an archive: 'use' puts them in place of the "
                        "archive's values (an experiment); plans without an archive always use them")
    p.add_argument('--skull', choices=['auto', 'ssi', 'export'],
                   help='the skull: auto (the exported skull, else the SSI), ssi or export [auto]')
    p.add_argument('--grid', choices=['auto', 'rtdose', 'leksell'],
                   help="the dose grid: auto (the RTDOSE's when there is one, else Leksell), rtdose or leksell [auto]")
    p.add_argument('--gpu', dest='gpu', action='store_true', default=None); p.add_argument('--cpu', dest='gpu', action='store_false')
    p.add_argument('--cpuMode', choices=['reference', 'fast'],
                   help='on the CPU: reference (double precision, the default) or fast (single precision, 2 mm skull entry grid)')
    p.add_argument('--gamma', nargs='*'); p.add_argument('--noGamma', action='store_true')
    p.add_argument('--fullTail', type=float, metavar='PCT',
                   help='the full check of the low-dose tail down to PCT %% of the maximum dose (a stress test, long; '
                        'the window takes 1 %%)')
    p.add_argument('--bedrockPath'); p.add_argument('--workers', type=int)
    p.add_argument('--outputs', nargs='*', choices=list(planrun.OUTPUTS))
    p.add_argument('--fullMaps', action='store_true', help='dose and BED maps as full grids (dose.npy, bed.npy)')
    p.add_argument('--compareOrders', action='store_true', help='also the BED of the other delivery orders (maps kept; longer)')
    p.add_argument('--tissue', action='append', metavar='NAME=AB[,PARTITION,FAST,SLOW]',
                   help="BED constants of a tissue (the others as the run's own), for --targetTissue, --oarTissue or the "
                        'structure table')
    p.add_argument('--targetTissue', help="the tissue of the targets (default: the run's own constants)")
    p.add_argument('--oarTissue', help="the tissue of the organs at risk (default: the run's own constants)")
    p.add_argument('--pksOutputFactors', choices=['own', 'published'],
                   help="PKS ring output factors: own (the engine's, default) or published (Yuan 2016)")
    p.add_argument('--structColour', action='append', metavar='SLOT=#RRGGBB',
                   help='the colour of a structure slot (skull, ssi, tgt1-6, oar1-6, other1-6) in the plan report, the same '
                        'in every plan; default the program\'s own')
    p.add_argument('--fineSlots', nargs='+', metavar='SLOT',
                   help='structure slots (tgt1, oar2 ...: the number among the targets or organs at risk, the same slot in '
                        'every plan) whose statistics are also computed on a 0.25 mm grid of points inside the contour '
                        '(a second row, "<name> (0.25 mm)"); default none')
    p.add_argument('--pksRoiBox', action='append', metavar='STRUCTURE[:MARGIN] | x,y,z,sx,sy,sz',
                   help='PKS: a box with the short-range dose on a 0.25 mm grid, around a structure of the plan (MARGIN mm '
                        'wider, default 2) or given by its centre and size in Leksell mm; repeatable; its own 0.25 mm '
                        'dose grid is written as roiBox<k>.npz (not a standard run for the DICOM RT agreement)')
    p.add_argument('--buildup', action='store_true', help='the build-up below the skin (0-5 mm) for a profile of your own '
                   'without it (physicsTmr10, microDiamondDerived and filmDerived have it, PKS its own, physicsTps never, as '
                   'the TPS: for them the option changes nothing and the run stays a standard one)')
    p.add_argument('--coarseExport', action='store_true', help='physicsTps as an RTDOSE exported coarsely: inside each '
                   'calculation cube the dose filled from its 31 x 31 x 31 nodes, outside the cubes linear between the nodes '
                   'of a 3 mm grid (without it or --fineExport the form is measured from the plan\'s RTDOSE)')
    p.add_argument('--fineExport', action='store_true', help='physicsTps as an RTDOSE exported on the fine grid: the full '
                   'tables at every voxel in the cubes and P(r) alone outside (without it or --coarseExport: measured)')
    p.add_argument('--fromSaved', action='store_true', help="BED, structures and outputs from each shot's dose saved by an "
                   'earlier run (--outputs shots or shotsBed), with the BED settings given now')
    p.add_argument('--memory', choices=['auto', 'low', 'normal'], help='low below 12 GB of memory with auto [auto]')
    p.add_argument('--dicomPatient', choices=['pseudonym', 'source']); p.add_argument('--reportLanguage', choices=['en', 'tr'])
    p = sub.add_parser('register'); p.add_argument('--out', required=True); p.add_argument('--plans', nargs='*')
    p.add_argument('--confirmAll', action='store_true', help='confirm every computed registration without a look (a '
                   'computer without a screen); they are marked unchecked, to be checked later in the window')
    p = sub.add_parser('frames'); p.add_argument('--out', required=True)
    p.add_argument('--confirmAll', action='store_true', help='confirm every waiting frame fit without a look (marked unchecked)')
    p = sub.add_parser('sessions'); p.add_argument('--out', required=True); p.add_argument('--patients', nargs='*')
    p.add_argument('--profile', nargs='*'); p.add_argument('--reportLanguage', choices=['en', 'tr'], default='en')
    p = sub.add_parser('export'); p.add_argument('--out', required=True)
    p.add_argument('--runs', nargs='*', help='run folders under OUTPUT/plans (default: every plan run)')
    p.add_argument('--outputs', nargs='*', choices=['rtdose', 'nrrd'], default=['rtdose'])
    p.add_argument('--dicomPatient', choices=['pseudonym', 'source'], default='pseudonym')
    p = sub.add_parser('agreement'); p.add_argument('--out', required=True); p.add_argument('--also', nargs='*')
    p.add_argument('--report'); p.add_argument('--run', type=int, default=0); p.add_argument('--jobs', type=int)
    p.add_argument('--language', choices=['en', 'tr'], default='en'); p.add_argument('--order', choices=['analysed', 'treated'], default='analysed')
    p.add_argument('--noExcludedList', action='store_true', help='leave out the list of the plans left out and why (listed by default)')
    p.add_argument('--profile', default=profiles.TPS_CHECK_PROFILE, help='another profile: the same comparison (agreement_<profile>.html), not the DICOM RT agreement')
    return ap


def main():
    """The command given on the command line."""
    a = parser().parse_args()
    if a.cmd == 'profiles':
        listProfiles()
    elif a.cmd == 'bedrock':
        result = bed.conformance(bedrockPath=a.bedrockPath)
        print(bed.stamp(result), f"({result['where']})" if result['where'] else '')
        sys.exit(0 if result['status'] == 'agrees' else 1)
    elif a.cmd == 'inventory':
        inventory.build(a.data, a.out)
    elif a.cmd == 'run':
        runPlans(a)
    elif a.cmd == 'register':
        sys.exit(register(a))
    elif a.cmd == 'frames':
        sys.exit(frames(a))
    elif a.cmd == 'sessions':
        sys.exit(sumSessions(a))
    elif a.cmd == 'export':
        sys.exit(exportVolumes(a))
    elif a.cmd == 'agreement':
        agreementReport(a)
    elif a.cmd == 'gui':
        from bedmap import gui
        gui.main()


if __name__ == '__main__':    # needed for the process pool on Windows
    main()
