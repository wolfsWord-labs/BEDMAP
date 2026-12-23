# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""Texts of the window, English and Turkish, and the translation of the engine's log lines."""


TEXT = {
    'en': {
        'title': 'BEDMAP - voxel BED for Gamma Knife', 'language': 'Language',
        'appearance': 'Appearance', 'lookDefault': 'Default', 'lookDark': 'Dark',
        'desktopEntry': 'Linux: list BEDMAP among the applications (dock icon)',
        'desktopAsk': 'List BEDMAP among your applications, with its icon in the dock?\n\nYou can change this later in Settings.',
        'pyRow': 'Python for the starters:', 'pyFirst': 'the first one they find (README, Use)', 'pyUse': 'Use this one',
        'pyChoose': 'Choose…', 'pyClear': 'Clear', 'pyTitle': 'The Python to open BEDMAP with',
        'pyNote': 'Used from the next start by BEDMAP.bat, BEDMAP.command and BEDMAP.sh.',
        'pyBad': '{p} could not be run as Python.', 'pyMissing': '{p} lacks {m}, which BEDMAP needs. Keep it anyway?',
        'tabOutput': '6  Output', 'outProfile': 'Profile:', 'outAll': 'all', 'outSums': 'Session sums', 'outRecalc': 'Recalculate',
        'outCopy': 'Copy table', 'outCsv': 'Save CSV...', 'outXlsx': 'Save Excel...', 'outCatalog': 'Catalogue (Word)', 'outSearch': 'Search:',
        'outNew': '+ column', 'outHint': 'Type a name from the catalogue in a header cell and press Enter, or double-click a '
        'quantity on the right (then change its number or region in the header). Drag a header to move its column; '
        'right-click it to remove it. Red: not in the catalogue; orange: the same name twice.',
        'outDup': 'the same name more than once (orange): {c}', 'outDupBlock': 'Some column names appear more than once '
        '(orange): {c}. Change them first; a table with two columns of one name cannot go into SPSS.',
        'outProgress': 'computing {i} / {n} ...', 'outDone': '{n} rows, {c} columns', 'outOld': '{n} run folder(s) without regions.npz '
        '(not a whole run): their region columns stay empty until the plans are run again.', 'outRemove': 'Remove',
        'outLeft': 'Move left', 'outRight': 'Move right', 'outNoRuns': 'No runs in this output folder yet.',
        'outRegions': 'regions', 'outUnit': 'unit', 'outStatus_available': 'written by a run',
        'outStatus_derived': 'computed here from what a run wrote', 'outReset': 'Default columns',
        'tabData': '1  Data', 'tabSettings': '2  Settings', 'tabRun': '3  Run', 'tabResults': '4  Results', 'tabAgreement': '5  DICOM RT agreement',
        'agOrder': 'Sort by:', 'agBy_treated': 'treatment date', 'agBy_analysed': 'analysis date', 'agExport': 'Export agreement report',
        'agListExcluded': 'list excluded', 'agTrend': 'Trend:',
        'agInfo': '{n} plans in the summary, {x} left out; not counted: {o} runs not standard, {d} older runs of the same plans.',
        'agFew': 'Fewer than {m} plans: indicative only.',
        'agOther': 'The same comparison for other profiles…', 'agOtherTitle': 'DICOM RT comparison, other profiles',
        'agProfile': 'Profile:', 'agNoOther': 'This output folder holds no runs of another profile.',
        'agNotStandard': 'Not the DICOM RT agreement: processed with a different profile.',
        'agHint': 'Only standard runs are listed (shipped profile file, default dose settings), each plan once. Untick a plan to leave it out of the summary (phantom, test); Shift+click for a range.', 'about': 'About',
        'aboutTitle': 'About BEDMAP', 'orcid': 'ORCID', 'repository': 'Source code', 'bedrock': 'BEDROCK', 'allVersions': 'all versions',
        'toBeAdded': '(to be added at release)', 'howToCite': 'How to cite',
        'citationPending': 'The BEDMAP article is in preparation; until it is published, please cite the software (CITATION.cff).',
        'references': 'References', 'checkUpdates': 'Check for updates', 'close': 'Close',
        'drawName': 'Name of the new structure:', 'drawRole': 'Role of {n}:', 'drawNoRun': 'Run the plan first: a structure is drawn on the slices of a run.',
        'drawInfo': 'Drawing {n}: click the points of a contour, right-click or double-click closes it; draw on as many slices as '
                    'you like (the slices between are filled in). Middle button drags the view. {k} contour(s) on {s} slice(s).',
        'drawClose': 'Close contour', 'drawUndo': 'Undo', 'drawClearSlice': 'Clear this slice', 'drawSave': 'Save', 'drawCancel': 'Cancel',
        'drawOneView': 'A structure is drawn in one view: go back to the view it was started in.',
        'drawDrop': 'Throw the contours drawn away?', 'drawEmpty': 'No closed contour yet.', 'drawLegend': '{n} (drawing)',
        'extraAdd': 'Add a structure:', 'extraDraw': 'Draw…', 'extraLabels': 'Label volume (FreeSurfer)…', 'extraStl': 'STL…',
        'extraPlanning': 'the planning images', 'extraSeries': 'Made on', 'extraImport': 'Import',
        'extraLabelsTitle': 'Structures from a label volume', 'extraLabelFiles': 'Label volumes (.mgz .mgh .nii .nii.gz)',
        'extraLabelsNote': 'Pick the labels (Ctrl / Shift for several); each becomes a structure. The volume must be in '
                           'the space of the series it was made from (FreeSurfer: aseg.mgz, aparc+aseg.mgz ...): that '
                           'series is the planning images or a follow-up series with a confirmed registration.',
        'extraPickLabels': 'Pick at least one label.',
        'extraStlTitle': 'Structures from STL surfaces',
        'extraStlNote': '{n} file(s); each closed surface becomes a structure. Coordinates in mm, in the patient coordinates '
                        'of the series below (DICOM: x to the left, y to the back = LPS; or RAS, x and y the other way).',
        'extraLps': 'DICOM patient coordinates (LPS)', 'extraRas': 'RAS',
        'extraNoFrame': 'Saved but not put into the runs (no transform to the plan for it: run the plan, or confirm the '
                        'registration of its series): {n}',
        'extraOnSlices': 'A drawn or imported structure is shown on the Slices tab (ticked there now, in its Structures menu).',
        'dataElsewhere': 'The data folder of this output folder is not on this computer:\n{p}\n\nOutput, DICOM RT agreement, Results and DVH '
                         'work without it; new runs, the MR under the slices and looking at registrations need it. Show '
                         'where the same data folder is here?',
        'dataElsewhereTitle': 'The data folder on this computer',
        'updateNewer': 'A newer BEDMAP is out: {n} (this is {v}). Open its page?',
        'updateNone': 'This BEDMAP ({v}) is the latest release ({n}).',
        'updateFailed': 'Could not find out ({e}). Open the releases page?',
        'refDose': 'Dose formalism and source geometry', 'refSkull': 'Skull-scaling instrument geometry', 'refBed': 'BED equation',
        'refProfiles': 'Single-beam profiles', 'refValidation': 'Validation data', 'refDecay': 'Co-60 half-life (as in the TPS)',
        'aboutLine': 'Biologically Effective Dose Mapping & Analysis Package: per-shot dose and voxel biologically effective dose for Leksell Gamma Knife plans',
        'version': 'Version', 'author': 'Author', 'contact': 'Contact', 'licence': 'Licence',
        'licenceText': 'GNU Affero General Public License, version 3 or later', 'developedIn': 'Developed in Türkiye',
        'notDevice': 'Not a medical device. For research only, not for clinical use.',
        'system': 'This computer', 'gpuYes': 'GPU: {name}, {v}', 'gpuNo': 'GPU: not available, dose on the CPU',
        'showLicence': 'Licence', 'showDisclaimer': 'Disclaimer', 'showCitation': 'How to cite',
        'dataFolder': 'Data folder (.lgp archives and DICOM-RT exports)', 'outFolder': 'Output folder', 'browse': 'Browse...', 'showFolder': 'Open',
        'folderMissing': 'This folder does not exist (yet): {p}',
        'runInventory': 'Build inventory', 'reloadInventory': 'Reload inventory', 'selTreated': 'Select runnable',
        'selAll': 'Select all', 'selNone': 'Clear selection', 'noInventory': 'no inventory',
        'inventoryMissing': 'No inventory found:\n{p}\nRun "Build inventory" first.', 'noDataFolder': 'Data folder not found:\n{p}',
        'inventoryInfo': '{n} plans, {k} ticked; root: {root}',
        'stExported': 'Exported', 'stDraft': 'Draft/Anonymized', 'stDicom': 'DICOM-RT export, no archive', 'stState': 'State {s}', 'stRtApproved': 'RTPLAN approved',
        'stRtNotApproved': 'RTPLAN not-approved', 'stRtMissing': 'RTPLAN missing',
        'stUnknown': 'state {s}',
        'colPlan': 'Plan', 'colArchive': 'Archive', 'colState': 'State', 'colDate': 'Date', 'colShots': 'Shots', 'colBeamOn': 'Beam-on (min)',
        'colColl': 'Collimators', 'colMixed': 'Mixed/blocked', 'colSkull': 'Skull', 'colRtplan': 'RTPLAN', 'colRtdose': 'RTDOSE',
        'colEngine': 'Algorithm', 'colFlags': 'Flags', 'yes': 'yes', 'colObjects': 'Structures (click to define)',
        'objectsOld': 'build the inventory again (it has no structure list)', 'objectsTitle': 'Structures of {p}', 'objectsSource': 'rtss: from the RTSTRUCT export (used whenever the plan has one); lgp: drawn in the archive but not exported.',
        'objSlot': 'Slot (colour)', 'objFine': '0.25 mm',
        'objFineNote': '0.25 mm: the statistics of the structure also on a 0.25 mm grid of points inside its contour (a second '
                       'row, "<name> (0.25 mm)"), for small structures such as the cochlea. The choice is the slot (oar1, tgt2 '
                       '...): the same slot in every plan; saved with the settings.',
        'structColours': 'Structure colours…', 'structColoursTitle': 'Structure colours',
        'structColoursNote': 'Each slot has one colour in every plan: on the Slices and DVH tabs, in the structure view and in the '
                             'plan report. A slot is the place of a structure among the targets (target no.), the organs at risk or '
                             'the structures not defined of its plan. Click a colour to change it.',
        'slotSkull': 'Skull', 'slotSsi': 'SSI skull model', 'slotTgt': 'Target {n}', 'slotOar': 'Organ at risk {n}',
        'slotOther': 'Not defined {n}', 'slotNone': '-',
        'objName': 'Name in the plan', 'objType': 'Type in the plan', 'objRole': 'Definition', 'objLabel': 'Name in the results (after the prefix)', 'objTargetNo': 'Target no.',
        'objTargetNote': 'Target no. (targets only): tgt1, tgt2 ... in the Output tab. Two targets with the same number are one '
                         'target there (their union). Empty: the next free number, in list order.',
        'objNote': 'Corrects naming or typing errors made in the planning system. The targets set here are left out of V12 '
                   'outside targets; left out structures do not appear in the results. Roles and target numbers apply '
                   'to the Output tab at once; all changes apply to the run\'s own files at the next run.',
        'objDefaults': 'Back to the plan', 'objSave': 'Save', 'mrUnder': 'MR underlay:',
        'colMr': 'Follow-up / session MR', 'colSession': 'Session',
        'sumOf': 'Sum of the sessions of', 'sumRef': 'reference: the sum is in its Leksell frame', 'sumMaxT': 'Maximum BED of t{t} ({gyab})',
        'sessTree': 'Session tree…', 'sessTitle': '{p}: place among the sessions',
        'sessIntro': 'Treatment t (sessions years apart), stage s (volume-staged), fraction f. The plans of a patient placed '
                     'here are summed voxel by voxel after their runs, once their registrations are confirmed. Names such as '
                     'ALPHA-t2-s1-f1.lgp set this without the window.',
        'sess_t': 'Treatment t', 'sess_s': 'Stage s', 'sess_f': 'Fraction f', 'sessInclude': 'in the sum of the patient\'s sessions',
        'sessUnnamed': 'The archive name does not follow the naming scheme: the plan is in a sum only once placed here.',
        'sessBack': 'As the archive name', 'sessNode': 'Patient / t / s / f / plan', 'sessState': 'Sum',
        'sessTreeNote': 'From the archive names (ALPHA-t1-s2-f1.lgp) or the places set in the column "Session". '
                        'Double-click a plan to change its place.',
        'sessReady': '{p}: ready', 'sessWaiting': '{p}: {r} plan(s) to run, {c} registration(s) to confirm, {x} rejected',
        'sessNoStack': '; {n} plan(s) without a registered image stack: they cannot be carried into one frame',
        'sessAlone': 'one plan: no sum', 'sessOut': 'not in the sum', 'sessRun': 'session sums ({n} patients)',
        'sessSumNow': 'Sum what is ready (queue the missing registrations)', 'mrCell': '{n} chosen: ✓{ok} ?{ask} …{wait} ✗{bad}', 'mrNone': '{c} series',
        'mrNoCands': 'The data folder holds no other image series of this patient (follow-up MR, other sessions).',
        'mrTitle': '{p}: other image series of the patient',
        'mrIntro': 'Tick the series to register to the planning images of this plan (follow-up MR, the images of another session). '
                   'The TPS\'s own registration is used when an archive links the series to this plan; otherwise a rigid '
                   'registration of our own (SimpleITK). Every registration is shown to you and used only once you confirm it '
                   '(unless confirmation without checking is on).',
        'mrNoSitk': 'SimpleITK is not installed: only series that an archive links to this plan can be registered (pip install SimpleITK).',
        'mrDate': 'Date', 'mrDesc': 'Series', 'mrSlices': 'Slices', 'mrKind': 'Source', 'mrState': 'Registration',
        'mrBefore': '(before the treatment)', 'mrKind_series': 'data folder', 'mrKind_stack': 'other plan\'s archive',
        'mrState_queued': 'queued', 'mrState_computing': 'computing', 'mrState_computed': 'to confirm', 'mrState_confirmed': 'confirmed',
        'mrState_rejected': 'rejected', 'mrState_failed': 'failed', 'mrSaveRun': 'Save and register now',
        'mrPending': 'Registrations to confirm: {n}', 'mrWorking': ' (computing: {n})', 'mrFailedLog': 'registration failed ({p}): {e}',
        'mrFollowShort': 'registered:', 'mrFollowTag': '[follow-up m{m}]',
        'cfTitle': 'Confirm registration', 'cf_blend': 'blend', 'cf_checker': 'checkerboard', 'cfMix': 'Series:', 'cf_lens': 'lens', 'cfLensSize': 'Lens (mm):', 'cfLensSwap': 'swap inside / outside',
        'cfHint': 'green: planning images, magenta: the registered series, grey where they agree. A click on a plane moves the other two there.',
        'cfConfirm': 'Confirm', 'cfReject': 'Reject', 'cfLater': 'Later', 'cfCount': 'waiting for confirmation: {n}',
        'frCheck': 'Check frames ({n} waiting)', 'frTitle': 'Frame from the indicator rods',
        'frHint': 'The rings mark where the fitted rods cross these slices of the planning MR: on both sides they should sit '
                  'on the bright dots of the indicator plates (the dot between them is the diagonal rod, not marked). Confirmed, the rods give the rotation of the frame; rejected, the '
                  'frame is taken aligned with the image axes.',
        'frInfo': 'tilt {a:.2f} degrees (pitch {p:+.2f}, roll {r:+.2f}, yaw {y:+.2f}); rod rms {rms:.2f} mm, plates {sep:.1f} mm apart '
                  '(190 nominal), {n} rods, outer band {b:g} mm',
        'frConfirm': 'Confirm', 'frReject': 'Reject', 'frLater': 'Later', 'frCount': '{n} waiting', 'frSlice': 'slice at z {z:.1f} mm',
        'frNone': 'No frame fit to look at.', 'frNoSeries': 'the planning MR of the plan is not in the data folder',
        'frUnchecked': '(confirmed without a look)',
        'frState_none': 'frame rods not measured yet', 'frState_computed': 'frame rods wait for a look (Check frames)', 'frState_confirmed': 'frame from the indicator rods ✓',
        'frState_rejected': 'frame rods rejected: frame aligned with the images', 'frState_notFound': 'no frame rods found: frame aligned with the images',
        'cfNext': 'Next', 'cfReview': 'Check registrations', 'cfReviewTitle': 'Check registrations already decided',
        'cfReviewCount': '{n} decided, {u} confirmed unchecked; {k} looked at now',
        'cfReviewNote': 'A changed decision does not redo the sums already made: sum again (Session tree).',
        'cfUnchecked': 'confirmed without a look', 'cfNoneDecided': 'No registration has been decided yet.',
        'autoConfirm': 'Confirm registrations without checking',
        'autoConfirmAsk': 'Every registration waiting now, and every one computed while this is ticked, will be confirmed '
                          'without a look, and the sums will use them.\n\nA wrong registration moves the dose of a session to '
                          'the wrong place. They are marked unchecked; look at them later with "Check registrations".\n\nGo on?',
        'autoConfirmLog': '{n} registrations confirmed without a look (check them later: "Check registrations")',
        'cfMethod_archive': 'The TPS\'s registration (the series is a stack of this plan\'s archive)',
        'cfMethod_sharedStack': 'The TPS\'s registrations composed (another archive shares an image stack with this one)',
        'cfMethod_mutualInfo': 'own registration: rigid, Mattes mutual information (SimpleITK)',
        'cfMi': 'MI {a:.3f} → {b:.3f}; rotation {r:.1f}°, the volume centre moved {d:.1f} mm; start: {i}; {s:.0f} s',
        'cfInit_identity': 'same frame of reference', 'cfInit_centres': 'image centres aligned',
        'cfKept': 'the optimum found was worse than the start: the start is shown',
        'cfPlane_axial': 'axial', 'cfPlane_coronal': 'coronal', 'cfPlane_sagittal': 'sagittal',
        'mrMissing': 'The planning images cannot be read from the archive of this result ({e}). Load the inventory of this output folder.', 'objShow': 'Show', 'noImages': 'The archive holds no registered image series.',
        'modelBox': 'Single-beam profiles (files in the profiles folder; tick one or more, each gives its own results)',
        'profileNote': 'physicsTmr10: the default, physics-derived beams on the TMR 10 beam model. '
                     'physicsTps: the planning system\'s dose imitated, the reference of '
                     'the comparison with the TPS; required while the Gamma comparison with RTDOSE is on. The other '
                     'profiles show its Gamma results beside theirs. Own profiles: put a file in '
                     'profiles/ (docs/profiles.md).',
        'noProfile': 'Tick at least one single-beam profile on the Settings tab.',
        'outputName': 'Name of the result folders', 'name_pseudonym': 'pseudonym and plan (P-006_anonymized)',
        'name_archive': 'name of the .lgp file', 'outputNameNote': 'file names can carry identity: use with anonymised exports',
        'skipDone': 'Skip plans and profiles already computed (resume a stopped run)',
        'refCol': 'with {p}', 'skullExport': '*Skull (RTSTRUCT)', 'skullAuto': 'automatic (*Skull where the beams enter it, else SSI)', 'skullNone': 'none: cannot be run',
        'skullHint': 'Click a Skull cell to choose the head model of a plan, a Structures cell to define its structures. '
                     'Orange: the RTPLAN is not approved (a draft may not be the plan that was treated).',
        'inventoryRunning': 'Building the inventory... (its log is on the Run tab)',
        'bedBox': 'BED constants (Millar-Canney eq. 21; defaults Pop 2000 / BEDROCK)',
        'alphaBeta': 'alpha/beta', 'partition': 'c (weight of slow repair)', 'fastHalfLife': 'Fast repair half-life',
        'slowHalfLife': 'Slow repair half-life', 'hours': 'h',
        'tissues': 'Tissues (BED constants of their own)', 'tissueName': 'Name', 'tissueAdd': 'Add...', 'tissueEdit': 'Edit...',
        'tissueDelete': 'Delete', 'tissueTitle': 'Tissue', 'tissueDefault': 'the constants above',
        'tissueFastShort': 'T½ fast', 'tissueSlowShort': 'T½ slow',
        'targetTissue': 'Tissue of the targets', 'oarTissue': 'Tissue of the organs at risk',
        'tissueNote': 'A structure takes its own tissue (structure table), else its role\'s. The BED map, the head and the sums keep the '
                      'constants above; each other tissue\'s BED is written for its structures.',
        'tissueBadName': 'A tissue needs a name of letters, digits, spaces, - or _, not used by another tissue.',
        'tissueBadNumber': 'alpha/beta, c and the half-lives must be numbers above 0.',
        'objTissue': 'Tissue', 'tissueByRole': 'by its role',
        'calibBox': 'Dose rate of plans without an archive', 'calibrationGyPerMin': 'Calibration dose rate',
        'calibrationDate': 'Measured on', 'calibDateNote': 'YYYY-MM-DD',
        'calibBad': 'Calibration: give both the dose rate (a number above 0, Gy/min) and its date (YYYY-MM-DD), or neither.',
        'calibNote': "The unit's calibration dose rate (16 mm, at the centre of the 80 mm phantom) and its date: decayed to "
                     "each treatment date, as the TPS does. Empty: taken from the RTPLAN's focus dose rates (median over "
                     "the shots). Plans with an archive always take the archive's.",
        'deliveryBox': 'Delivery', 'interval': 'Pause between shots (fixed model)', 'pauseModel': 'Pause model',
        'couchSpeed': 'Couch speed (couch model)', 'couchOverheadSeconds': 'Overhead per shot (couch model)', 'order': 'Delivery order',
        'orderNote': 'automatic: an order table (the order column of a sectors table, or <archive>.order.csv), else the RTPLAN order when exported, else from the lowest shot to the nearest',
        'tables': 'Tables beside the export', 'tablesNote': 'plans with an archive; a plan without one always uses its tables',
        'tables_ignore': "the archive's values", 'tables_use': 'the tables, in place of the archive (an experiment)',
        'compareOrders': 'Compare the other delivery orders', 'compareOrdersNote': 'their BED maps too (Results, Slices); longer',
        'orderNotComputed': 'not computed (Settings: compare the other delivery orders)',
        'orderShown': 'order: {o}', 'orderAgainst': '{o} against {c} (%)', 'orderChange': '{q}, change against the chosen order (%)',
        'geomBox': 'Geometry and computation', 'grid': 'Grid', 'reach': 'Reach around a shot',
        'jobs': 'Plans at the same time', 'jobsNote': '0: automatic (2 on a GPU when the free memory holds two plans, about 7 GB each; else 1)',
        'cpuMode': 'Dose on the CPU', 'cpu_reference': 'reference (double precision)',
        'cpu_fast': 'fast (single precision, 2 mm skull entry grid)',
        'cpuModeNote': 'without a GPU: fast is 1.3 to 2 times quicker and within 0.01 % of reference',
        'memory': 'Memory use', 'mem_auto': 'automatic', 'mem_low': 'low (large arrays in temporary files)', 'mem_normal': 'normal',
        'memoryNote': 'the same numbers with each; automatic: low below {limit:g} GB (this computer: {total}, so {mode})',
        'gpu': 'Use GPU', 'gpuNone': 'no GPU found (Vulkan, Metal or Direct3D 12 through wgpu): the dose is computed on the CPU', 'gamma': 'Gamma comparison with RTDOSE', 'gammaCriteria': 'Gamma criteria',
        'gammaNote': '"percent,mm" separated by spaces, e.g. 2,1 3,1', 'bedrockPath': 'BEDROCK folder',
        'fullTail': 'Full low-dose check (research)', 'fullTailNote': 'off by default; slow and large files',
        'tailFloorPct': 'Full check down to',
        'tailFloorNote': '% of the maximum dose (only with the full check)',
        'fullTailWarn': 'For research and stress tests of the engine only: the dose on every RTDOSE voxel down to the floor below, at any '
                        'distance from the shots, with gamma global and local per dose band. Runs take '
                        'much longer and write large files.',
        'fullTailConfirm': 'The plans will run with the full gamma check, down to {f:g} % of the maximum dose. This can take much '
                           'longer (see Settings). Continue?',
        'bedrockNote': 'needed for BED; empty: BEDROCK_HOME or a BEDROCK folder next to BEDMAP',
        'bedrockFound': 'found: {p}', 'bedrockMissing': 'not found; looked in: {p}', 'bedrockElsewhere': 'not in the folder given; found: {p}',
        'bedrockBroken': 'cannot be loaded from {p}: {e}', 'badNumber': 'Not a number: {f}', 'openFailed': 'Could not open {p}: {e}', 'followMissing': 'The follow-up series cannot be read ({e}).',
        'outShots': 'Dose of each shot (for a recomputation without the engine)',
        'shots_off': 'not saved', 'shots_bed': 'where the BED is computed (a few MB a plan)',
        'shots_all': 'wherever the dose is computed (tens to hundreds of MB a plan)',
        'pksOutputFactors': 'PKS ring output factors',
        'pksOf_own': "the engine's own (default)", 'pksOf_published': "published (Yuan 2016)",
        'pksOutputFactorsNote': "the published ones, for a dose level as the TPS's (4 mm up to about 1 % apart); not a standard run for the DICOM RT agreement",
        'roiBoxes': 'PKS ROI boxes (0.25 mm)', 'roiBox': 'Box (structure, or centre in Leksell mm)', 'roiSize': 'Size',
        'roiVram': 'GPU memory (VRAM)', 'roiAdd': 'Add', 'roiDelete': 'Remove',
        'roiEntryHint': 'A box: STRUCTURE[:margin mm] (around a structure of the plan, 2 mm wider unless told) or x,y,z,sx,sy,sz '
                        '(centre and size, Leksell mm; a side at most 40 mm).',
        'roiNote': 'Inside a box PKS computes each beam on a 0.25 mm grid (for a small target such as a nucleus); the box gets its '
                   'own 0.25 mm dose grid (roiBox<k>.npz). The memory is computed from the box\'s size for the GPU PKS runs on. '
                   'PKS profiles only; not a standard run for the DICOM RT agreement.',
        'roiAtRun': 'at the run (structure)', 'roiNoGpu': 'no GPU (CPU)',
        'roiFree': 'Free GPU memory now: {free} ({device}). A box that needs more is refused.',
        'roiFreeUnknown': 'The free GPU memory cannot be read on this device: the boxes are not checked against it.',
        'roiTooLarge': 'This box needs about {need} of GPU memory; {free} are free. Make it smaller or free the GPU.',
        'roiTooMany': 'at most {n} boxes',
        'buildup': 'Build-up below the skin',
        'buildupNote': 'physicsTmr10, microDiamondDerived and filmDerived always have it; on: the other ray profiles too, the dose of each beam building up over '
                       'the first 5 mm below the skin (Rogers & Bielajew 1985) and the skin table (oblique entries, collimator electrons); '
                       'physicsTps never (the exported doses show none). Only a profile of your own without it changes; such a run is not a '
                       'standard one for the DICOM RT agreement',
        'fromSaved': 'From the saved dose of each shot',
        'fromSavedNote': 'no engine: BED, structures and outputs again with the BED settings above',
        'sparseMaps': 'Dose and BED maps compact (only the voxels with a dose; the same numbers, far smaller; tools/mapFiles.py '
                      'writes the full grids)',
        'outputsBox': 'Outputs (always: summary, structure table, DVH table)', 'outRtdose': 'DICOM RT Dose (dose and BED)',
        'outHtml': 'Interactive report (HTML)', 'outNrrd': 'NRRD volumes (3D Slicer)', 'dicomPatient': 'Patient in the DICOM files',
        'dicomPatientNote': 'pseudonym: no name, ID or birth date; study, frame and plan UIDs are kept; patient as in the TPS: for re-import',
        'sourceAsk': ('With "patient as in the TPS" the DICOM RT Dose files carry the patient\'s name, ID, birth date and '
                      'study, so that a planning system files them with the patient.\n\nBEDMAP is research software: its '
                      'doses, BED and SFED are not for clinical decisions, and the files say so ("RESEARCH ONLY"). '
                      'Use the patient\'s identity anyway?'),
        'opt_fixed': 'fixed', 'opt_couch': 'couch movement', 'opt_auto': 'automatic', 'opt_rtplan': 'RTPLAN order',
        'opt_archive': 'archive order', 'opt_shortest': 'shortest path', 'opt_table': 'order table', 'opt_nearest': 'lowest shot, then the nearest',
        'spacing': 'Leksell grid voxels', 'spacingNote': 'automatic: 0.5 mm when the smallest target is below 4 cm³, else 1 mm (0.5 mm takes about 8 times longer)',
        'spc_auto': 'automatic', 'spc_1': '1 mm', 'spc_0.5': '0.5 mm',
        'opt_rtdose': 'RTDOSE grid', 'opt_leksell': 'Leksell box',
        'opt_pseudonym': 'pseudonym', 'opt_source': 'patient as in the TPS',
        'copy': 'Copy selected rows', 'copyAll': 'Copy whole table', 'none': 'none',
        'chk_gamma': 'RTDOSE check: Gamma {k} pass rate (%)', 'chk_band': 'RTDOSE check: |E - G| / G median where G > {lev} % of max (%)',
        'chk_dice': 'RTDOSE check: Dice of the 50 % isodose', 'chk_shift': 'RTDOSE check: Dice as an equivalent shift (mm)', 'chk_max': 'RTDOSE check: maximum dose, BEDMAP / RTDOSE (Gy)',
        'set_text': 'alpha/beta {ab:g} Gy; c {c:g}; repair half-lives {f:g} h and {sl:g} h',
        'rate_text': 'median {m:+.3f} % (min {lo:+.3f} %, max {hi:+.3f} %)', 'cursorNote': 'Type a value, or click or drag on a chart; on opening: D98 of the first structure.',
        'col_structure': 'Structure', 'col_role': 'Role', 'role_target': 'target', 'role_oar': 'organ at risk',
        'role_skull': 'skull', 'role_other': 'not defined', 'role_exclude': 'left out', 'col_contour': 'Contour (cm³)', 'col_voxels': 'Voxels', 'col_protraction': 'BED / BED (at once)',
        'openReport': 'Open report', 'noReport': 'This plan has no report.html (output "interactive report" was off).',
        'save': 'Save settings', 'saved': 'Saved.', 'saveAs': 'Save to file...', 'loadFrom': 'Load from file...',
        'defaults': 'Defaults',
        'runSel': 'Run selected plans', 'clearLog': 'Clear log', 'ready': 'Ready.', 'busy': 'A job is already running.',
        'stopSafe': 'Stop safely', 'stopNow': 'Stop now', 'resume': 'Resume', 'nothingRuns': 'Nothing is running.',
        'stopSafeInfo': 'The run stops when the plans it is computing now are finished; no new plan starts. Every plan finished is '
                        'kept. Resume computes the plans left later.',
        'stopSafeLog': '=== safe stop asked: the plans running finish, no new plan starts',
        'stopSafeStatus': 'Stopping after the plans running...',
        'stopNowAsk': 'Stop at once? The plans being computed now are lost and computed again on Resume; the plans finished '
                      'are kept.',
        'stopNowLog': '=== stopped at once',
        'stoppedSafe': 'Stopped on request. Resume computes the plans left.',
        'resumeNone': 'No plan run to resume in this output folder.',
        'resumeAllDone': 'Every one of the {n} plans of the last run is done; nothing to resume.',
        'resumeAsk': '{d} of the {n} plans of the last run are done; {k} left. Compute them now with the same settings?',
        'resumeLabel': 'Resume: {k} plans',
        'pickPlans': 'Select plans on the Data tab.', 'running': '{label}: running, {s}', 'notifyBox': 'Notifications',
        'notifyMode': 'Notify', 'notify_off': 'off', 'notify_silent': 'silent: when all is finished or you are needed',
        'notify_verbose': 'verbose: also every plan, sum and registration', 'ntfyTopic': 'ntfy topic or URL',
        'notifyScript': 'Or a script of your own', 'notifyScripts': 'Scripts', 'notifyTest': 'Test',
        'notifyNote': 'A topic (e.g. bedmap-yourname, sent to https://ntfy.sh/<topic>) or the full URL of an ntfy server. '
                      'Messages carry counts only, no names (an ntfy.sh topic can be read by anyone who knows it). The '
                      'script gets two arguments: the event (plan, '
                      'sum, registration, done, input) and the message; .py, .bat/.cmd, .sh, .command. Anything in '
                      'between the two modes: let the script decide.',
        'notifyNone': 'Give an ntfy topic or a script first.', 'notifySent': 'Sent.', 'notifyTestText': 'BEDMAP: a test notification',
        'notifyPlan': 'BEDMAP: {d}/{n} plans finished', 'notifyDone': 'BEDMAP: all finished', 'notifyReg': 'BEDMAP: a registration is ready to check',
        'notifyInput': 'BEDMAP needs you: {n} registration(s) to confirm', 'washAlpha': 'Colour wash', 'washMax': 'Scale top',
        'washFloor': 'Wash from (% of max dose)', 'sliceStructs': 'Structures ▾', 'noStructs': 'no structures (inventory of this plan?)',
        'viewReset': 'Reset view', 'savePng': 'Save PNG…', 'viewHint': 'wheel: zoom, drag: move', 'sumDone': '=== session sums finished, exit code {c}', 'eta': '{d}/{n} done, about {r} left, {t} in all, ends at {e}',
        'etaStart': '{d}/{n} done (the estimate comes after the first plan)', 'finished': '{label}: finished (code {c})',
        'logDone': '=== finished, exit code {c}, {s}\n', 'inventory': 'Inventory', 'nPlans': '{n} plans',
        'quitRunning': 'A job is running. Stop it and quit?',
        'plansList': 'Plans (output folder)', 'refresh': 'Refresh', 'openFolder': 'Open folder', 'exportCsv': 'Export CSV...', 'writeRtdose': 'Write DICOM RT Dose',
        'rtdoseWritten': 'Written into the run folder: {f}', 'rtdoseNot': 'Not written: {e}',
        'allPlans': 'All plans table (runs.md)', 'tabSummary': 'Summary', 'tabStructures': 'Structures',
        'tabDvh': 'DVH / BED / SFED', 'tabSlice': 'Slices', 'quantity': 'Quantity', 'value': 'Value',
        'noStructures': 'no structures.csv (plan without structures)', 'structures': 'Structures', 'volPct': 'Volume %',
        'dose': 'Dose', 'volumePct': 'Volume (%)', 'volumeCc': 'Volume (cm³)',
        'view_axial': 'Axial', 'view_coronal': 'Coronal', 'view_sagittal': 'Sagittal',
        'isodose': '  Isodose:', 'draw': 'Draw', 'toMax': 'Go to maximum', 'noArrays': 'no dose or BED map',
        'sliceTitle': '{view}, slice {i} / {n}   (white: {lev:g} {unit})', 'sliceTitleDiff': '{view}, slice {i} / {n}', 'noMd': 'runs.md does not exist yet.',
        'exportTo': 'Folder to copy the CSV files to', 'copied': '{n} files copied:\n{d}',
        's_plan': 'Plan', 's_nShots': 'Number of shots', 's_beamOnMin': 'Beam-on time (min)', 's_order': 'Delivery order',
        's_pauseModel': 'Pause model', 's_intervalSeconds': 'Pause between shots (s)', 's_maxDose': 'Maximum dose (Gy)',
        's_maxBed': 'Maximum BED ({gyab})', 'fxMaxBed': 'fraction {k} ({d})', 'fxPeak': 'maximum BED', 's_maxSfed': 'Maximum SFED (Gy): the dose that given at once has that BED', 's_V12totalMm3': 'V12 Gy (cm³)', 's_V12minusTargetsMm3': 'V12 Gy outside targets (cm³)',
        's_bedOf12': 'BED of 12 Gy given at once ({gyab})', 's_VbedOf12totalMm3': 'V(BED ≥ that level) (cm³)',
        's_Vsfed8totalMm3': 'V(SFED ≥ 8 Gy) (cm³)', 's_Vsfed8minusTargetsMm3': 'V(SFED ≥ 8 Gy) outside targets (cm³)',
        's_Vsfed10totalMm3': 'V(SFED ≥ 10 Gy) (cm³)', 's_Vsfed10minusTargetsMm3': 'V(SFED ≥ 10 Gy) outside targets (cm³)',
        's_Vsfed12totalMm3': 'V(SFED ≥ 12 Gy) (cm³)', 's_Vsfed12minusTargetsMm3': 'V(SFED ≥ 12 Gy) outside targets (cm³)', 's_treatmentDayGyPerMin': 'Dose rate of the engine, 16 mm, treatment day (Gy/min)',
        's_orderSensitivityPct': 'Other delivery orders, voxel median', 's_skull': 'Skull', 's_focusVsRtplanPct': 'Focus dose rate vs RTPLAN (%)',
        's_frameCheckMm': 'Frame check (mm)', 's_profile': 'Single-beam profile', 's_profileSha': 'Profile file sha',
        's_settings': 'BED constants', 's_bedrock': 'BEDROCK check', 's_flags': 'Flags', 's_check': 'RTDOSE check',
    },
    'tr': {
        'title': 'BEDMAP - Gamma Knife için voksel BED', 'language': 'Dil',
        'appearance': 'Görünüm', 'lookDefault': 'Varsayılan', 'lookDark': 'Koyu',
        'desktopEntry': 'Linux: BEDMAP uygulamalar arasında listelensin (dock simgesi)',
        'desktopAsk': "BEDMAP uygulamalarınız arasında, simgesi dock'ta olacak şekilde listelensin mi?\n\n"
                      'Bunu daha sonra Ayarlar\'dan değiştirebilirsiniz.',
        'pyRow': "Başlatıcıların Python'u:", 'pyFirst': 'buldukları ilk Python (README, Use)', 'pyUse': 'Bunu kullan',
        'pyChoose': 'Seç…', 'pyClear': 'Temizle', 'pyTitle': "BEDMAP'in açılacağı Python",
        'pyNote': 'Bir sonraki açılıştan başlayarak BEDMAP.bat, BEDMAP.command ve BEDMAP.sh bunu kullanır.',
        'pyBad': '{p} Python olarak çalıştırılamadı.', 'pyMissing': "{p} içinde BEDMAP'in gereksindiği {m} yok. Yine de kullanılsın mı?",
        'tabOutput': '6  Çıktı', 'outProfile': 'Profil:', 'outAll': 'hepsi', 'outSums': 'Seans toplamları', 'outRecalc': 'Yeniden hesapla',
        'outCopy': 'Tabloyu kopyala', 'outCsv': 'CSV kaydet...', 'outXlsx': 'Excel kaydet...', 'outCatalog': 'Katalog (Word)', 'outSearch': 'Ara:',
        'outNew': '+ sütun', 'outHint': 'Başlık hücresine katalogdan bir ad yazıp Enter\'a basın ya da sağdaki listeden bir '
        'büyüklüğe çift tıklayın (sonra başlıkta sayısını ya da bölgesini değiştirin). Sütunu taşımak için başlığı sürükleyin; '
        'kaldırmak için başlıkta sağ tık. Kırmızı: katalogda yok; turuncu: aynı ad iki kez.',
        'outDup': 'aynı ad birden çok kez (turuncu): {c}', 'outDupBlock': 'Bazı sütun adları birden çok kez geçiyor '
        '(turuncu): {c}. Önce bunları değiştirin; aynı adlı iki sütunlu bir tablo SPSS\'e girmez.',
        'outProgress': 'hesaplanıyor {i} / {n} ...', 'outDone': '{n} satır, {c} sütun', 'outOld': 'regions.npz olmayan {n} çalıştırma klasörü '
        '(tamamlanmamış çalıştırma): bölge sütunları planlar yeniden çalıştırılana kadar boş kalır.', 'outRemove': 'Kaldır',
        'outLeft': 'Sola taşı', 'outRight': 'Sağa taşı', 'outNoRuns': 'Bu çıktı klasöründe henüz çalıştırma yok.',
        'outRegions': 'bölgeler', 'outUnit': 'birim', 'outStatus_available': 'çalıştırmanın yazdığı',
        'outStatus_derived': 'çalıştırmanın yazdıklarından burada hesaplanır', 'outReset': 'Varsayılan sütunlar',
        'tabData': '1  Veri', 'tabSettings': '2  Ayarlar', 'tabRun': '3  Çalıştır', 'tabResults': '4  Sonuçlar', 'tabAgreement': '5  DICOM RT uyumu',
        'agOrder': 'Sırala:', 'agBy_treated': 'tedavi tarihi', 'agBy_analysed': 'analiz tarihi', 'agExport': 'Uyum raporunu dışa aktar',
        'agListExcluded': 'dışlananları listele', 'agTrend': 'Eğilim:',
        'agInfo': 'Özette {n} plan, {x} dışlandı; sayılmayan: standart olmayan {o} çalıştırma, aynı planların {d} eski çalıştırması.',
        'agFew': '{m} plan altında: yalnız gösterge.',
        'agOther': 'Diğer profiller için aynı karşılaştırma…', 'agOtherTitle': 'DICOM RT karşılaştırması, diğer profiller',
        'agProfile': 'Profil:', 'agNoOther': 'Bu çıktı klasöründe başka bir profilin çalıştırması yok.',
        'agNotStandard': 'DICOM RT uyumu değildir, farklı profil ile işlenmiştir.',
        'agHint': 'Yalnız standart çalıştırmalar listelenir (değiştirilmemiş profil dosyası, varsayılan doz ayarları), her plan bir kez. Özetten çıkarmak için tiki kaldırın (fantom, deneme); aralık için Shift+tık.', 'about': 'Hakkında',
        'aboutTitle': 'BEDMAP hakkında', 'orcid': 'ORCID', 'repository': 'Kaynak kod', 'bedrock': 'BEDROCK', 'allVersions': 'tüm sürümler',
        'toBeAdded': '(yayında eklenecek)', 'howToCite': 'Atıf',
        'citationPending': 'BEDMAP makalesi hazırlanıyor; yayımlanana kadar lütfen yazılıma atıf yapın (CITATION.cff).',
        'references': 'Kaynaklar', 'checkUpdates': 'Güncellemeleri denetle', 'close': 'Kapat',
        'drawName': 'Yeni yapının adı:', 'drawRole': '{n} rolü:', 'drawNoRun': 'Önce planı çalıştırın: yapı bir çalıştırmanın kesitlerine çizilir.',
        'drawInfo': '{n} çiziliyor: konturun noktalarına tıklayın, sağ tık ya da çift tık konturu kapatır; istediğiniz kadar '
                    'kesitte çizin (aradaki kesitler doldurulur). Orta tuş görüntüyü kaydırır. {s} kesitte {k} kontur.',
        'drawClose': 'Konturu kapat', 'drawUndo': 'Geri al', 'drawClearSlice': 'Bu kesiti temizle', 'drawSave': 'Kaydet', 'drawCancel': 'Vazgeç',
        'drawOneView': 'Bir yapı tek görünümde çizilir: başladığınız görünüme dönün.',
        'drawDrop': 'Çizilen konturlar atılsın mı?', 'drawEmpty': 'Henüz kapalı kontur yok.', 'drawLegend': '{n} (çiziliyor)',
        'extraAdd': 'Yapı ekle:', 'extraDraw': 'Çiz…', 'extraLabels': 'Etiket hacmi (FreeSurfer)…', 'extraStl': 'STL…',
        'extraPlanning': 'planlama görüntüleri', 'extraSeries': 'Üretildiği seri', 'extraImport': 'İçe aktar',
        'extraLabelsTitle': 'Etiket hacminden yapılar', 'extraLabelFiles': 'Etiket hacimleri (.mgz .mgh .nii .nii.gz)',
        'extraLabelsNote': 'Etiketleri seçin (birden çoğu için Ctrl / Shift); her biri bir yapı olur. Hacim, üretildiği '
                           'serinin uzayında olmalı (FreeSurfer: aseg.mgz, aparc+aseg.mgz ...): o seri planlama '
                           'görüntüleri ya da çakıştırması onaylanmış bir takip serisidir.',
        'extraPickLabels': 'En az bir etiket seçin.',
        'extraStlTitle': 'STL yüzeylerinden yapılar',
        'extraStlNote': '{n} dosya; her kapalı yüzey bir yapı olur. Koordinatlar mm, aşağıdaki serinin hasta '
                        'koordinatlarında (DICOM: x sola, y arkaya = LPS; ya da RAS, x ve y ters yönde).',
        'extraLps': 'DICOM hasta koordinatları (LPS)', 'extraRas': 'RAS',
        'extraNoFrame': 'Kaydedildi ama çalıştırmalara konmadı (plana dönüşümü yok: planı çalıştırın ya da serisinin '
                        'çakıştırmasını onaylayın): {n}',
        'extraOnSlices': 'Çizilen ya da içe aktarılan yapı Kesit sekmesinde gösterilir (orada Yapılar menüsünde işaretlendi).',
        'dataElsewhere': 'Bu çıktı klasörünün veri klasörü bu bilgisayarda yok:\n{p}\n\nÇıktı, DICOM RT uyumu, Sonuçlar ve DVH onsuz '
                         'da çalışır; yeni çalıştırmalar, kesitlerin altında MR görmek ve çakıştırmalara bakmak için ise '
                         'gereklidir. Aynı veri klasörünün bu bilgisayarda nerede olduğunu göstermek ister misiniz?',
        'dataElsewhereTitle': 'Bu bilgisayardaki veri klasörü',
        'updateNewer': 'Daha yeni bir BEDMAP çıkmış: {n} (bu sürüm {v}). Sayfası açılsın mı?',
        'updateNone': 'Bu BEDMAP ({v}) son sürüm ({n}).',
        'updateFailed': 'Öğrenilemedi ({e}). Sürümler sayfası açılsın mı?',
        'refDose': 'Doz formalizmi ve kaynak geometrisi', 'refSkull': 'Kafatası ölçüm aracı (SSI) geometrisi', 'refBed': 'BED denklemi',
        'refProfiles': 'Tek ışın profilleri', 'refValidation': 'Doğrulama verisi', 'refDecay': "Co-60 yarı ömrü (TPS'deki gibi)",
        'aboutLine': 'Biologically Effective Dose Mapping & Analysis Package: Leksell Gamma Knife planları için atış başına doz ve voksel biyolojik etkin doz',
        'version': 'Sürüm', 'author': 'Geliştiren', 'contact': 'İletişim', 'licence': 'Lisans',
        'licenceText': 'GNU Affero Genel Kamu Lisansı, sürüm 3 veya sonrası', 'developedIn': "Türkiye'de geliştirildi",
        'notDevice': 'Tıbbi cihaz değildir. Yalnız araştırma içindir, klinik kullanım için değildir.',
        'system': 'Bu bilgisayar', 'gpuYes': 'GPU: {name}, {v}', 'gpuNo': 'GPU: yok, doz CPU\'da hesaplanır',
        'showLicence': 'Lisans', 'showDisclaimer': 'Sorumluluk reddi', 'showCitation': 'Atıf',
        'dataFolder': 'Veri klasörü (.lgp arşivleri ve DICOM-RT dışa aktarımları)', 'outFolder': 'Çıktı klasörü', 'browse': 'Seç...', 'showFolder': 'Aç',
        'folderMissing': 'Bu klasör yok (henüz oluşmadı): {p}',
        'runInventory': 'Envanteri çıkar', 'reloadInventory': 'Envanteri yeniden oku', 'selTreated': 'Çalıştırılabilirleri seç',
        'selAll': 'Hepsini seç', 'selNone': 'Seçimi kaldır', 'noInventory': 'envanter yok',
        'inventoryMissing': 'Envanter bulunamadı:\n{p}\nÖnce "Envanteri çıkar".', 'noDataFolder': 'Veri klasörü yok:\n{p}',
        'inventoryInfo': '{n} plan, {k} seçili; kök: {root}',
        'stExported': 'Dışa aktarıldı', 'stDraft': 'Taslak/Anonim', 'stDicom': 'DICOM-RT dışa aktarımı, arşivsiz', 'stState': 'Durum {s}', 'stRtApproved': 'RTPLAN onaylı',
        'stRtNotApproved': 'RTPLAN onaysız', 'stRtMissing': 'RTPLAN yok',
        'stUnknown': 'durum {s}',
        'colPlan': 'Plan', 'colArchive': 'Arşiv', 'colState': 'Durum', 'colDate': 'Tarih', 'colShots': 'Atış', 'colBeamOn': 'Işınlama (dk)',
        'colColl': 'Kolimatör', 'colMixed': 'Karışık/bloklu', 'colSkull': 'Kafatası', 'colRtplan': 'RTPLAN', 'colRtdose': 'RTDOSE',
        'colEngine': 'Algoritma', 'colFlags': 'Uyarılar', 'yes': 'var', 'colObjects': 'Yapılar (tanımlamak için tıklayın)',
        'objectsOld': 'envanteri yeniden çıkarın (yapı listesi yok)', 'objectsTitle': '{p} yapıları', 'objectsSource': 'rtss: RTSTRUCT dışa aktarımından (varsa her zaman öncelikli); lgp: arşivde çizilmiş ama dışa aktarılmamış.',
        'objSlot': 'Slot (renk)', 'objFine': '0,25 mm',
        'objFineNote': '0,25 mm: yapının istatistikleri ayrıca konturunun içindeki 0,25 mm aralıklı noktalarda da hesaplanır '
                       '(ikinci satır, "<ad> (0.25 mm)"); koklea gibi küçük yapılar için. Seçim slota göredir (oar1, tgt2 ...): '
                       'her planda aynı slot; ayarlarla kaydedilir.',
        'structColours': 'Yapı renkleri…', 'structColoursTitle': 'Yapı renkleri',
        'structColoursNote': 'Her slotun her planda tek bir rengi vardır: Kesitler ve DVH sekmelerinde, yapı görünümünde ve plan '
                             'raporunda. Slot, yapının planındaki hedefler (hedef no.), risk organları ya da tanımsız yapılar '
                             'arasındaki yeridir. Değiştirmek için bir renge tıklayın.',
        'slotSkull': 'Kafatası', 'slotSsi': 'SSI kafatası modeli', 'slotTgt': 'Hedef {n}', 'slotOar': 'Risk organı {n}',
        'slotOther': 'Tanımsız {n}', 'slotNone': '-',
        'objName': 'Plandaki adı', 'objType': 'Plandaki tipi', 'objRole': 'Tanım', 'objLabel': 'Sonuçlarda görünecek ad (önekten sonra)', 'objTargetNo': 'Hedef no.',
        'objTargetNote': 'Hedef no. (yalnız hedefler): Çıktı sekmesinde tgt1, tgt2 ... Aynı numaralı iki hedef orada tek '
                         'hedeftir (birleşimleri). Boş: liste sırasıyla sıradaki boş numara.',
        'objNote': 'Planlama sistemindeki adlandırma ve tip hatalarını düzeltir. Burada hedef olarak tanımlananlar hedef dışı '
                   'V12' + chr(39) + 'den çıkarılır; dahil edilmeyenler sonuçlarda görünmez. Roller ve hedef '
                   'numaraları Çıktı sekmesinde hemen, bütün değişiklikler çalıştırmanın kendi dosyalarında bir sonraki '
                   'çalıştırmada geçerli olur.',
        'objDefaults': 'Plandaki hâline dön', 'objSave': 'Kaydet', 'mrUnder': 'MR altlığı:',
        'colMr': 'Takip / seans MR', 'colSession': 'Seans',
        'sumOf': 'Seansları toplanan hasta', 'sumRef': 'referans: toplam bu planın Leksell koordinatlarında', 'sumMaxT': 't{t} maksimum BED ({gyab})',
        'sessTree': 'Seans ağacı…', 'sessTitle': '{p}: seanslar içindeki yeri',
        'sessIntro': 'Tedavi t (yıllar arayla seanslar), aşama s (hacim aşamalı tedavi), fraksiyon f. Bir hastanın buraya yerleştirilen '
                     'planları, çalıştırmaları bitip çakıştırmaları onaylanınca voksel voksel toplanır. ALPHA-t2-s1-f1.lgp '
                     'gibi adlar bunu pencereye gerek kalmadan belirler.',
        'sess_t': 'Tedavi t', 'sess_s': 'Aşama s', 'sess_f': 'Fraksiyon f', 'sessInclude': 'hastanın seans toplamına dahil',
        'sessUnnamed': 'Arşiv adı adlandırma kuralına uymuyor: plan ancak burada yerleştirilince toplama girer.',
        'sessBack': 'Arşiv adına göre', 'sessNode': 'Hasta / t / s / f / Plan', 'sessState': 'Toplam',
        'sessTreeNote': 'Arşiv adlarından (ALPHA-t1-s2-f1.lgp) ya da "Seans" sütununda verilen yerlerden. '
                        'Yerini değiştirmek için plana çift tıklayın.',
        'sessReady': '{p}: hazır', 'sessWaiting': '{p}: çalıştırılacak {r} plan, onay bekleyen {c} çakıştırma, {x} reddedilmiş',
        'sessNoStack': '; kayıtlı görüntü yığını olmayan {n} plan: tek bir koordinat sistemine taşınamaz',
        'sessAlone': 'tek plan: toplam yok', 'sessOut': 'toplama dahil değil', 'sessRun': 'seans toplamları ({n} hasta)',
        'sessSumNow': 'Hazır olanları topla (eksik çakıştırmaları kuyruğa al)', 'mrCell': '{n} seçili: ✓{ok} ?{ask} …{wait} ✗{bad}', 'mrNone': '{c} seri',
        'mrNoCands': 'Veri klasöründe bu hastanın başka görüntü serisi yok (takip MR' + chr(39) + 'ı, diğer seanslar).',
        'mrTitle': '{p}: hastanın diğer görüntü serileri',
        'mrIntro': 'Bu planın planlama görüntülerine çakıştırılacak serileri işaretleyin (takip MR' + chr(39) + 'ı, başka bir seansın görüntüleri). '
                   'Bir arşiv seriyi bu plana bağlıyorsa TPS' + chr(39) + 'nin kendi çakıştırması kullanılır; yoksa kendi rijit '
                   'çakıştırmamız (SimpleITK). Her çakıştırma size gösterilir, yalnız onayladığınızda kullanılır '
                   '(kontrol etmeden onaylama açık değilse).',
        'mrNoSitk': 'SimpleITK yüklü değil: yalnız bir arşivin bu plana bağladığı seriler çakıştırılabilir (pip install SimpleITK).',
        'mrDate': 'Tarih', 'mrDesc': 'Seri', 'mrSlices': 'Kesit', 'mrKind': 'Kaynak', 'mrState': 'Çakıştırma',
        'mrBefore': '(tedaviden önce)', 'mrKind_series': 'veri klasörü', 'mrKind_stack': 'başka planın arşivi',
        'mrState_queued': 'sırada', 'mrState_computing': 'hesaplanıyor', 'mrState_computed': 'onay bekliyor', 'mrState_confirmed': 'onaylandı',
        'mrState_rejected': 'reddedildi', 'mrState_failed': 'başarısız', 'mrSaveRun': 'Kaydet ve şimdi çakıştır',
        'mrPending': 'Onay bekleyen çakıştırma: {n}', 'mrWorking': ' (hesaplanan: {n})', 'mrFailedLog': 'çakıştırma başarısız ({p}): {e}',
        'mrFollowShort': 'çakıştırılmış:', 'mrFollowTag': '[takip m{m}]',
        'cfTitle': 'Çakıştırmayı onayla', 'cf_blend': 'karışım', 'cf_checker': 'dama tahtası', 'cfMix': 'Seri:', 'cf_lens': 'mercek', 'cfLensSize': 'Mercek (mm):', 'cfLensSwap': 'içi / dışı değiştir',
        'cfHint': 'yeşil: planlama görüntüleri, macenta: çakıştırılan seri, örtüştükleri yer gri. Bir kesite tıklamak diğer ikisini oraya taşır.',
        'cfConfirm': 'Onayla', 'cfReject': 'Reddet', 'cfLater': 'Sonra', 'cfCount': 'onay bekleyen: {n}',
        'frCheck': 'Çerçeveleri denetle ({n} bekliyor)', 'frTitle': 'İşaretleyici çubuklardan çerçeve',
        'frHint': 'Halkalar, bulunan çubukların planlama MR\'ının bu kesitlerini kestiği yerleri gösterir: iki yanda da '
                  'işaretleyici plakalarının parlak noktalarının üstüne oturmalıdır (aradaki nokta çapraz çubuktur, işaretlenmez). Onaylanırsa çerçevenin dönüşü çubuklardan alınır; '
                  'reddedilirse çerçeve görüntü eksenlerine hizalı kabul edilir.',
        'frInfo': 'eğim {a:.2f} derece (pitch {p:+.2f}, roll {r:+.2f}, yaw {y:+.2f}); çubuk rms {rms:.2f} mm, plakalar arası {sep:.1f} mm '
                  '(nominal 190), {n} çubuk, dış bant {b:g} mm',
        'frConfirm': 'Onayla', 'frReject': 'Reddet', 'frLater': 'Sonra', 'frCount': '{n} bekliyor', 'frSlice': 'z {z:.1f} mm kesiti',
        'frNone': 'Bakılacak çerçeve ölçümü yok.', 'frNoSeries': 'planın planlama MR\'ı veri klasöründe yok',
        'frUnchecked': '(bakılmadan onaylandı)',
        'frState_none': 'çerçeve çubukları henüz ölçülmedi', 'frState_computed': 'çerçeve çubukları bakılmayı bekliyor (Çerçeveleri denetle)', 'frState_confirmed': 'çerçeve işaretleyici çubuklardan ✓',
        'frState_rejected': 'çerçeve çubukları reddedildi: çerçeve görüntülere hizalı', 'frState_notFound': 'çerçeve çubuğu bulunamadı: çerçeve görüntülere hizalı',
        'cfNext': 'Sonraki', 'cfReview': 'Çakıştırmaları kontrol et', 'cfReviewTitle': 'Karar verilmiş çakıştırmaları kontrol et',
        'cfReviewCount': '{n} karar verilmiş, {u} tanesi bakılmadan onaylı; şimdi bakılan {k}',
        'cfReviewNote': 'Değiştirilen bir karar yapılmış toplamları yenilemez: yeniden toplayın (Seans ağacı).',
        'cfUnchecked': 'bakılmadan onaylandı', 'cfNoneDecided': 'Henüz karar verilmiş çakıştırma yok.',
        'autoConfirm': 'Çakıştırmaları kontrol etmeden onayla',
        'autoConfirmAsk': 'Şu an bekleyen ve bu işaretliyken hesaplanacak her çakıştırma bakılmadan onaylanacak ve toplamlar '
                          'bunları kullanacak.\n\nYanlış bir çakıştırma bir seansın dozunu yanlış yere taşır. Hepsi kontrol '
                          'edilmedi olarak işaretlenir; sonra "Çakıştırmaları kontrol et" ile bakın.\n\nDevam edilsin mi?',
        'autoConfirmLog': '{n} çakıştırma bakılmadan onaylandı (sonra kontrol edin: "Çakıştırmaları kontrol et")',
        'cfMethod_archive': 'TPS' + chr(39) + 'nin çakıştırması (seri bu planın arşivindeki bir yığın)',
        'cfMethod_sharedStack': 'TPS' + chr(39) + 'nin çakıştırmaları birleştirildi (başka bir arşiv bu arşivle ortak bir görüntü yığını taşıyor)',
        'cfMethod_mutualInfo': 'kendi çakıştırmamız: rijit, Mattes karşılıklı bilgi (SimpleITK)',
        'cfMi': 'MI {a:.3f} → {b:.3f}; dönme {r:.1f}°, hacim merkezi {d:.1f} mm kaydı; başlangıç: {i}; {s:.0f} s',
        'cfInit_identity': 'aynı koordinat sistemi', 'cfInit_centres': 'görüntü merkezleri hizalandı',
        'cfKept': 'bulunan en iyi konum başlangıç konumundan daha kötü çıktı: başlangıç konumu gösteriliyor',
        'cfPlane_axial': 'aksiyel', 'cfPlane_coronal': 'koronal', 'cfPlane_sagittal': 'sagital',
        'mrMissing': 'Bu sonucun arşivinden planlama görüntüleri okunamadı ({e}). Bu çıktı klasörünün envanterini yükleyin.', 'objShow': 'Göster', 'noImages': 'Arşivde çakıştırılmış görüntü serisi yok.',
        'modelBox': 'Tek ışın profilleri (profiles klasöründeki dosyalar; bir ya da birkaçını seçin, her biri ayrı sonuç verir)',
        'profileNote': 'physicsTmr10: varsayılan; TMR 10 ışın modelinde fizikten türetilmiş ışınlar. '
                     'physicsTps: planlama sisteminin dozunun taklidi, TPS ile karşılaştırmanın '
                     'referansı; RTDOSE ile Gamma karşılaştırması açıkken zorunlu. Diğer profiller '
                     'kendi Gamma sonuçlarını onunkiyle yan yana gösterir. Kendi profiliniz: '
                     'profiles/ klasörüne bir dosya koyun (docs/profiles.md).',
        'noProfile': '2 Ayarlar sekmesinde en az bir tek ışın profili seçin.',
        'outputName': 'Sonuç klasörlerinin adı', 'name_pseudonym': 'takma ad ve plan (P-006_anonymized)',
        'name_archive': '.lgp dosyasının adı', 'outputNameNote': 'dosya adları kimlik taşıyabilir: anonim dışa aktarımlarda kullanın',
        'skipDone': 'Daha önce hesaplanmış plan ve profilleri atla (durdurulan çalıştırmaya devam)',
        'refCol': '{p} ile', 'skullExport': '*Skull (RTSTRUCT)', 'skullAuto': 'otomatik (ışınlar *Skull içinden giriyorsa o, değilse SSI)', 'skullNone': 'yok: çalıştırılamaz',
        'skullHint': 'Kafa modelini seçmek için Kafatası hücresine, yapıları tanımlamak için Yapılar hücresine tıklayın. '
                     'Turuncu: RTPLAN onaylı değil (taslak, uygulanan plan olmayabilir).',
        'inventoryRunning': 'Envanter oluşturuluyor... (kaydı Çalıştır sekmesinde)',
        'bedBox': 'BED sabitleri (Millar-Canney denklem 21; varsayılan Pop 2000 / BEDROCK)',
        'alphaBeta': 'alfa/beta', 'partition': 'c (yavaş onarım ağırlığı)', 'fastHalfLife': 'Hızlı onarım yarı ömrü',
        'slowHalfLife': 'Yavaş onarım yarı ömrü', 'hours': 'saat',
        'tissues': 'Dokular (kendi BED sabitleriyle)', 'tissueName': 'Ad', 'tissueAdd': 'Ekle...', 'tissueEdit': 'Düzenle...',
        'tissueDelete': 'Sil', 'tissueTitle': 'Doku', 'tissueDefault': 'yukarıdaki sabitler',
        'tissueFastShort': 'T½ hızlı', 'tissueSlowShort': 'T½ yavaş',
        'targetTissue': 'Hedeflerin dokusu', 'oarTissue': 'Risk altındaki organların dokusu',
        'tissueNote': 'Bir yapı kendi dokusunu (yapı tablosu), yoksa rolününkini alır. BED haritası, kafatası ve toplamlar yukarıdaki '
                      'sabitlerle kalır; her başka dokunun BED\'i kendi yapılarına yazılır.',
        'tissueBadName': 'Doku adı harf, rakam, boşluk, - ya da _ olmalı ve başka bir dokunun adı olmamalı.',
        'tissueBadNumber': 'alfa/beta, c ve yarı ömürler 0\'dan büyük sayılar olmalı.',
        'objTissue': 'Doku', 'tissueByRole': 'rolüne göre',
        'calibBox': 'Arşivi olmayan planların doz hızı', 'calibrationGyPerMin': 'Kalibrasyon doz hızı',
        'calibrationDate': 'Ölçüm tarihi', 'calibDateNote': 'YYYY-AA-GG',
        'calibBad': "Kalibrasyon: doz hızını (0'dan büyük bir sayı, Gy/dk) ve tarihini (YYYY-AA-GG) birlikte verin ya da ikisini de boş bırakın.",
        'calibNote': 'Cihazın kalibrasyon doz hızı (16 mm, 80 mm fantomun merkezinde) ve tarihi: TPS gibi her tedavi '
                     "tarihine bozundurulur. Boş: RTPLAN'ın odak doz hızlarından alınır (atışların medyanı). Arşivi olan "
                     'planlar her zaman arşivinkini alır.',
        'deliveryBox': 'Uygulama', 'interval': 'Atışlar arası boşluk (sabit model)', 'pauseModel': 'Boşluk modeli',
        'couchSpeed': 'Masa hızı (masa modeli)', 'couchOverheadSeconds': 'Atış başına ek süre (masa modeli)', 'order': 'Uygulama sırası',
        'orderNote': 'otomatik: sıra tablosu varsa o (sektör tablosunun sıra sütunu ya da <arşiv>.order.csv), yoksa dışa aktarıldıysa RTPLAN sırası, yoksa en alttaki atıştan en yakına',
        'tables': 'Dışa aktarımın yanındaki tablolar', 'tablesNote': 'arşivi olan planlar için; arşivi olmayan plan tablolarını her zaman kullanır',
        'tables_ignore': 'arşivdeki değerler', 'tables_use': 'tablolar, arşivin yerine (deneme)',
        'compareOrders': 'Diğer uygulama sıralarını karşılaştır', 'compareOrdersNote': 'BED haritaları da (Sonuçlar, Kesit); daha uzun',
        'orderNotComputed': 'hesaplanmadı (Ayarlar: diğer uygulama sıralarını karşılaştır)',
        'orderShown': 'sıra: {o}', 'orderAgainst': '{o}: {c} ile fark (%)', 'orderChange': '{q}, seçilen sıraya göre değişim (%)',
        'geomBox': 'Geometri ve hesap', 'grid': 'Izgara', 'reach': 'Atış çevresinde erişim',
        'cpuMode': "CPU'da doz", 'cpu_reference': 'referans (çift duyarlık)',
        'cpu_fast': 'hızlı (tek duyarlık, 2 mm kafa giriş ızgarası)',
        'cpuModeNote': "GPU yoksa: hızlı mod 1,3-2 kat çabuk, referansın %0,01'i içinde",
        'memory': 'Bellek kullanımı', 'mem_auto': 'otomatik', 'mem_low': 'düşük (büyük diziler geçici dosyalarda)', 'mem_normal': 'normal',
        'memoryNote': 'hepsinde sayılar aynı; otomatik: {limit:g} GB altında düşük (bu bilgisayar: {total}, yani {mode})',
        'jobs': 'Aynı anda çalışan plan', 'jobsNote': '0: otomatik (GPU varsa ve boş bellek iki plana, her biri ~7 GB, yetiyorsa 2; yoksa 1)',
        'gpu': 'GPU kullan', 'gpuNone': 'GPU bulunamadı (wgpu ile Vulkan, Metal ya da Direct3D 12): doz CPU ile hesaplanır', 'gamma': 'RTDOSE ile Gamma karşılaştırması', 'gammaCriteria': 'Gamma ölçütleri',
        'gammaNote': '"yüzde,mm" boşlukla ayrılmış, ör. 2,1 3,1', 'bedrockPath': 'BEDROCK klasörü',
        'fullTail': 'Tam düşük doz kontrolü (araştırma)', 'fullTailNote': 'varsayılan kapalı; yavaş ve büyük dosyalar',
        'tailFloorPct': 'Tam kontrolün alt sınırı',
        'tailFloorNote': '% en yüksek doz (yalnız tam kontrolde)',
        'fullTailWarn': 'Yalnız araştırma ve motorun stres testleri için: alttaki sınıra kadar her RTDOSE vokselinde, atışlara uzaklığa '
                        'bakmadan doz; doz bandı başına global ve yerel gamma. Çalıştırmalar çok daha uzun sürer '
                        've büyük dosyalar yazar.',
        'fullTailConfirm': 'Planlar tam gamma kontrolüyle, en yüksek dozun %{f:g}\'ine kadar çalıştırılacak. Süre çok uzayabilir '
                           '(Ayarlar\'ı kontrol edin). Onaylıyor musunuz?',
        'bedrockNote': 'BED için gerekli; boşsa BEDROCK_HOME ya da BEDMAP\'in yanındaki BEDROCK klasörü',
        'bedrockFound': 'bulundu: {p}', 'bedrockMissing': 'bulunamadı; bakılan yerler: {p}', 'bedrockElsewhere': 'verilen klasörde yok; bulunan: {p}',
        'bedrockBroken': 'yüklenemiyor ({p}): {e}', 'badNumber': 'Sayı değil: {f}', 'openFailed': '{p} açılamadı: {e}', 'followMissing': 'Takip serisi okunamadı ({e}).',
        'outShots': 'Her atışın dozu (motorsuz yeniden hesaplama için)',
        'shots_off': 'saklanmaz', 'shots_bed': 'BED\'in hesaplandığı yerde (plan başına birkaç MB)',
        'shots_all': 'dozun hesaplandığı her yerde (plan başına onlarca–yüzlerce MB)',
        'pksOutputFactors': 'PKS halka çıktı faktörleri',
        'pksOf_own': 'motorun kendi (varsayılan)', 'pksOf_published': "yayımlanmış (Yuan 2016)",
        'pksOutputFactorsNote': "yayımlanmış değerler: TPS'ninkiyle aynı doz düzeyi için (4 mm'de %1'e kadar fark); DICOM RT uyumu için standart çalıştırma değil",
        'roiBoxes': 'PKS ROI kutuları (0,25 mm)', 'roiBox': 'Kutu (yapı ya da Leksell mm merkez)', 'roiSize': 'Boyut',
        'roiVram': 'GPU belleği (VRAM)', 'roiAdd': 'Ekle', 'roiDelete': 'Kaldır',
        'roiEntryHint': 'Bir kutu: YAPI[:pay mm] (plandaki bir yapının çevresi, aksi belirtilmezse 2 mm geniş) ya da x,y,z,sx,sy,sz '
                        '(merkez ve boyut, Leksell mm; bir kenar en çok 40 mm).',
        'roiNote': 'Kutunun içinde PKS her ışını 0,25 mm ızgarada hesaplar (çekirdek gibi küçük bir hedef için); kutu kendi 0,25 mm '
                   'doz ızgarasını alır (roiBox<k>.npz). Bellek, kutunun boyutundan PKS\'nin çalıştığı GPU için hesaplanır. '
                   'Yalnızca PKS profilleri; DICOM RT uyumu için standart çalıştırma değil.',
        'roiAtRun': 'çalıştırmada (yapı)', 'roiNoGpu': 'GPU yok (CPU)',
        'roiFree': 'Şu an boş GPU belleği: {free} ({device}). Daha fazlasını isteyen kutu reddedilir.',
        'roiFreeUnknown': 'Bu aygıtta boş GPU belleği okunamıyor: kutular buna göre denetlenmez.',
        'roiTooLarge': 'Bu kutu yaklaşık {need} GPU belleği ister; {free} boş. Kutuyu küçültün ya da GPU\'yu boşaltın.',
        'roiTooMany': 'en çok {n} kutu',
        'buildup': 'Cilt altı birikim',
        'buildupNote': "physicsTmr10, microDiamondDerived ve filmDerived'da hep açık; açık: diğer ışın profillerinde de her ışının dozu cildin altındaki ilk 5 mm "
                       "boyunca birikir (Rogers & Bielajew 1985) ve cilt tablosu uygulanır (eğik giriş, kolimatör elektronları); physicsTps'te "
                       "hiç uygulanmaz (dışa aktarılan dozlarda görülmüyor). Yalnız kendi eklediğiniz, birikimi olmayan bir profil değişir; o çalıştırma DICOM RT uyumu için "
                       "standart sayılmaz",
        'fromSaved': 'Atışların saklanan dozlarından',
        'fromSavedNote': 'motorsuz: BED, yapılar ve çıktılar yukarıdaki BED ayarlarıyla yeniden',
        'sparseMaps': 'Doz ve BED haritaları sıkı (yalnız doz alan vokseller; aynı sayılar, çok daha küçük; tools/mapFiles.py '
                      'tam ızgarayı yazar)',
        'outputsBox': 'Çıktılar (her zaman: özet, yapı tablosu, DVH tablosu)', 'outRtdose': 'DICOM RTDOSE dosyaları (doz ve BED)',
        'outHtml': 'Etkileşimli rapor (HTML)', 'outNrrd': 'NRRD hacimleri (3D Slicer)', 'dicomPatient': 'DICOM dosyalarında hasta',
        'dicomPatientNote': 'takma ad: ad, kimlik no ve doğum tarihi yok; çalışma, çerçeve ve plan UID\'leri kalır; TPS\'deki hasta: geri yükleme için',
        'sourceAsk': ('"TPS\'deki hasta" seçilirse DICOM RT Dose dosyaları hastanın adını, kimlik numarasını, doğum '
                      'tarihini ve çalışmasını taşır; planlama sistemi onları hastanın altına koyar.\n\nBEDMAP bir araştırma '
                      'yazılımıdır: dozları, BED ve SFED klinik kararlar için değildir, dosyalar da bunu yazar ("RESEARCH '
                      'ONLY"). Yine de hastanın kimliği kullanılsın mı?'),
        'opt_fixed': 'sabit', 'opt_couch': 'masa hareketine göre', 'opt_auto': 'otomatik', 'opt_rtplan': 'RTPLAN sırası',
        'opt_archive': 'arşiv sırası', 'opt_shortest': 'en kısa yol', 'opt_table': 'sıra tablosu', 'opt_nearest': 'en alttaki atış, sonra en yakını',
        'spacing': 'Leksell ızgara vokseli', 'spacingNote': 'otomatik: en küçük hedef 4 cm³ altındaysa 0,5 mm, değilse 1 mm (0,5 mm yaklaşık 8 kat uzun sürer)',
        'spc_auto': 'otomatik', 'spc_1': '1 mm', 'spc_0.5': '0,5 mm',
        'opt_rtdose': 'RTDOSE ızgarası', 'opt_leksell': 'Leksell kutusu',
        'opt_pseudonym': 'takma ad', 'opt_source': 'TPS\'deki hasta',
        'copy': 'Seçili satırları kopyala', 'copyAll': 'Tüm tabloyu kopyala', 'none': 'yok',
        'chk_gamma': 'RTDOSE kontrolü: Gamma {k} geçme oranı (%)', 'chk_band': 'RTDOSE kontrolü: |E - G| / G medyanı, G > maksimumun %{lev}\'i (%)',
        'chk_dice': 'RTDOSE kontrolü: %50 izodoz Dice', 'chk_shift': 'RTDOSE kontrolü: Dice eşdeğer kayması (mm)', 'chk_max': 'RTDOSE kontrolü: maksimum doz, BEDMAP / RTDOSE (Gy)',
        'set_text': 'alfa/beta {ab:g} Gy; c {c:g}; onarım yarı ömürleri {f:g} saat ve {sl:g} saat',
        'rate_text': 'medyan {m:+.3f} % (en az {lo:+.3f} %, en çok {hi:+.3f} %)',
        'cursorNote': 'Değer yazın ya da grafikte tıklayıp sürükleyin; açılışta ilk yapının D98 değeri.',
        'col_structure': 'Yapı', 'col_role': 'Tanım', 'role_target': 'hedef', 'role_oar': 'risk organı',
        'role_skull': 'kafatası', 'role_other': 'tanımsız', 'role_exclude': 'dahil edilmez', 'col_contour': 'Kontur (cm³)', 'col_voxels': 'Voksel', 'col_protraction': 'BED / BED (anlık)',
        'openReport': 'Raporu aç', 'noReport': 'Bu planın report.html dosyası yok ("etkileşimli rapor" çıktısı kapalıydı).',
        'save': 'Ayarları kaydet', 'saved': 'Kaydedildi.', 'saveAs': 'Dosyaya kaydet...', 'loadFrom': 'Dosyadan yükle...',
        'defaults': 'Varsayılanlar',
        'runSel': 'Seçili planları çalıştır', 'clearLog': 'Günlüğü temizle', 'ready': 'Hazır.',
        'stopSafe': 'Güvenli durdur', 'stopNow': 'Hemen durdur', 'resume': 'Devam et', 'nothingRuns': 'Çalışan bir işlem yok.',
        'stopSafeInfo': 'Çalıştırma, şu an hesaplanan planlar bitince durur; yeni plan başlamaz. Biten her plan saklanır. Kalan '
                        'planları sonra Devam et hesaplar.',
        'stopSafeLog': '=== güvenli durdurma istendi: çalışan planlar biter, yeni plan başlamaz',
        'stopSafeStatus': 'Çalışan planlar bitince duracak...',
        'stopNowAsk': 'Hemen durdurulsun mu? Şu an hesaplanan planlar kaybolur ve Devam et ile yeniden hesaplanır; biten planlar '
                      'saklanır.',
        'stopNowLog': '=== hemen durduruldu',
        'stoppedSafe': 'İstek üzerine durdu. Devam et kalan planları hesaplar.',
        'resumeNone': 'Bu çıktı klasöründe sürdürülecek bir plan çalıştırması yok.',
        'resumeAllDone': 'Son çalıştırmanın {n} planının hepsi bitmiş; sürdürülecek bir şey yok.',
        'resumeAsk': 'Son çalıştırmanın {n} planından {d} tanesi bitmiş; {k} plan kaldı. Aynı ayarlarla şimdi hesaplansın mı?',
        'resumeLabel': 'Devam: {k} plan',
        'busy': 'Bir işlem zaten çalışıyor.', 'pickPlans': '1 Veri sekmesinde plan seçin.', 'running': '{label}: çalışıyor, {s}', 'notifyBox': 'Bildirimler',
        'notifyMode': 'Bildirim', 'notify_off': 'kapalı', 'notify_silent': 'sessiz: her şey bitince ya da size gerek olunca',
        'notify_verbose': 'ayrıntılı: her plan, toplam ve çakıştırmada da', 'ntfyTopic': 'ntfy konusu ya da adresi',
        'notifyScript': 'Ya da kendi betiğiniz', 'notifyScripts': 'Betikler', 'notifyTest': 'Dene',
        'notifyNote': 'Bir konu (ör. bedmap-adiniz; https://ntfy.sh/<konu> adresine gider) ya da bir ntfy sunucusunun tam adresi. '
                      'Mesajlarda ad yoktur, yalnız sayılar bulunur (bir ntfy.sh konusunu, adını bilen herkes okuyabilir). '
                      'Betik iki argüman alır: olay (plan, sum, '
                      'registration, done, input) ve mesaj; .py, .bat/.cmd, .sh, .command. İki modun arasındaki her şey '
                      'için kararı betiğe bırakın.',
        'notifyNone': 'Önce bir ntfy konusu ya da betik verin.', 'notifySent': 'Gönderildi.', 'notifyTestText': 'BEDMAP: deneme bildirimi',
        'notifyPlan': 'BEDMAP: {d}/{n} plan bitti', 'notifyDone': 'BEDMAP: hepsi bitti', 'notifyReg': 'BEDMAP: kontrol edilecek bir çakıştırma hazır',
        'notifyInput': 'BEDMAP sizi bekliyor: onaylanacak {n} çakıştırma', 'washAlpha': 'Renk katmanı', 'washMax': 'Skala üstü',
        'washFloor': 'Katman eşiği (% en yüksek doz)', 'sliceStructs': 'Yapılar ▾', 'noStructs': 'yapı yok (bu planın envanteri?)',
        'viewReset': 'Görünümü sıfırla', 'savePng': 'PNG kaydet…', 'viewHint': 'tekerlek: yakınlaştır, sürükle: kaydır', 'sumDone': '=== seans toplamları bitti, çıkış kodu {c}', 'eta': '{d}/{n} bitti, yaklaşık {r} kaldı, toplam {t}, bitiş {e}',
        'etaStart': '{d}/{n} bitti (tahmin ilk plandan sonra)',
        'finished': '{label}: bitti (kod {c})', 'logDone': '=== bitti, çıkış kodu {c}, {s}\n', 'inventory': 'Envanter',
        'nPlans': '{n} plan', 'quitRunning': 'İşlem çalışıyor. Durdurup çıkılsın mı?',
        'plansList': 'Planlar (çıktı klasörü)', 'refresh': 'Yenile', 'openFolder': 'Klasörü aç', 'exportCsv': 'CSV dışa aktar...', 'writeRtdose': 'DICOM RT Dose yaz',
        'rtdoseWritten': 'Çalıştırma klasörüne yazıldı: {f}', 'rtdoseNot': 'Yazılmadı: {e}',
        'allPlans': 'Tüm planlar tablosu (runs.md)', 'tabSummary': 'Özet', 'tabStructures': 'Yapılar',
        'tabDvh': 'DVH / BED / SFED', 'tabSlice': 'Kesit', 'quantity': 'Büyüklük', 'value': 'Değer',
        'noStructures': 'structures.csv yok (yapısı olmayan plan)', 'structures': 'Yapılar', 'volPct': 'Hacim %',
        'dose': 'Doz', 'volumePct': 'Hacim (%)', 'volumeCc': 'Hacim (cm³)',
        'view_axial': 'Aksiyel', 'view_coronal': 'Koronal', 'view_sagittal': 'Sagital',
        'isodose': '  İzodoz:', 'draw': 'Çiz', 'toMax': 'Maksimuma git', 'noArrays': 'doz ya da BED haritası yok',
        'sliceTitle': '{view}, kesit {i} / {n}   (beyaz: {lev:g} {unit})', 'sliceTitleDiff': '{view}, kesit {i} / {n}', 'noMd': 'runs.md henüz yok.',
        'exportTo': 'CSV dosyalarının kopyalanacağı klasör', 'copied': '{n} dosya kopyalandı:\n{d}',
        's_plan': 'Plan', 's_nShots': 'Atış sayısı', 's_beamOnMin': 'Işınlama süresi (dk)', 's_order': 'Uygulama sırası',
        's_pauseModel': 'Boşluk modeli', 's_intervalSeconds': 'Atışlar arası boşluk (s)', 's_maxDose': 'Maksimum doz (Gy)',
        's_maxBed': 'Maksimum BED ({gyab})', 'fxMaxBed': '{k}. fraksiyon ({d})', 'fxPeak': 'maksimum BED', 's_maxSfed': 'Maksimum SFED (Gy): bu BED\'i anlık verecek doz', 's_V12totalMm3': 'V12 Gy (cm³)', 's_V12minusTargetsMm3': 'V12 Gy hedef dışı (cm³)',
        's_bedOf12': '12 Gy\'nin anlık BED karşılığı ({gyab})', 's_VbedOf12totalMm3': 'V(BED ≥ o düzey) (cm³)',
        's_Vsfed8totalMm3': 'V(SFED ≥ 8 Gy) (cm³)', 's_Vsfed8minusTargetsMm3': 'V(SFED ≥ 8 Gy) hedef dışı (cm³)',
        's_Vsfed10totalMm3': 'V(SFED ≥ 10 Gy) (cm³)', 's_Vsfed10minusTargetsMm3': 'V(SFED ≥ 10 Gy) hedef dışı (cm³)',
        's_Vsfed12totalMm3': 'V(SFED ≥ 12 Gy) (cm³)', 's_Vsfed12minusTargetsMm3': 'V(SFED ≥ 12 Gy) hedef dışı (cm³)', 's_treatmentDayGyPerMin': 'Motorun doz hızı, 16 mm, tedavi günü (Gy/dk)',
        's_orderSensitivityPct': 'Diğer uygulama sıraları, voksel medyanı', 's_skull': 'Kafatası', 's_focusVsRtplanPct': 'Odak doz hızı - RTPLAN (%)',
        's_frameCheckMm': 'Çerçeve kontrolü (mm)', 's_profile': 'Tek ışın profili', 's_profileSha': 'Profil dosyası sha',
        's_settings': 'BED sabitleri', 's_bedrock': 'BEDROCK kontrolü', 's_flags': 'Uyarılar', 's_check': 'RTDOSE kontrolü',
    },
}
SUMMARY_KEYS = ['plan', 'nShots', 'beamOnMin', 'order', 'pauseModel', 'intervalSeconds', 'maxDose', 'maxBed', 'maxSfed', 'V12totalMm3',
                'V12minusTargetsMm3', 'bedOf12', 'VbedOf12totalMm3', 'Vsfed8totalMm3', 'Vsfed8minusTargetsMm3', 'Vsfed10totalMm3', 'Vsfed10minusTargetsMm3', 'Vsfed12totalMm3', 'Vsfed12minusTargetsMm3', 'orderSensitivityPct', 'skull', 'treatmentDayGyPerMin',
                'focusVsRtplanPct', 'frameCheckMm', 'profile', 'profileSha', 'settings', 'bedrock', 'flags', 'check']


ENGINE_TR = [
    (r"^structures with the BED constants of another tissue \((.+)\) are summed with the run's own constants$",
     r'kendi dokusunun BED sabitleri olan yapılar (\1) toplamda çalıştırmanın genel sabitleriyle toplanır'),
    (r"^(.+): the tissue (.+) is not among the tissues of the settings; the run's own BED constants are used$",
     r'\1: \2 dokusu ayarlardaki dokular arasında yok; çalıştırmanın genel BED sabitleri kullanıldı'),
    (r'^the total over treatments is an upper bound: the LQ model has no long-term tissue recovery$',
     r'tedaviler arası toplam bir üst sınırdır: LQ modelinde uzun dönem doku toparlanması yok'),
    (r'^sessions on the same day \((.*)\): their repair overlap is not in the sum$',
     r'aynı gün seanslar (\1): aralarındaki onarım örtüşmesi toplamda yok'),
    (r'^SSI sphere and cylinder, R ([\d.]+) mm$', r'SSI küre ve silindir, R \1 mm'),
    (r'^SSI 24-radius model \(Zhang 2000\), radii ([\d.]+)-([\d.]+) mm, (\d+) grid cells completed from the measured cells beside them$',
     r'SSI 24 yarıçaplı model (Zhang 2000), yarıçaplar \1-\2 mm, \3 ızgara hücresi yanındaki ölçülmüş hücrelerden tamamlandı'),
    (r'^SSI 24-radius model \(Zhang 2000\), radii ([\d.]+)-([\d.]+) mm, (\d+) grid cells completed from the measured cells beside them \(auto: the '
     r'exported \*Skull ends below the beams: ([\d.]+) % of the beam weight at the foci enters cranial of its last contour, where '
     r'the surface is filled in\)$',
     r'SSI 24 yarıçaplı model (Zhang 2000), yarıçaplar \1-\2 mm, \3 ızgara hücresi yanındaki ölçülmüş hücrelerden tamamlandı (otomatik: dışa aktarılan '
     r'*Skull ışınların altında bitiyor: odaklardaki ışın ağırlığının %\4 kadarı son konturunun üstünden, yüzeyin tamamlandığı '
     r'yerden giriyor)'),
    (r'^SSI sphere and cylinder, R ([\d.]+) mm \(auto: the exported \*Skull ends below the beams: ([\d.]+) % of the beam weight '
     r'at the foci enters cranial of its last contour, where the surface is filled in\)$',
     r'SSI küre ve silindir, R \1 mm (otomatik: dışa aktarılan *Skull ışınların altında bitiyor: odaklardaki ışın ağırlığının '
     r'%\2 kadarı son konturunun üstünden, yüzeyin tamamlandığı yerden giriyor)'),
    (r'^exported \*Skull \(RTSTRUCT\)$', r'dışa aktarılan *Skull (RTSTRUCT)'),
    (r'^exported \*Skull \(RTSTRUCT\); ([\d.]+) % of the beam weight at the foci enters cranial of its last contour, where the '
     r'surface is filled in \(no SSI radii to take instead\)$',
     r'dışa aktarılan *Skull (RTSTRUCT); odaklardaki ışın ağırlığının %\1 kadarı son konturunun üstünden, yüzeyin tamamlandığı '
     r'yerden giriyor (yerine alınacak SSI yarıçapı yok)'),
    (r'^exported \*Skull \(RTSTRUCT\); ([\d.]+) % of the beam weight at the foci enters cranial of its last contour, where the '
     r'surface is filled in$',
     r'dışa aktarılan *Skull (RTSTRUCT); odaklardaki ışın ağırlığının %\1 kadarı son konturunun üstünden, yüzeyin tamamlandığı '
     r'yerden giriyor'),
    (r'^the exported \*Skull ends below the beams: ([\d.]+) % of the beam weight at the foci enters where its surface is filled '
     r'in \(depths there not from the export\)$',
     r'dışa aktarılan *Skull ışınların altında bitiyor: odaklardaki ışın ağırlığının %\1 kadarı yüzeyin tamamlandığı yerden '
     r'giriyor (oradaki derinlikler dışa aktarımdan değil)'),
    (r'^not in the export$', r'dışa aktarımda yok'),
    (r'^PKS: the head reaches (\d+) mm from the focus of (\d+) of (\d+) shots, farther than the beam grids \((\d+) mm\); up to '
     r'([\d.]+) cm3 of it, off the beams or downstream of the focus, left out \(every beam enters within (\d+) mm\)$',
     r'PKS: kafa, \3 atışın \2 tanesinde odaktan \1 mm uzağa uzanıyor, ışın ızgaralarından (\4 mm) öteye; bunun en çok \5 cm³ '
     r'kadarı, ışınların dışında ya da odağın ötesinde kaldığından hesaba katılmadı (her ışın kafaya \6 mm içinde giriyor)'),
    (r'^BED agrees with BEDROCK \((\d+) cases, largest relative difference (\S+); voxel maps (\S+); SFED (\S+); (.+)\)$',
     r'BED, BEDROCK ile uyumlu (\1 durum, en büyük bağıl fark \2; voksel haritaları \3; SFED \4; \5)'),
    (r'^WARNING: BED differs from BEDROCK \(largest relative difference (\S+), limit (\S+); voxel maps (\S+), limit (\S+); '
     r'SFED (\S+), limit (\S+)\)$',
     r"UYARI: BED, BEDROCK'tan farklı (en büyük bağıl fark \1, sınır \2; voksel haritaları \3, sınır \4; SFED \5, sınır \6)"),
    (r'^BED not computed: BEDROCK not found$', r'BED hesaplanmadı: BEDROCK bulunamadı'),
    # the inventory's flags (inventory.py)
    (r'^frame: the indicator rods were measured and wait for a look \(Data tab, Check frames\): the plan runs once they are '
     r'confirmed or rejected$', r'çerçeve: işaretleyici çubuklar ölçüldü, bakılmayı bekliyor (Veri sekmesi, Çerçeveleri denetle): '
     r'onaylanınca ya da reddedilince plan çalışır'),
    (r'^frame: no MR series of the plan in the data folder for the indicator rods$',
     r'çerçeve: işaretleyici çubuklar için veri klasöründe planın MR serisi yok'),
    (r'^frame: the indicator rods were rejected; the frame is taken aligned with the image axes$',
     r'çerçeve: işaretleyici çubuklar reddedildi; çerçeve görüntü eksenlerine hizalı alınır'),
    (r'^frame: the indicator rods were not found; the frame is taken aligned with the image axes$',
     r'çerçeve: işaretleyici çubuk bulunamadı; çerçeve görüntü eksenlerine hizalı alınır'),
    (r"^no archive: sectors from (.+?), SSI radii from (.+?); frame: (.+); calibration from the RTPLAN focus dose rates unless the unit's dose rate is set$",
     r'arşiv yok: sektörler \1, SSI yarıçapları \2 dosyasından; çerçeve: \3; ünitenin doz hızı girilmedikçe kalibrasyon RTPLAN odak doz hızlarından'),
    (r"^no archive: sectors from (.+?); frame: (.+); calibration from the RTPLAN focus dose rates unless the unit's dose rate is set$",
     r'arşiv yok: sektörler \1 dosyasından; çerçeve: \2; ünitenin doz hızı girilmedikçe kalibrasyon RTPLAN odak doz hızlarından'),
    (r'^dose engine (\S+): BEDMAP is a TMR \(water\) engine; Convolution plans differ$',
     r'doz motoru \1: BEDMAP bir TMR (su) motorudur; Convolution planları farklı çıkar'),
    (r'^fractionated or interrupted plan: BED per session$', r'fraksiyonlu ya da kesintili plan: BED seans başına'),
    (r'^no registered image stack: frame transform from the RTPLAN shot positions only$',
     r'çakıştırılmış görüntü yığını yok: çerçeve dönüşümü yalnız RTPLAN atış konumlarından'),
    (r'^no planning images of the RTPLAN in the data folder: no image registration for follow-up MR$',
     r"veri klasöründe RTPLAN'ın planlama görüntüleri yok: takip MR'ı için görüntü çakıştırması yapılamaz"),
    (r"^fractions: (\d+) in the archive, (\d+) in the RTPLAN; the archive's are used$",
     r"fraksiyonlar: arşivde \1, RTPLAN'da \2; arşivdeki kullanılır"),
    (r'^(\d+) fractions: dose and BED are the totals \(n x one fraction, full repair between them\)$',
     r'\1 fraksiyon: doz ve BED toplamdır (n × bir fraksiyon, aralarında tam onarım)'),
    (r'^(.+): may be a draft; check it is the treated plan$', r'\1: taslak olabilir; tedavi edilen plan olduğunu kontrol edin'),
    (r'^no RTPLAN export: no check against the RTDOSE; delivery order rebuilt$',
     r'RTPLAN dışa aktarımı yok: RTDOSE ile kontrol yok; uygulama sırası yeniden kuruldu'),
    (r'^RTPLAN without RTDOSE: no check against the RTDOSE$', r"RTDOSE'suz RTPLAN: RTDOSE ile kontrol yok"),
    (r'^no SSI table and no exported \*Skull: the plan cannot be run$',
     r'SSI tablosu yok, dışa aktarılmış *Skull da yok: plan çalıştırılamaz'),
    (r'^no SSI radii and no exported \*Skull: the plan cannot be run$',
     r'SSI yarıçapları yok, dışa aktarılmış *Skull da yok: plan çalıştırılamaz'),
    (r'^one fraction in an archive of its own: dose and BED of this fraction, the session sum gives the course$',
     r"kendi arşivinde tek fraksiyon: bu fraksiyonun doz ve BED'i; seans toplamı tedavinin tamamını verir"),
    # the runs' flags (planrun.py)
    (r'^frame: the Leksell x, y, z of the sectors table meet the RTPLAN isocentres to ([\d.]+) mm$',
     r"çerçeve: sektör tablosunun Leksell x, y, z'si RTPLAN izomerkezleriyle \1 mm içinde örtüşüyor"),
    (r'^frame aligned with the image axes \(no confirmed indicator rods, the shots do not fix its rotation\): the beams '
     r'lean by the tilt of the frame in the scanner, often 1-2 degrees$',
     r'çerçeve görüntü eksenlerine hizalı (onaylı işaretleyici çubuk yok, atışlar dönmesini belirlemiyor): ışınlar '
     r'çerçevenin tarayıcıdaki eğimi kadar eğik, çoğu zaman 1-2 derece'),
    (r'^frame: RTPLAN isocentres off by ([\d.]+) mm$', r'çerçeve: RTPLAN izomerkezleri \1 mm kayık'),
    (r'^no archive: (.+) from the tables beside the export$', r'arşiv yok: \1 dışa aktarımın yanındaki tablolardan'),
    (r"^(.+) from the tables beside the export, in place of the archive's \(setting tables 'use'\)$",
     r"\1 dışa aktarımın yanındaki tablolardan, arşivdekilerin yerine (tablolar ayarı 'use')"),
    (r'^one fraction of a course \(fractions in archives of their own, with (.+)\): dose and BED of this fraction; the '
     r'session sum gives the course$', r"bir tedavinin tek fraksiyonu (fraksiyonlar kendi arşivlerinde, diğerleri: \1): bu "
     r"fraksiyonun doz ve BED'i; seans toplamı tedavinin tamamını verir"),
    (r'^(\d+) fractions on (.+) \(CBCT dates\), each with the shot times of its day: dose and BED are the totals of the '
     r'course \(BED with full repair between fractions\)$',
     r'\1 fraksiyon (\2, CBCT tarihleri), her biri kendi gününün atış süreleriyle: doz ve BED tedavinin toplamıdır '
     r'(fraksiyonlar arasında tam onarımla BED)'),
    (r'^(\d+) fractions (\d+) of their days in the archive \(CBCT dates\); the others with the shot times of the treatment '
     r'date: dose and BED are the totals of the course \(BED with full repair between fractions\)$',
     r'\1 fraksiyon, \2 tanesinin günü arşivde (CBCT tarihleri); diğerleri tedavi gününün atış süreleriyle: doz ve BED '
     r'tedavinin toplamıdır (fraksiyonlar arasında tam onarımla BED)'),
    (r'^fraction (\d+) on (\S+) \(CBCT dates of the archive\), with the shot times of that day$',
     r'\1. fraksiyon \2 günü (arşivin CBCT tarihleri), o günün atış süreleriyle'),
    (r'^(\d+) shots share their beam-on time with another: paired with the RTPLAN beams by list position, their delivery '
     r'order may be crossed$', r'\1 atış ışınlama süresini başka bir atışla paylaşıyor: RTPLAN ışınlarıyla liste sırasına '
     r'göre eşlendi, uygulama sıraları yer değiştirmiş olabilir'),
    (r'^delivery order rebuilt \(no RTPLAN and no order table\): from the lowest shot to the nearest$',
     r'uygulama sırası yeniden kuruldu (RTPLAN ve sıra tablosu yok): en alttaki atıştan en yakına'),
    (r'^delivery order rebuilt \(no RTPLAN and no order table\): the shortest path$',
     r'uygulama sırası yeniden kuruldu (RTPLAN ve sıra tablosu yok): en kısa yol'),
    (r'^extra structure (.+) could not be read \((.+)\); it is not in the results$', r'ek yapı \1 okunamadı (\2); sonuçlarda yok'),
    (r'^no structure is defined as a target: V12 outside targets = V12$', r'hedef olarak tanımlı yapı yok: hedef dışı V12 = V12'),
    (r'^the (\S+) Gy isodose reaches the edge of the box: increase the margin$', r'\1 Gy izodozu kutunun kenarına ulaşıyor: payı artırın'),
    (r'^the (.+) isodose reaches the edge of the RTDOSE grid: the volumes above \(PIV50, V12, the SFED volumes\) are too small$',
     r'\1 izodozu RTDOSE ızgarasının kenarına ulaşıyor: üstündeki hacimler (PIV50, V12, SFED hacimleri) olduğundan küçük'),
    (r'^the (.+) isodoses reach the edge of the RTDOSE grid: the volumes above \(PIV50, V12, the SFED volumes\) are too small$',
     r'\1 izodozları RTDOSE ızgarasının kenarına ulaşıyor: üstündeki hacimler (PIV50, V12, SFED hacimleri) olduğundan küçük'),
    (r'^TPS values: the RTDOSE export as it is \(no engine, no BED\); only the RTDOSE grid is covered$',
     r'TPS değerleri: RTDOSE dışa aktarımı olduğu gibi (motor yok, BED yok); yalnız RTDOSE ızgarası kapsanır'),
    (r'^TPS values: the (\S+) Gy isodose reaches the edge of the RTDOSE grid \(PIV50, V12 too small\)$',
     r'TPS değerleri: \1 Gy izodozu RTDOSE ızgarasının kenarına ulaşıyor (PIV50, V12 olduğundan küçük)'),
    (r'^cut by the RTDOSE grid \(their values left empty in the Output tab\): (.+)$',
     r'RTDOSE ızgarasıyla kesilenler (değerleri Çıktı sekmesinde boş): \1'),
    (r'^dose and BED volumes not written: the Leksell -> DICOM transform is not a rotation$',
     r'doz ve BED hacimleri yazılmadı: Leksell -> DICOM dönüşümü bir dönme değil'),
    (r'^dose and BED volumes not written: no image stack or RTPLAN gives a DICOM frame$',
     r'doz ve BED hacimleri yazılmadı: hiçbir görüntü yığını ya da RTPLAN DICOM çerçevesi vermiyor'),
    # the session sums' flags (sessions.py)
    (r"^(.+): our ([\d.]+) Gy of (.+) is ([\d.]+) mm \(equivalent shift\) from the TPS's; check the registration$",
     r"\1: \3 planının bizim \2 Gy izodozu TPS'ninkinden \4 mm uzakta (eşdeğer kayma); çakıştırmayı kontrol edin"),
]

# pieces inside the sentences above (the frame notes of dicomplan.frameOf, the plan states of inventory.planStatus, the
# lists of what came from the tables), after the whole sentence is turned
ENGINE_TR_PARTS = [
    (r'Leksell x, y, z of the sectors table onto the RTPLAN isocentres \(residual ([\d.]+) mm\)',
     r"sektör tablosunun Leksell x, y, z'si RTPLAN izomerkezlerine (artık \1 mm)"),
    (r'rotation from the MR indicator rods \(confirmed\)', r'dönme MR işaretleyici çubuklarından (onaylı)'),
    (r'frame aligned with the image axes \(fewer than three shots\)', r'çerçeve görüntü eksenlerine hizalı (üçten az atış)'),
    (r'frame aligned with the image axes \(the shots too close together to fix it\)',
     r'çerçeve görüntü eksenlerine hizalı (atışlar onu belirlemek için birbirine çok yakın)'),
    (r'frame aligned with the image axes', r'çerçeve görüntü eksenlerine hizalı'),
    (r"position from the x, y, z of the sectors table \(residual ([\d.]+) mm\)", r"konum sektör tablosunun x, y, z'sinden (artık \1 mm)"),
    (r'centred on the shots \(no x, y, z in the sectors table\)', r'atışlara ortalanmış (sektör tablosunda x, y, z yok)'),
    (r'DICOM-RT export', r'DICOM-RT dışa aktarımı'), (r'Draft/Anonymized', r'Taslak/Anonim'), (r'\bState (\d+)', r'Durum \1'),
    (r'RTPLAN not-approved', r'RTPLAN onaysız'), (r'RTPLAN approved', r'RTPLAN onaylı'), (r'RTPLAN missing', r'RTPLAN yok'),
    (r'\bSSI radii\b', r'SSI yarıçapları'), (r'\bdelivery order\b', r'uygulama sırası'),
    (r'(^|arşiv yok: )sectors\b', r'\1sektörler'), (r'(sektörler|SSI yarıçapları) and ', r'\1 ve '),
    (r'Gy and the SFED ', r'Gy ve SFED '),
]


def engineText(text, language):
    """A fixed sentence from the engine (summary.json is written in English) in the window's language."""
    import re
    if language == 'tr':
        for pattern, repl in ENGINE_TR:
            if re.match(pattern, text):
                text = re.sub(pattern, repl, text)
                for part, turned in ENGINE_TR_PARTS:
                    text = re.sub(part, turned, text)
                break
    return text
