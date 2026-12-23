<p align="center"><img src="bedmap/assets/bedmapLogo.png" width="260" alt="BEDMAP: Biologically Effective Dose Mapping & Analysis Package"></p>

<h1 align="center">BEDMAP</h1>

<p align="center"><b>B</b>iologically <b>E</b>ffective <b>D</b>ose <b>M</b>apping &amp; <b>A</b>nalysis <b>P</b>ackage</p>

<p align="center">
  Step-by-step use, with pictures of the window: <a href="docs/howToUse.md">docs/howToUse.md</a>
  (Türkçe: <a href="docs/howToUse_tr.md">docs/howToUse_tr.md</a>)
</p>

> [!WARNING]
> **BEDMAP is not a medical device and is not for clinical use.** It has no regulatory clearance from any authority,
> and must not be used to diagnose or treat, or to make any decision about the care of an individual patient. It is a
> research instrument. Hospital staff are welcome to use it for scientific work, separately from clinical service.
> **Read [`DISCLAIMER.md`](DISCLAIMER.md) before using it.**

The dose of every shot of a Leksell Gamma Knife plan in every voxel, and from them the voxel's biologically effective
dose (BED), with sublethal damage repair during and between the shots, which a plan delivered over many minutes cannot
ignore. BEDMAP reads the plan from the TPS archive or from its DICOM-RT export, computes the dose on the GPU or
the CPU, and checks its BED against BEDROCK before every run that computes one. It runs on Windows, macOS and Linux, from a window or
from the command line, with the same GPU shader on all three (the results of seven plans compared across the three, on the GPU and on the CPU:
[`docs/crossPlatform.md`](docs/crossPlatform.md)).

> **Status: version 1.0.0, the first public release.** The dose engine is checked against the TPS's exported doses
> on a public collection of plans (see [Validation](#validation)), and the BED against BEDROCK every time it runs. Zenodo:
> doi:10.5281/zenodo.25533139. The reference of the article is added once the article is published.

## What BEDMAP computes

A Gamma Knife treatment is a sequence of shots, each lasting minutes. A voxel receives its dose from several shots at
different times, and sublethal damage is repaired during and between them, so its BED depends on how the dose is
split among the shots and on the order and timing of the shots, not only on the total. BEDMAP computes, for every
voxel, the dose of every shot and from them the BED of the whole sequence (Millar & Canney 1993, eq. 21).

- **Input.** TPS plan archives (.lgp) and, when available, the DICOM-RT export of the same plan (RTPLAN,
  RTDOSE, RTSTRUCT). The archive holds what the export lacks: the collimator of every sector of every shot. A plan
  without its archive runs from its DICOM-RT export and a table of its sectors
  ([Running without the archive](#running-without-the-archive)).
- **Dose.** The TMR formalism of the Perfexion and Icon (Cho et al. 2010): 192 sources, the inverse square about the
  beam model's virtual source (Hur et al. 2021, eq. 4; Therriault-Proulx et al. 2019, eq. 1), attenuation in water as
  in TMR 10 (mu0 on the depth from where each ray enters the head, the beam's own coefficient on the distance from the
  focus along it; Chagas Saraiva et al. 2020, eq. 8), and a single-beam profile per collimator. The head is the *Skull
  surface the TPS exports when the export has one, else the skull measured with the skull-scaling instrument
  (Zhang et al. 2000; the unmeasured cells of its grid completed from the measured cells beside them, then a
  smooth surface through all of them). The export holds the head only on the slices of the image stack: when more
  than 1 % of the beam weight at the foci enters above its last contour, the measured skull is taken where the plan
  has one, and the run says so; without one, the surface above the last contour is filled in and the run is flagged.
- **Dose rate.** From the archive, when there is one: its calibration dose rate (16 mm, measured on the calibration
  date) decayed to the treatment date with the Co-60 half-life of 5.26 years, as the TPS decays it (output table:
  CDR, TDR). The RTPLAN's focus dose rates are then read only to check the engine against them (the focus check).
  Without the archive the export does not hold the calibration, so it is taken back from the RTPLAN's focus dose rates
  with the placements of the sectors table ([Running without the archive](#running-without-the-archive)). Each run
  names its source in `calibrationSource` (summary.json).
- **Profiles.** Interchangeable files in `profiles/`. `physicsTmr10`, the default, computes each beam from the Co-60
  sources and an EGSnrc water kernel on the TPS's beam model, with the off-axis dose changing along the beam and the
  dose building up in the outer 5 mm under the skin (Rogers & Bielajew 1985, with a skin table from Geant4). `physicsTps` takes its tables in the
  form the TPS's exported doses take (no build-up); the quality checks against the TPS's RTDOSE are made with it.
  `pksTmr10` convolves every beam on the head.
  Profiles fitted to diamond detector and film measurements are sensitivity cases: they show how much a
  result depends on the single-beam profile. Add your own; see [`docs/profiles.md`](docs/profiles.md).
- **BED.** Computed only after a conformance check against [BEDROCK](#installation), the same author's reference
  implementation of the same equation, one voxel at a time: a check of the implementation, not an independent model.
- **Output.** Per plan: the dose, the BED and the SFED (single-fraction equivalent dose: the dose that, given at once,
  has the voxel's BED under the linear-quadratic model), on request as DICOM RT Dose objects in the frame of the planning images (they open on the images in a
  planning system or DICOM viewer; BED and SFED are marked as effective, not delivered, doses; also written later from
  a finished run, without a rerun), an
  interactive HTML report (structure statistics, which need the RTSTRUCT export; DVH, BED and
  SFED volume histograms read off with a movable cursor; charts
  saved as SVG), tables (summary, structures, DVH) and, optionally, NRRD volumes for 3D Slicer. Patients appear in the
  DICOM files under their pseudonym unless the original identity is chosen for re-import.
- **BED on the prescription isodose.** The same prescription dose is a different BED over the target's prescription
  surface, where the shots give it in other shares and at other times. Per target (or the whole plan without a target
  structure and with one prescription): the voxel BED on that surface sampled by area (up to 4000 points, each shot's
  dose computed there), its 5th, 50th and 95th percentile, the spread (P95 - P5) / P50 and the area mean against the
  BED of the mean dose; in the report and in `summary.json` (`rxSurface`). Not for PKS, which would compute every
  beam again for those points (the environment variable `BEDMAP_PKS_RX_SURFACE=1` computes it there too).

## Citing

Sozer A. BEDMAP: Biologically Effective Dose Mapping & Analysis Package, version 1.0.0 (software, AGPL-3.0-or-later).
Zenodo; 2026. doi:10.5281/zenodo.25533139 (see [`CITATION.cff`](CITATION.cff)). Please also cite BEDROCK and the
papers behind the equations and the profile you used (each profile file lists its sources).

## Versions

Within a minor version the numbers do not change: every 1.0.x release computes the same doses, BED and statistics
from the same inputs and settings, to the last bit on the same computer (across computers, as in
[`docs/crossPlatform.md`](docs/crossPlatform.md)). A patch release (1.0.1, 1.0.2, ...) brings fixes that leave the
numbers as they are, speed, memory handling and documentation. A release that changes any computed number goes to
the next minor version (1.1), and its notes say which numbers change and by how much. Results of different 1.0.x
releases can be put together; results of different minor versions should be computed again or compared first.

## Installation

System requirements: a GPU that WebGPU can use for reasonable times (below; without one the dose is computed on the
CPU, many times slower), 8 GB of memory at least and 16 GB recommended, and disk space
for the results: about 0.03-0.1 GB per plan and profile on a fine RTDOSE grid, about 0.3 GB more with the maps as full
grids and 0.45 GB more with the DICOM RT Dose files (memory and disk: Use, below).

1. Python 3.11 or later (tested with 3.14 and the package versions in `requirements-lock.txt`). The simplest set-up is a
   virtual environment `.venv` inside BEDMAP's folder, because the starters find it by themselves (Use, below). In a
   terminal in BEDMAP's folder:
   ```
   python3 -m venv .venv
   source .venv/bin/activate
   pip install -r requirements.txt
   ```
   On Windows, in a Command Prompt: `py -3 -m venv .venv`, then `.venv\Scripts\activate`, then the same `pip` line.
   Without a terminal: put the BEDMAP and BEDROCK folders side by side in one folder and run `venvCreator.bat`
   (Windows, double-click), `venvCreator.command` (macOS, double-click) or `sh venvCreator.sh` (Linux) in either of
   them. It makes one virtual environment, `.venv`, in the folder that holds both, installs the packages of both
   (internet needed), and the starters of both find it there.
   For registering follow-up MR that the TPS has not registered, `pip install SimpleITK` as a separate command
   (`requirements-optional.txt`; pip installs nothing of a command when one package of it fails).
   BEDMAP runs on Windows, macOS and Linux. The dose is computed on the GPU through WebGPU (the `wgpu` package): any
   card the system drives with Vulkan, Metal or Direct3D 12, from NVIDIA, AMD, Intel or Apple (Apple silicon Macs
   included). One shader does the same work on every card, so the results agree between computers to single-precision
   rounding. PKS (`pksTmr10`) has its own GPU code: CuPy on an NVIDIA card where CuPy is installed (`pip install
   cupy-cuda12x`, `requirements-optional.txt`; faster there), else the same WebGPU path (the two compared on Vulkan and
   Metal: docs/crossPlatform.md). On Linux the card needs its Vulkan driver (Mesa's RADV for AMD, ANV for Intel, NVIDIA's own driver):
   `vulkaninfo --summary` should list it; a Vulkan that runs on the processor (llvmpipe) is not taken for a GPU. Outside a
   desktop session (over SSH, or with no monitor) the user needs to be in the groups `render` and `video`
   (`sudo usermod -aG render,video $USER`, then log in again), or only llvmpipe is seen. Without a GPU the same model
   runs on the CPU, many times slower; `--cpuMode fast` (Settings, *Dose on the CPU*) runs it in single precision with
   the skull entry on a 2 mm grid, 1.3 to 2 times faster (by the computer) than the default and within 0.01 % of it. The
   window needs Tk, which the python.org installers include; with Homebrew Python `brew install python-tk`, on
   Debian/Ubuntu `sudo apt install python3-tk`.
2. BEDROCK (Biologically Effective Dose Research & Open Computation Kit, AGPL-3.0-or-later). Put its folder next to this
   one (or next to the folder holding it) and name it `BEDROCK` (`BEDROCK-main`, as GitHub's download names it, and
   `bedrock` are found too), or set the environment
   variable `BEDROCK_HOME` to it, or give its folder in the window (Settings, "BEDROCK folder") or with
   `--bedrockPath`. Check with:
   ```
   python bedmap.py bedrock
   ```
   It prints `BED agrees with BEDROCK` when the two implementations agree on 225 shot sequences: 200 random ones, 20
   with one shot of 0 to 12 s (where both take the series forms of the terms) and five fixed extremes (150 shots 3 h
   apart, 60 shots back to back, 40 shots a day apart, a shot of 0 s before one of 2 h, equal doses). The equation in
   double precision must agree to 1e-9 (BEDROCK's own accuracy is about 1e-10 with NumPy 2, 3e-10 with older NumPy), the form the voxel maps use (single-precision products added up in double
   precision, two to three times faster) to 1e-6, and the SFED of each BED to 1e-9. BEDROCK's modules are Python
   files that BEDMAP loads and runs, as it does profile modules (`profiles/*.py`): use only folders you trust.
3. The tests, from BEDMAP's folder: `python -m unittest discover tests` (those that need a GPU, BEDROCK, SimpleITK,
   imagecodecs or tkinter are skipped when it is missing; the comparison of PKS on WebGPU with PKS on CuPy needs an
   NVIDIA card with CuPy).
4. Environment variables, for the advanced user (none is needed): `BEDROCK_HOME` (where BEDROCK is),
   `BEDMAP_PROFILES` (more folders of profiles, `docs/profiles.md`), `BEDMAP_PKS_BACKEND=cupy|wgpu` (PKS's GPU path,
   CuPy first when installed), `BEDMAP_PKS_BOUNDARY_WORKERS=N` (CPU processes of PKS's boundary step, 4 at most by
   default), `BEDMAP_PKS_RX_SURFACE=1` (the prescription-surface BED for PKS too, see Use), `BEDMAP_GPU=wgpu-cpu` (take
   a software Vulkan as the GPU: for tests only, slow).

## Use

The window (English or Turkish):

```
python bedmap.py gui
```

or with a starter (`BEDMAP.bat`, `BEDMAP.command`, `BEDMAP.sh`). A starter opens the window with the first Python it
finds, in this order:

1. the virtual environment active in the terminal it was started from;
2. the Python saved in Settings (*Python for the starters*, kept in `~/.config/bedmap/python`);
3. a `.venv` or `venv` in BEDMAP's folder, or in the folder that holds it:
   ```
   work/
     .venv/            found
     bedmap/
       .venv/          found first
       BEDMAP.bat
   ```
4. the Python on the PATH.

`PYTHON=/path/to/python sh BEDMAP.sh` overrides them all. That Python needs the packages of `requirements.txt` (the
window checks numpy, scipy, pandas, pydicom, matplotlib, wgpu, imagecodecs and tkinter when you choose one).

- **Windows:** double-click `BEDMAP.bat`. It uses a Python from 1 to 3 only when `pythonw.exe` is next to it;
  otherwise it goes on to the next one. With the virtual environment elsewhere, do the first-time set-up below once,
  in a Command Prompt (`cd /d C:\path\to\bedmap`, then `C:\path\to\your\venv\Scripts\activate`, then `BEDMAP.bat`).
- **macOS:** with a `.venv` or `venv` in BEDMAP's folder or the folder above, or the packages in the PATH Python, a
  double-click on `BEDMAP.command` opens the window (the first start can take a few seconds; if the double-click is
  refused, make it executable once: `chmod +x BEDMAP.sh BEDMAP.command`). With the virtual environment anywhere else,
  do the first-time set-up below once.
- **Linux:** do the first-time set-up below once. On that first start BEDMAP asks whether to add itself to your
  applications; answer Yes, and from then on you open it from there, or from the dock. A file manager does not
  reliably run `BEDMAP.sh` on a double-click. For the list and the dock the window writes
  `~/.local/share/applications/bedmap.desktop`, at every start while the setting *Linux: list BEDMAP among the
  applications* (Settings, top) is on; turn the setting off to remove it, or on to add it later.

**First-time set-up** (macOS and Linux; Windows as above):

1. Open a terminal (macOS: Applications, Utilities, Terminal; Linux: Ctrl+Alt+T).
2. Type `cd ` (with the space), drag BEDMAP's folder into the terminal window, press Enter.
3. Activate the virtual environment that holds the packages: `source /path/to/your/venv/bin/activate`.
4. Start BEDMAP: `./BEDMAP.sh`.
5. In the window, Settings: press *Use this one* beside *Python for the starters*.
6. Close BEDMAP and the terminal.

From then on the starters (and, on Linux, the applications list) use that Python. If the virtual environment moves,
do it again, or press *Clear*; *Choose...* picks a Python file directly.

The same from the command line:

```
python bedmap.py inventory DATA_FOLDER --out OUTPUT
python bedmap.py run --out OUTPUT --all
python bedmap.py profiles
```

`inventory` lists every plan found under the data folder (archives and DICOM files at any depth), links each plan to
its DICOM export and flags what a plan lacks. Patient names and IDs appear only as pseudonyms (P-001, P-002 ..., or your
own study IDs from a `studyid.csv` in the data folder); the table linking them to patient IDs is
`OUTPUT/inventory/pseudonyms.csv`, kept up to date by every inventory. The pseudonyms do not cover everything an
output folder holds: `inventory/` (inventory.json, plans.csv, inventory.md) also lists the data paths, the archive
file names, the planning system's free text (exam comments, plan, target and series names) and the DICOM UIDs; a
plan's key (its exam comment or plan name) is part of its run folders' names and of the log lines; summary.json and
the RTDOSE files written keep the RTPLAN UID. Before you share an output folder, take out `inventory/` and look at
the run folders' names. `run` computes the chosen plans; `python bedmap.py run --help` lists every
setting with its default (profile, BED constants, pause between shots, delivery order, skull, grid, GPU, gamma
criteria, memory).

The pause between shots is 3.5 s by default (`--pauseModel fixed`, `--intervalSeconds`): the couch repositioning
(< 3 s) and the collimator setup (< 3 s) of the Perfexion (Petti) take place at the same time, and the elapsed time
between isocentres on Perfexion and ICON is 0.04-0.1 min, 2.4-6 s (Tuleasca et al. 2022). `--pauseModel
couch` takes instead a fixed time per shot (`--couchOverheadSeconds`, 3 s: the collimator setup) plus the couch travel
between isocentres (their largest axis distance) at `--couchSpeed`, 10 mm/s: the speed of the Perfexion's patient
positioning system, "up to 10 mm/s" (Kim et al. 2012); at that top speed the travel times are the shortest possible.

The delivery order (`--order auto`) is taken from an order table when there is one (the `order` column of a sectors
table, or `<archive name>.order.csv` beside an archive: columns `plan`, `shot` with the TPS's shot names A1, A2 ...,
`order` from the protocol's Run-Step list; `python tools/tablesTemplate.py ARCHIVE.lgp` writes an empty one), else from
the RTPLAN (its BeamNumber order is taken as the delivery order; the archive's shots are paired with its beams by name, else by
beam-on time), else it is rebuilt from the shot of the lowest z on to the nearest (`nearest`), and the summary says so:
an archive does not hold the delivery order. Structures end at their first and last contour planes (no half plane
spacing beyond them); a structure named as one of the plan's prescribed targets is a
target whatever its type (an archive volume classed as an organ, or an RTSTRUCT ROI without a type). A Leksell grid (`--grid leksell`, or no RTDOSE) has 0.5 mm voxels
when the plan's smallest target is below 4 cm³, else 1 mm (`--spacing auto`; a number sets it).

Comparing structure statistics with the planning system: the dose agrees closely with the TPS's own; small differences
come from the structures and the head. BEDMAP builds a structure from its contours (interpolated between the drawn
slices) and an SSI head from the measured radii (the cells not measured completed); the TPS keeps its own internal
form of both, so a volume, and the statistics at a structure's edge, can differ slightly from what the TPS reports
(and between TPS versions). The minimum dose is a single voxel at the edge: it depends on which voxels the grid and the
outline take in or leave out, as a hand-drawn outline itself does, and can differ by a few per cent. D98 (and D2 for
the near maximum) is stable; we recommend it for comparisons.

An .lgp archive is a ZIP file; BEDMAP reads the plan description and the planning images from it
directly.

The Run tab shows a progress bar and, after the first plan, the time left, the whole time and the clock time it will
end; every line of the log starts with the time, also when several plans run at once. While a plan runs, a file
`plans/<plan>__<profile>.running` marks it. On a computer without a GPU the dose is computed on the CPU, which is
much slower; the GPU option is then greyed out. If the window does not open, or closes on an error, the error is in
`bedmap_error.log` in your home folder.

Memory (Settings, "Memory use"; `--memory auto|low|normal`): a plan on a fine RTDOSE grid (about 50 million voxels)
takes up to about 6.5 GB of memory. With `low` the largest arrays of a plan (the grid points and the dose of each shot)
are kept in temporary files beside its output, read back by the system as needed, and one plan runs at a time: up to
about 3.5 GB, about 3.5 GB of temporary files, a little slower, and the same numbers to the last bit.
Each plan is computed in a process of its own, which gives all its memory back when the plan ends, so a long run
does not grow.
`auto` (`automatic` in the window; the default) takes `low` on a computer with less than 12 GB of memory. While an image registration is
computing and the free memory is short of what a plan needs, the plan waits ("waiting for the registration (memory)" in
the log) and goes on when the registration has finished; the registration never waits, and with memory enough nothing
waits.

Disk: the Output, DICOM RT agreement, Results and DVH tabs read the dose and BED maps, `far.npz` and `regions.npz` of each run. The
maps are compact by default (`dose.sparse.npz`, `bed.sparse.npz`: only the voxels with a dose, the same numbers);
`python tools/mapFiles.py full OUTPUT` writes them as full grids (`dose.npy`, `bed.npy`) for other software and
`sparse` back, and the setting in Settings, Outputs (`--fullMaps`) writes full grids from the start. The DICOM RT
Dose files (Settings, Outputs) are for a planning system or viewer and are off by default; `python bedmap.py export
--out OUTPUT [--runs NAME ...]` or *Write DICOM RT Dose* on the Results tab writes them later for a finished run from
its maps.
The dose of each shot (Settings, Outputs; off by default) can be saved where the BED is computed (`--outputs ...
shotsBed`, a few MB a plan) or wherever the dose is computed (`--outputs ... shots`, tens to hundreds of MB a plan):
`shots.npy` (one fraction, shots x voxels) with `shotIndex.npy` (the voxels, flat indices into the dose map), and
`farShots.npy` (the 2 mm head grid) or `nearDose.npy` (the summed dose of every computed voxel). With it saved,
*From the saved dose of each shot* in Settings (`--fromSaved`) computes the BED, the structures and the outputs again
with other BED settings (alpha/beta, repair half-lives, interval between shots, delivery order) and
gives the numbers of a full run with those settings; it needs no engine with `shots` and computes only the 2 mm head
grid with `shotsBed`. A run with other dose settings (profile, grid, reach, skull, version) needs the engine again.

A structure can have the BED constants of another tissue (for a metastasis, say, alpha/beta 10 Gy): tissues are named
sets of the four constants (alpha/beta, c, the two repair half-lives; Settings, BED constants, *Tissues*, kept with the
settings; `--tissue NAME=AB[,C,FAST,SLOW]`, the constants not given as the run's own). The targets and the organs at risk
take the tissue chosen for their role (`--targetTissue`, `--oarTissue`), a structure its own from the structure table
first. The BED map, the head and the plan's volumes keep the run's own constants; each other tissue's BED is written for
its structures (`bed_tissue_<name>`, and in `far.npz` for the head grid) and their statistics, SFED, protraction and
BEDRx use it, in structures.csv (columns `tissue`, `alphaBeta`) and in the Output table (a region whose structures share
a tissue; a region mixing tissues takes the run's constants). Sums of sessions add the runs' own constants and say so.
Each tissue is checked against BEDROCK like the run's constants.

In the Data tab the tick and plan columns stay in place when the table scrolls sideways; the column "Archive" gives
the archive file of each plan, "State" its status (Output table, below).

Structures (Data tab, column "Structures"): the role (target, organ at risk, skull, not defined, left out), the name in
the results and, for targets, a target number. Targets with the same number are one target in the Output tab (their
union: tgt1 can hold two lesions); without numbers they are numbered in list order. A change of role or number
applies to the Output tab at once, without a new run (the run's own report keeps the roles it was run with, which the
column `flags` notes).

Each structure has a slot: its place among the plan's targets (`tgt1`, `tgt2` ..., by target number), organs at risk
(`oar1` ...) or structures not defined (`other1` ...), in list order, and `skull`. A slot has one colour in every plan, on
the Slices and DVH tabs, in the structure view and in the plan report (Settings, *Structure colours*;
`--structColour SLOT=#RRGGBB`); `summary.json` keeps the run's slots (`structureSlots`).

Fine sampling: the structures of chosen slots (`--fineSlots oar1 tgt2`; the column *0.25 mm* of the Structures window,
saved with the settings; default none) get a second row in structures.csv, `<name> (0.25 mm)` (source `fine sampling`,
columns `slot` and `finePoints`): every statistic from the dose computed at the points of a 0.25 mm grid inside the
contour (every shot, the run's engine and calibration; the BED with the run's delivery order, pauses and constants;
TPS values: the RTDOSE trilinear, no BED), for structures of a few voxels such as the cochlea. Structures of more than
two million points (about 31 cm3) are left out and flagged.

Plans with several fractions (the TPS's number of fractions, e.g. 3 x 9 Gy) can come in two ways:

- **One archive for the course** (`ALPHA-t1.lgp`): the archive's shots are one fraction, so dose and BED are given for
  the whole course, the BED with full repair between fractions; the RTDOSE check compares the course with the course.
  Each fraction is given on its own day, read from the dates of the archive's cone-beam CT stacks: the same doses,
  with the shot times of that day (the source decays, 5.26 years half-life as in the TPS; Smith et al. 2019), so the
  BED of each fraction is its own. A
  fraction whose day the archive does not hold keeps the times of the treatment date (the flag says so).
- **One archive for each fraction** (`ALPHA-t1-f1.lgp`, `ALPHA-t1-f2.lgp`, `ALPHA-t1-f3.lgp`, each with the export of
  that day, e.g. registered to the day's cone-beam CT): each run is one fraction, its RTDOSE (which holds the course)
  is divided by the RTPLAN's number of fractions for the check, and the sum of the sessions gives the course. Fraction
  f takes its day as above, from the f-th cone-beam CT date of its archive, and the summary of the sum gives each
  fraction's date and maximum BED (in one archive, the summary of the plan does). A plan
  is taken for one fraction when the patient has other plans in the same treatment and stage with another fraction
  number (by name or as placed in the window).

Notifications (Settings): an ntfy topic (`https://ntfy.sh/<topic>`, or your own ntfy server) and/or a script of your
own. `silent` sends only when everything has finished or you are needed (registrations to confirm); `verbose` also
after every plan, sum and registration. The script gets the event (`plan`, `sum`, `registration`, `done`, `input`) and
the message as two arguments (.py, .bat/.cmd, .sh, .command), so anything in between is yours to decide. From the
command line: `run ... --notify silent|verbose --ntfy TOPIC --notifyScript FILE`. Messages carry counts only, no
names: an ntfy.sh topic can be read by anyone who knows it. Off unless a topic or a script is given.

An output folder computed on another computer (a server) opens like any other. Output, DICOM RT agreement, Results and DVH need only
the folder itself (each run keeps what the Output tab reads from the archive). New runs, the MR under the slices and
looking at registrations need the data too: when the data folder the inventory recorded is not there, BEDMAP asks once
where the same data folder is on this computer and keeps the answer in `OUTPUT/inventory/dataRoot.json` (Windows and
macOS / Linux paths are both understood).

The About window gives the repository address and "Check for updates". The check asks GitHub for the latest release and says whether it is newer than the one running; nothing about
you or your data is sent.

### Two grids: where the resolution changes

The dose of every shot is computed on the TPS RTDOSE grid (or a Leksell box without one), within 30 mm of a
shot and wherever the TPS gives 0.25 Gy or more; there the BED is computed where the dose is 1 Gy or more (the dose
floor, `--doseFloor`). The floor applies to the dose of the whole course: in a plan of n fractions to their total, so
1/n Gy per fraction. These fine maps are the ones written out (RTDOSE, NRRD) and compared with the TPS (gamma,
bands, Dice), so the comparison is not affected by what follows.

The gamma comparison covers the voxels above 10 % of the TPS's maximum. Settings, "Full low-dose check (research)"
(off by default; it takes 1 %), or `--fullTail PCT` on the command line, checks the tail too: the dose on every RTDOSE
voxel above PCT % of the maximum and on every voxel the gamma search reads around one (a margin of twice the largest
distance criterion: 5.2 mm on a 1 mm grid), at any distance from the shots, kept in the dose map, with gamma global and local per level band (50-100, 20-50, 10-20, 5-10, 2-5, 1-2 %) in the summary and the report. It is
for research and stress tests of the engine only: runs take much longer; the window asks before such
a run.

The structure statistics (mean, minimum, D98, D2, the histograms; dose, BED and SFED) use two grids, and **the grid
changes at the 1 Gy isodose of the plan**:

| region | grid | dose and BED |
|---|---|---|
| dose of 1 Gy or more | the fine grid (RTDOSE voxels, often 0.5-1 mm) | the fine maps |
| below 1 Gy, and outside the fine grid | a 2 mm Leksell grid over the head | computed there, every shot, BED with the same formula |

So a large structure such as the skull is counted in full, with its low-dose part, which otherwise lowers its mean
dose by tenths of a gray against the TPS's. Volumes above a level of
1 Gy or more (V10, V12, the SFED volumes) come from the fine grid alone and do not depend on the 2 mm grid. Each run
keeps its 2 mm grid in `far.npz`; the sums of sessions read it.

### Naming files and folders

A treatment planning system can give the same patient a new patient ID at every export, so BEDMAP tells patients,
sessions and follow-up scans apart by the names of the files and folders you give them:

```
<code>-<tokens>
```

| token | meaning | example |
|---|---|---|
| `t1`, `t2` ... | treatment (sessions years apart) | `ALPHA-t2.lgp` |
| `s1`, `s2` ... or `v1`, `v2` ... | stage of a volume-staged treatment (s and v are the same) | `ALPHA-t1-s2.lgp` |
| `f1`, `f2` ... | fraction | `ALPHA-t1-f3.lgp` |
| `m`, `m1`, `m2` ... | follow-up MR (a folder holding its DICOM series) | folder `ALPHA-m2` |

- The code comes first; it is your own patient code (no names or national ID numbers). Tokens follow in any order,
  separated by `-`, `_`, `.` or a space, in any case. Missing tokens mean 1: `ALPHA.lgp` is `ALPHA-t1-s1-f1`.
- An archive named with a single word (`ALPHA.lgp`) or a code with tokens follows the scheme; other names (for
  example `Plan export 2022.lgp`) fall back to the DICOM patient ID.
- Image folders need at least one token (`ALPHA-m1`, not `ALPHA`), so that folder names such as `DICOM` or `series3`
  are never taken for a patient code. The date of a follow-up MR is read from its DICOM files.
- Example layout:
  ```
  DATA/
    ALPHA-t1.lgp
    ALPHA-t2.lgp
    ALPHA-t1/            RTPLAN, RTDOSE, RTSTRUCT exported from ALPHA-t1
    ALPHA-m1/            follow-up MR, all its series
    ALPHA-m2/
    BRAVO-t1-s1.lgp
    BRAVO-t1-s2.lgp
  ```

### Running without the archive

The DICOM-RT export of a plan holds each shot's isocentre, beam-on time, gamma angle and focus dose rate, but not the
collimator of each sector. A plan can still be run from its export when a **sectors table** beside it gives them: a
CSV file with `sectors` in its name (for example `RP_plan.sectors.csv` next to `RP_plan.dcm`), one row per shot.

| column | content |
|---|---|
| `beam` | the RTPLAN beam number of the shot |
| `sector1` ... `sector8` | the collimator of sectors 1-8 (the machine's numbering): `4`, `8` or `16`, `0` for a blocked sector |
| `x`, `y`, `z` | optional: the shot's Leksell coordinates (mm), for every shot |
| `order` | optional: the shot's place in the delivery (1, 2, ...), for every shot |

```
beam,sector1,sector2,sector3,sector4,sector5,sector6,sector7,sector8,x,y,z,order
1,8,8,16,8,0,8,8,8,102.7,100.0,94.8,2
2,4,4,4,4,4,4,4,4,100.9,92.9,96.2,1
```

The TPS shows these values for each shot (collimators per sector and the Leksell X, Y, Z) in its shot list and
treatment printout. The head is the exported `*Skull` when the RTSTRUCT holds one; otherwise an **SSI table**
(`ssi` in its name) gives the skull-scaling radii: columns `ring` (0 the vertex, 1-4 the rings from the vertex down),
`column` (0-7 around the ring, from Leksell +x towards +y; 0 at the vertex) and `radiusMm`.

A table belongs to the RTPLAN in its folder: the only RTPLAN there, or the one whose file name begins the table's
name. With a column `rtplanUid` (the RTPLAN's SOP Instance UID) one table can hold many plans, row by row.

What changes without the archive:

- **Frame.** The rotation of the Leksell frame comes from the shots when `x`, `y`, `z` are given for three or more
  shots spread widely enough to fix it (coordinates given to 0.1 mm turn it by 0.3 degrees at most). Otherwise it
  comes from the **rods of the MR indicator** in the planning MR: the two vertical rods of each plate are found
  (`bedmap/frameRods.py`), and the fit is used once you have looked at it, as a registration is: Data tab, "Check
  frames", shows three slices of the MR with a ring where each fitted rod crosses them, and the rings should sit on
  the rods (from the command line, `python bedmap.py frames --out OUTPUT`, with `--confirmAll` to confirm without a
  look). A plan whose frame waits for a look is not run. Rejected or not found, the frame is taken aligned with the
  image axes, and a flag says so. The position comes from `x`, `y`, `z` once the rotation is known (one shot is
  enough); without them the frame is centred on the shots, and an SSI table cannot be placed. When the frame leans
  in the scanner, a frame taken aligned with the image axes moves the doses off the voxels; the rod fit follows the
  lean.
- **Calibration.** The export does not hold the calibration dose rate. Give the unit's in Settings (Dose rate of plans
  without an archive) or with `--calibrationGyPerMin` and `--calibrationDate`: the dose rate measured on that date (16 mm,
  at the centre of the 80 mm phantom), decayed to each treatment date as an archive's is. Without it, the treatment-day
  dose rate is the one with which the engine's focus dose rates, computed with the placements of the sectors table,
  meet the RTPLAN's (median over the shots); with it, that value is still reported (`rtplanCalibrationGyPerMin`) as a
  check of both. The focus check then shows how far each shot lies from the dose rate used: a wrong collimator in the
  table shows there, a sector pattern turned to another orientation does not (it gives nearly the same focus dose
  rate).
- **Delivery order.** The `order` column when given (setting order `table`, chosen by `auto`), else the RTPLAN order.
- **Images.** The MR or CT series of the RTPLAN's frame of reference in the data folder are the planning images:
  follow-up MR is registered to them with SimpleITK, as for an archive plan whose series it does not hold.
- **Not available:** structures that exist only in an archive (`lgp:<name>`), fraction days from the archive's
  cone-beam CT, and the archive's calibration values (output table: CDR, TDR).

The inventory lists such a plan with the status "DICOM-RT export (RTPLAN approved)" (or "RTPLAN not-approved") and names
its tables in the flags. Name
its export folder (or the table) by the naming scheme (`ALPHA-t1/`) so that it joins its patient's other plans and
follow-up MR.

For a plan that has an archive, tables beside its export are listed but not used. The setting `tables use`
(`--tables use`, Settings tab) puts their sectors, SSI radii and delivery order in place of the archive's, for
experiments; the summary and the report say which values came from the tables.

### Follow-up MR and the images of other sessions

Other image series of a patient (a follow-up MR, the images of another treatment session) can be registered to the
planning images of a plan and shown under the dose (Results, Slices). Put them in the data folder with the rest, named
as above (`ALPHA-m1`); the inventory finds them by the code (or, for unnamed folders, by the DICOM patient ID). In the window, the column "Follow-up / session MR" of the Data tab lists them
for each plan; tick the ones to register. Registrations are computed in the background when a run starts (or at once),
and each is shown for confirmation (the planning images in green, the registered series in magenta, on three planes;
or a checkerboard; or a lens, a square that follows the pointer with one series inside it and the other outside, so
that edges can be followed across its border); only confirmed registrations are used. Records:
`OUTPUT/registrations/`.

- Series stored compressed (JPEG Lossless, JPEG, JPEG-LS, JPEG 2000; common in follow-up MR from other centres) are
  read with imagecodecs (in requirements.txt) when pydicom has no decoder of its own for them; the pixel values are
  the same as python-gdcm gives (checked on JPEG Lossless series).
- When an archive links the series to the plan (the series is a stack of the plan's archive, or of another plan's
  archive that shares an image stack with it), the TPS's own registrations are used; no extra software is needed.
- Otherwise BEDMAP registers the series itself with SimpleITK (optional: `pip install SimpleITK`): rigid (Euler 3D),
  Mattes mutual information (32 bins, 20 % random sampling), regular-step gradient descent, three resolution levels
  (shrink 4/2/1, smoothing 2/1/0 mm) on 2 mm isotropic copies. Mutual information registration: Maes et al. 1997,
  Viola and Wells 1997; the Mattes metric: Mattes et al. 2003; SimpleITK: Lowekamp et al. 2013, Yaniv et al. 2018
  (References).

From the command line, `python bedmap.py register --out OUTPUT` computes the registrations chosen in the window that
are not computed yet; they still wait for confirmation in the window.

"Confirm registrations without checking" (Run tab) confirms every registration waiting now and every one computed
while it is ticked, without a look; on a computer without a screen, `register --out OUTPUT --confirmAll` does the
same. Such registrations are marked unchecked. "Check registrations" (Run tab) goes through every decided registration
again, unchecked ones first, in the same window: results computed elsewhere (a server) can be looked at and checked
on your own computer. A changed decision does not redo a sum already made: sum again from the Session tree.

### Structures added after the plan

A structure the plan does not have (or your own version of one) can be added from the Structures window of the Data
tab, in three ways:

- Draw: on the Slices tab of a run of the plan, click the points of a contour (right-click or double-click closes it),
  on as many slices of one view as you like; slices between two drawn ones are filled by shape-based interpolation.
  The middle button moves the view while drawing.
- Label volume: a FreeSurfer segmentation (`aseg.mgz`, `aparc+aseg.mgz`, `.mgh`) or any NIfTI-1 label map
  (`.nii`, `.nii.gz`, with scanner coordinates; NIfTI-2 is not read); each chosen label becomes a structure, named
  from `FreeSurferColorLUT.txt` when one is found beside the file or in `$FREESURFER_HOME` (else from the standard
  aseg names). The volume must be in the space of the
  series it was made from: the planning images, or a follow-up series with a confirmed registration, which carries it
  to the plan. Its scanner coordinates (RAS) are taken as the DICOM patient coordinates of that series with x and y
  negated.
- STL: closed surfaces in mm (as Brainlab exports objects), in the DICOM patient coordinates (LPS) of the planning
  images or of a registered series, or in RAS; cut into contours 0.5 mm apart.

They are kept in `OUTPUT/extraStructures/` (the data they need copied there) and listed as `extra:<name>` with the
plan's own structures, with a role like any other. A new structure goes into the runs already made at once (its
voxels in `regions.npz`, a row in `structures.csv`, its curves in `dvh.csv`), so it appears in the Output tab without
a new run; later runs and sums include it.

### Sessions: staged, fractionated and repeated treatments

The plans of one patient are summed voxel by voxel when their archives are named with tokens (`ALPHA-t1-s1.lgp`,
`ALPHA-t1-s2.lgp`, `ALPHA-t2.lgp`) or placed by hand in the window (Data, column "Session"; "Session tree…" shows them
all). Each plan is run on its own: its BED holds its own delivery, pauses and repair. BEDs of sessions on different
days add (the interaction between two sessions decays with the repair half-times and is below 0.1 % after a day);
sessions on the same day or on consecutive days (possibly less than a day apart) and members without a date are
flagged, as their repair overlap is not in the sum.

The other plans are carried into the Leksell frame of the first one (lowest t, s, f) through registrations of their
planning images, confirmed by you like any other (the TPS's own when two archives share an image stack, otherwise
BEDMAP's), and resampled on a 0.5 mm Leksell box covering every place where one of them gives 1 Gy or more. As in a
single plan, the grid changes at 1 Gy: where a plan gives less, and outside the box, its 2 mm grid is used, so the
structure statistics (the skull's too) cover the whole structure. When you run the plans of such a patient, the
registrations are queued with the run and the sum is computed as soon as the plans are done and the registrations
confirmed. The sum appears among the results as `<pseudonym>__sessions__<profile>`: the BED of each treatment (t1,
t2 ...) and in total, every plan's structures under each, and the dose and SFED maps. The total over treatments
years apart is an upper bound: the linear-quadratic model has no long-term recovery of the tissue.

From the command line: `python bedmap.py sessions --out OUTPUT [--patients P-001]`.

Sums start as soon as their plans are done and their registrations confirmed, beside a plan run that is still going.

Check of the sum: when a later session's RTSTRUCT holds an isodose surface the TPS carried over from an earlier one
(`*Plan1_TgtA_18.0Gy@50%`, through the TPS's own registration), the sum compares it with BEDMAP's dose of that earlier
plan at the same level, carried by BEDMAP's registration: Dice and equivalent shift in the log, in `summary.json`
(`isodoseChecks`) and in the Output columns `IsoCheckDice`, `IsoCheckShiftMm` (a shift over 1 mm is flagged). It tests
the registration and the engine together, with a surface that comes from neither.

### Output table

The tab "Output" is a table with one row per plan run (and per sum of sessions) and the columns you name in its header
cells, from the catalogue in [`docs/metrics.md`](docs/metrics.md) (the same as a Word file, `docs/metrics.docx`,
Turkish `docs/metrics_tr.docx`; also listed in the tab): for
example `Dmean_head`, `IntBED_tgt1`, `D0p03cc_oar1`, `V12Gy_nontgt`, `CIpaddick_tgt1`, `BEDmean_tgt1_t2`. A name is
`<quantity>[_<region>][_t<k>][_gp][_BRa9|_BRss|_BRa9SFED|_BRssSFED]` (`_gp`: the TPS's own value; `_BR..`: BEDROCK's BED of a dose;
both below); regions are the head, the head outside the targets, all targets, each target, all
organs at risk and each organ at risk, numbered in the order of the plan's structure list. The names are valid SPSS
variable names as they stand. "Copy table" puts the table on the clipboard for a spreadsheet; "Save CSV..." writes it
(point as decimal separator), "Save Excel..." as an `.xlsx` workbook with the numbers as numbers. The column list is kept in `OUTPUT/outputColumns.json`, the computed cells in
`OUTPUT/outputCache.json` (read again on the next opening; "Recalculate" computes everything anew).

The header row and the first two columns (`#`, the order the runs finished, and the first column of your list: drag
another column to the front to change it) stay in place when the table scrolls. The strip under the header sorts:
a click ascending, another descending (numbers as numbers, empty cells last); `#` gives the order back. Dragging a
header to an edge scrolls the table along.

Region quantities are formed from the voxels of each structure that a run writes in `regions.npz` (fine grid where
the dose is 1 Gy or more, 2 mm grid below; see "Two grids"), so unions of structures are exact. A run folder without
regions.npz (not a whole run) gives empty region columns until the plan is run again.

The column `planStatus` is always in the table, beside the plan (also in the Data tab, column "State"), so that a draft
is never taken for the treated plan:

- `Exported`: state 5;
- `Draft/Anonymized (RTPLAN approved | not-approved | missing)`: state 2, which is what a
  draft and an anonymised copy of a treated plan both look like. The RTPLAN tells them apart: the TPS exports a
  draft as UNAPPROVED. With the RTPLAN not-approved or missing the plan is shown in orange in the Data tab and flagged
  in the run.

BEDMAP reads plan state 5 as Exported (the archive then holds an export ID and a treatment number) and state 2 as
Draft/Anonymized (no export in the archive). `rtplanApproval` gives the RTPLAN's own status.

### TPS values (no engine)

The profile `gp` (Settings tab, last in the list) is not a profile: it reads the TPS's own dose, the RTDOSE export,
as it is, and skips the dose engine, so a plan takes a minute or two on any computer, with or without a GPU. It needs
the RTPLAN (or an image stack) for the frame and the RTDOSE export; the structures, roles, prescriptions and indices
are the same as for a computed run. Its folder is `<plan>__gp`.

In the Output tab a column ending in `_gp` takes the same quantity from that run, so the TPS's numbers stand beside
BEDMAP's in one row: `Dmean_tgt1` and `Dmean_tgt1_gp`, `CIpaddick_tgt1` and `CIpaddick_tgt1_gp`. What the RTDOSE
cannot give stays empty: BED and SFED (the RTDOSE holds the total dose, not the dose of each shot), and any region the
RTDOSE grid cuts (usually the head, so `V12Gy_head_gp` is empty; targets and nearby organs are inside it). Every voxel
of the RTDOSE grid counts, with no 1 Gy floor. Session sums leave `gp` out. With `gp` alone the gamma check needs no
`physicsTps` run.

### BEDROCK's BED of a dose (_BRa9, _BRss, _BRa9SFED, _BRssSFED)

A dose column (`Dmin`, `Dmean`, `Dmax`, `D<x>pct`, `D<x>cc`, `Rx`) ending in `_BRa9` or `_BRss` takes that dose as a
reference-point dose and turns it into a BED with BEDROCK's own functions, called as they are:

- `_BRa9`: `bedrockApproximatedBed` (Jones & Hopewell 2019, eq. A9): the plan's n shots as n equal isocentres; the
  plan's beam-on time and shot count; total time = the run's treatment time, the beam-on time and the pauses of its
  pause model (fixed: (n - 1) x 3.5 s);
- `_BRss`: `bedrockSingleShot` (Millar & Canney 1993, eq. 27): the whole beam-on time as one continuous exposure;
- `_BRa9SFED`, `_BRssSFED`: the SFED of that BED, the dose that given at once has the same BED (Gy), as for the
  engine's SFED.

The constants (alpha/beta, repair half-lives, partition) are those of the run. With `_gp` before it the dose is
the TPS's, so the TPS-values runs (no engine) give a BED too: `Rx_tgt1_gp_BRa9`, `Dmax_tgt1_gp_BRa9`. These
are plan-level approximations of the methods BEDROCK implements, not the voxel BED of the engine (`BEDmax_tgt1`);
sums of sessions leave them empty. BEDROCK is found as for the BED (setting `bedrockPath`, `BEDROCK_HOME`, or a
BEDROCK folder next to BEDMAP); without it these columns are marked as errors.

## Validation

The dose engine was compared with the TPS's exported doses on the public VS-SEG collection (TCIA, CC BY 4.0); the
comparison and its results will be reported in an article. [`docs/crossPlatform.md`](docs/crossPlatform.md) compares the
results of seven plans across operating systems and devices.

## Software

The versions BEDMAP was tested and validated with, on Python 3.14 (exactly: `requirements-lock.txt`):

- NumPy 2.4: Harris CR, Millman KJ, van der Walt SJ, et al. Array programming with NumPy. Nature 2020;585:357-362.
  doi:10.1038/s41586-020-2649-2
- SciPy 1.18: Virtanen P, Gommers R, Oliphant TE, et al. SciPy 1.0: fundamental algorithms for scientific computing in
  Python. Nat Methods 2020;17:261-272. doi:10.1038/s41592-019-0686-2
- pydicom 3.0: Mason D, et al. pydicom (version 3.0.2). Zenodo. doi:10.5281/zenodo.19119715
- wgpu-py 0.32: pygfx contributors. wgpu-py (version 0.32.0). Zenodo. doi:10.5281/zenodo.18836262; the WebGPU
  specification of the W3C.
- Matplotlib 3.11: Hunter JD. Matplotlib: a 2D graphics environment. Comput Sci Eng 2007;9(3):90-95.
  doi:10.1109/MCSE.2007.55
- pandas 2.3: McKinney W. Data structures for statistical computing in Python. Proc 9th Python in Science Conf
  2010:56-61. doi:10.25080/Majora-92bf1922-00a
- For single features, installed with `requirements.txt`: imagecodecs (Gohlke C, doi:10.5281/zenodo.6915978) for
  compressed DICOM images, openpyxl for the Excel output; optional: SimpleITK (see References) for registration.

## Authorship and ownership

BEDMAP is the personal work of its author, Alperen Sözer. It was developed outside official duties and without
the use of any employer's resources, and its copyright belongs to the author. (Statement of 16 December 2026.)

## Licence

© 2026 Alperen Sözer.

BEDMAP is released under the **GNU Affero General Public License v3.0 or later**; see [`LICENSE`](LICENSE). You may
use, study, modify and redistribute it freely; if you distribute a derivative work, or let others use a modified
version over a network (as a web service), it must carry the same licence and you must offer its source.

That means BEDMAP cannot be shipped inside a closed-source product, nor run modified as a closed service. If that is
what you need, a separate commercial licence is available; see [`COMMERCIAL.md`](COMMERCIAL.md). Contributions: [`CONTRIBUTING.md`](CONTRIBUTING.md).

## Trademarks

Leksell, Leksell Gamma Knife, Gamma Knife, Leksell GammaPlan, Perfexion, Icon and Esprit are trademarks of Elekta AB. BEDMAP is not affiliated with or endorsed by Elekta.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/wolfswordLockupDark.png">
    <img src="docs/images/wolfswordLockup.png" width="300" alt="wolfsWord™_labs: every word measured">
  </picture>
</p>

## References

The metric definitions give their own references in [`docs/metrics.md`](docs/metrics.md).

**Dose engine and machine geometry**

- Cho Y-B, van Prooijen M, Jaffray DA, Islam MK. Verification of source and collimator configuration for Gamma Knife
  Perfexion using panoramic imaging. Med Phys 2010;37(3):1325-1331. doi:10.1118/1.3327458
- Lindquist C, Paddick I. The Leksell Gamma Knife Perfexion and comparisons with its predecessors. Neurosurgery
  2007;61(3 Suppl):130-141. doi:10.1227/01.neu.0000289726.35330.8a
- Yuan J, Lee R, Dusenbery KE, et al. Development of a Monte Carlo model for treatment planning dose verification of
  the Leksell Gamma Knife Perfexion radiosurgery system. J Appl Clin Med Phys 2016;17(4):190-201.
  doi:10.1120/jacmp.v17i4.6196
- Schlesinger DJ, Yen CP, Lindquist C, Steiner L. Gamma Knife: technical aspects. In: Lozano AM, Gildenberg PL,
  Tasker RR, eds. Textbook of Stereotactic and Functional Neurosurgery. Berlin: Springer; 2009. chapter 58.
  doi:10.1007/978-3-540-69960-6_58
- Best RCM. A complete dosimetric model of the Gamma Knife Perfexion using PENELOPE Monte Carlo codes [PhD
  dissertation]. Winston-Salem, NC: Wake Forest University; 2012. hdl:10339/37443
- Kim TH, Schaarschmidt T, Yang HJ, Kim YK, Chun KJ, Choi Y, Chung HT. Development of an IAEA phase-space dataset for
  the Leksell Gamma Knife Perfexion using multi-threaded Geant4 simulations. Phys Med 2019;64:222-229.
  doi:10.1016/j.ejmp.2019.07.002
- Pappas EP, Moutsatsos A, Pantelis E, et al. On the development of a comprehensive MC simulation model for the Gamma
  Knife Perfexion radiosurgery unit. Phys Med Biol 2016;61(3):1182-1203. doi:10.1088/0031-9155/61/3/1182
- Chagas Saraiva CW, Cardoso SC, Groppo DP, De Salles AAF, de Ávila LF, Ribeiro da Rosa LA. Gamma Knife radiosurgery for
  vestibular schwannomas: evaluation of planning using the sphericity degree of the target volume. PLoS One
  2020;15(1):e0225638. doi:10.1371/journal.pone.0225638
- Therriault-Proulx F, Pino R, Yang JN, Beddar AS. Quality assurance for Gamma Knife Perfexion using the Exradin W1
  plastic scintillation detector and Lucy phantom. Phys Med Biol 2019;64(22):225007. doi:10.1088/1361-6560/ab4ac3
  (eq. 1: the virtual source of the inverse square)
- Zhang P, Dean D, Wu QJ, Sibata C. Fast verification of Gamma Knife treatment plans. J Appl Clin Med Phys
  2000;1(4):158-164. doi:10.1120/jacmp.v1i4.2638
- Smith DR, Saadatmand HJ, Wu CC, et al. Treatment outcomes and dose rate effects following Gamma Knife stereotactic
  radiosurgery for vestibular schwannomas. Neurosurgery 2019;85(6):E1084-E1094. doi:10.1093/neuros/nyz229
- Kim JJ, Kim GH, Park YG, Chang JH. Comparison of efficiency in dose planning of the Leksell Gamma Knife Perfexion and
  Model C: clinical study. J Korean Brain Tumor Soc 2012;11:114-117.
- Petti PL. Gamma Knife radiosurgery. AAPM Annual Meeting, continuing education lecture; slide "GK Perfexion: Selected
  Technical Specifications". https://amos3.aapm.org/abstracts/pdf/68-19901-237350-85912.pdf
- Hopewell JW, Millar WT, Lindquist C, Nordström H, Lidberg P, Gårding J. Application of the concept of biologically
  effective dose (BED) to patients with vestibular schwannomas treated by radiosurgery. J Radiosurg SBRT
  2013;2(4):257-271. PMID 29296371 (the per-shot doses of the planning system on its 31 x 31 x 31 cube)
- Millar WT, Hopewell JW, Paddick I, Lindquist C, Nordström H, Lidberg P, Gårding J. The role of the concept of
  biologically effective dose (BED) in treatment planning in radiosurgery. Phys Med 2015;31(6):627-633.
  doi:10.1016/j.ejmp.2015.04.008 (as Hopewell et al. 2013)
- Tuleasca C, Knisely J, Levivier M. Reply to the letter to the editor regarding "Biologically effective dose for
  vestibular schwannomas: the truth and nothing but the truth". Neurosurg Rev 2022;45:2497-2498.
  doi:10.1007/s10143-022-01804-5

**Single-beam profiles**

- Pipek J, Novotný J, Novotný J Jr, Kozubíková P. A modular Geant4 model of Leksell Gamma Knife Perfexion. Phys Med
  Biol 2014;59(24):7609-7623. doi:10.1088/0031-9155/59/24/7609
- Rudek B, Bernstein K, Osterman S, Qu T. Replacing gamma knife beam-profiles on film with point-detector scans. J Appl
  Clin Med Phys 2022;23(3):e13522. doi:10.1002/acm2.13522
- Maraghechi B, Kim T, Mitchell TJ, Goddu SM, Dise J, Kavanaugh JA, Zoberi JE, Mutic S, Knutson NC. Filmless quality
  assurance of a Leksell Gamma Knife Icon. J Appl Clin Med Phys 2021;22(1):59-67. doi:10.1002/acm2.13070
- Kawrakow I, Rogers DWO, Mainegra-Hing E, Tessier F, Townson RW, Walters BRB. EGSnrc toolkit for Monte Carlo
  simulation of ionizing radiation transport [release v2026]. doi:10.4224/40001303 (2000) (the EDKnrc user code: the
  water kernels of the profiles and PKS, and the Co-60 kernel of the scatter tail, tools/scatterTail.json)
- Mackie TR, Bielajew AF, Rogers DWO, Battista JJ. Generation of photon energy deposition kernels using the EGS Monte
  Carlo code. Phys Med Biol 1988;33(1):1-20. doi:10.1088/0031-9155/33/1/001 (the kernels' check)
- Mainegra-Hing E, Rogers DWO, Kawrakow I. Calculation of photon energy deposition kernels and electron dose point
  kernels in water. Med Phys 2005;32(3):685-699. doi:10.1118/1.1861412
- Rogers DWO, Bielajew AF. Calculated buildup curves for photons with energies up to 60Co. Med Phys 1985;12(6):738-744.
  doi:10.1118/1.595657 (Table I, 1.25 MeV: the build-up below the skin of the ray profiles, bedmap/dose.py)
- Hur BI, et al. Validation of Gamma Knife Perfexion dose profile distribution by a modified variable ellipsoid
  modeling technique. J Korean Neurosurg Soc 2021;64(1):13-22. doi:10.3340/jkns.2020.0186
- Agostinelli S, et al. Geant4 - a simulation toolkit. Nucl Instrum Methods Phys Res A 2003;506(3):250-303.
  doi:10.1016/S0168-9002(03)01368-8; Allison J, et al. Recent developments in Geant4. Nucl Instrum Methods Phys Res A
  2016;835:186-225. doi:10.1016/j.nima.2016.06.125 (Geant4 11.4: the skin and collimator-electron tables, the checks
  of PKS and of the head-size table)

**BED**

- Millar WT, Canney PA. Derivation and application of equations describing the effects of fractionated protracted
  irradiation, based on multiple and incomplete repair processes. Part I. Derivation of equations. Int J Radiat Biol
  1993;64(3):275-291. doi:10.1080/09553009314551431
- Pop LAM, Millar WT, van der Plas M, van der Kogel AJ. Radiation tolerance of rat spinal cord to pulsed dose rate
  (PDR-) brachytherapy: the impact of differences in temporal dose distribution. Radiother Oncol 2000;55(3):301-315.
  doi:10.1016/S0167-8140(00)00205-X
- Jones B, Hopewell JW. Modelling the influence of treatment time on the biological effectiveness of single
  radiosurgery treatments: derivation of "protective" dose modification factors. Br J Radiol 2019;92:20180111.
  doi:10.1259/bjr.20180111
- Park C, Papiez L, Zhang S, Story M, Timmerman RD. Universal survival curve and single fraction equivalent dose. Int
  J Radiat Oncol Biol Phys 2008;70:847-852. doi:10.1016/j.ijrobp.2007.10.059
- Sozer A. BEDROCK: Biologically Effective Dose Research & Open Computation Kit, version 1.0.0 (software, AGPL-3.0-or-later).
  Zenodo; 2026. doi:10.5281/zenodo.25533112

**Comparison with the RTDOSE and plan metrics**

- Low DA, Harms WB, Mutic S, Purdy JA. A technique for the quantitative evaluation of dose distributions. Med Phys
  1998;25(5):656-661. doi:10.1118/1.598248
- Ju T, Simpson T, Deasy JO, Low DA. Geometric interpretation of the gamma dose distribution comparison technique:
  interpolation-free calculation. Med Phys 2008;35(3):879-887. doi:10.1118/1.2836952 (the exact gamma, bedmap/compare.py)
- Paddick I. A simple scoring ratio to index the conformity of radiosurgical treatment plans. J Neurosurg 2000;93 Suppl
  3:219-222. PMID 11143252
- Paddick I, Lippitz B. A simple dose gradient measurement tool to complement the conformity index. J Neurosurg
  2006;105 Suppl:194-201. doi:10.3171/sup.2006.105.7.194
- Shaw E, Kline R, Gillin M, et al. Radiation Therapy Oncology Group: radiosurgery quality assurance guidelines. Int J
  Radiat Oncol Biol Phys 1993;27:1231-1239. doi:10.1016/0360-3016(93)90548-a
- Wagner TH, Bova FJ, Friedman WA, et al. A simple and reliable index for scoring rival stereotactic radiosurgery
  plans. Int J Radiat Oncol Biol Phys 2003;57:1141-1149. doi:10.1016/s0360-3016(03)01563-3
- Flickinger JC, Kondziolka D, Pollock BE, et al. Complications from arteriovenous malformation radiosurgery:
  multivariate analysis and risk modeling. Int J Radiat Oncol Biol Phys 1997;38:485-490.
  doi:10.1016/s0360-3016(97)89481-3
- ICRU Report 83. Prescribing, recording, and reporting photon-beam intensity-modulated radiation therapy (IMRT). J
  ICRU 2010;10(1).
- ICRU Report 91. Prescribing, recording, and reporting of stereotactic treatments with small photon beams. J ICRU
  2014;14(2).

**Images, structures and registration**

- Raya SP, Udupa JK. Shape-based interpolation of multidimensional objects. IEEE Trans Med Imaging 1990;9(1):32-42.
  doi:10.1109/42.52980
- Maes F, Collignon A, Vandermeulen D, Marchal G, Suetens P. Multimodality image registration by maximization of mutual
  information. IEEE Trans Med Imaging 1997;16:187-198. doi:10.1109/42.563664
- Viola P, Wells WM III. Alignment by maximization of mutual information. Int J Comput Vis 1997;24:137-154.
  doi:10.1023/A:1007958904918
- Mattes D, Haynor DR, Vesselle H, Lewellen TK, Eubank W. PET-CT image registration in the chest using free-form
  deformations. IEEE Trans Med Imaging 2003;22:120-128. doi:10.1109/TMI.2003.809072
- Lowekamp BC, Chen DT, Ibáñez L, Blezek D. The design of SimpleITK. Front Neuroinform 2013;7:45.
  doi:10.3389/fninf.2013.00045
- Yaniv Z, Lowekamp BC, Johnson HJ, Beare R. SimpleITK image-analysis notebooks: a collaborative environment for
  education and reproducible research. J Digit Imaging 2018;31:290-303. doi:10.1007/s10278-017-0037-8

**Validation data**

- Shapey J, Kujawa A, Dorent R, et al. Segmentation of vestibular schwannoma from MRI, an open annotated dataset and
  baseline algorithm. Sci Data 2021;8:286. doi:10.1038/s41597-021-01064-w. Data: The Cancer Imaging Archive,
  doi:10.7937/TCIA.9YTJ-5Q73 (CC BY 4.0)
- Clark K, Vendt B, Smith K, et al. The Cancer Imaging Archive (TCIA): maintaining and operating a public information
  repository. J Digit Imaging 2013;26(6):1045-1057. doi:10.1007/s10278-013-9622-7
