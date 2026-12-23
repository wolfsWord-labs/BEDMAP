# How to use BEDMAP

> [!WARNING]
> **BEDMAP is not a medical device and is not for clinical use.** It must not be used in any decision about the
> treatment of a patient. Read [`DISCLAIMER.md`](../DISCLAIMER.md) before using it.

This guide takes you from the download to a table of results, step by step, with the window as it looks on
Windows (macOS and Linux look the same apart from the window frame). What BEDMAP computes, and how it was checked,
is in the [README](../README.md).

The pictures show public and synthetic plans: P-002 to P-005 are from the Vestibular-Schwannoma-SEG collection of The
Cancer Imaging Archive (Shapey et al. 2021, doi:[10.7937/TCIA.9YTJ-5Q73](https://doi.org/10.7937/TCIA.9YTJ-5Q73),
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); the pictures show doses BEDMAP computed from them), and the
three fractions of P-001 are synthetic, made up for this guide. Days are shown as a dash, and the folder of the data as `DEMO`.

Türkçesi: [howToUse_tr.md](howToUse_tr.md).

1. [Install](#1-install)
2. [Prepare the data](#2-prepare-the-data)
3. [Data: list the plans](#3-data-list-the-plans)
4. [Settings](#4-settings)
5. [Run](#5-run)
6. [Results](#6-results)
7. [Sessions: fractions, stages and repeated treatments](#7-sessions-fractions-stages-and-repeated-treatments)
8. [DICOM RT agreement](#8-dicom-rt-agreement)
9. [Output: one table for statistics](#9-output-one-table-for-statistics)
10. [The command line](#10-the-command-line)
11. [When something goes wrong](#11-when-something-goes-wrong)

## 1. Install

### 1.1 Python

Install Python 3.11 or newer from [python.org](https://www.python.org/downloads/) (BEDMAP is tested with 3.14).
Keep the installer's defaults: they include Tk, which the window needs.

- **Windows:** the python.org installer, or Python from the Microsoft Store.
- **macOS:** the python.org installer. Homebrew's Python works too, after `brew install python-tk`.
- **Linux:** the distribution's Python 3.11 or newer, with its Tk and venv packages; on Debian and Ubuntu:
  `sudo apt install python3-tk python3-venv`.

### 1.2 BEDMAP and BEDROCK, side by side

BEDMAP computes no BED without [BEDROCK](https://github.com/wolfsWord-labs/BEDROCK) (all versions: doi:[10.5281/zenodo.25533111](https://doi.org/10.5281/zenodo.25533111)), a separate implementation of the same
equation that every run is checked against. Download both (on GitHub: *Code*, *Download ZIP*, then unpack; or
`git clone`) and put the two folders side by side in one folder of your choice:

```
Programs/
  BEDMAP-main/
  BEDROCK-main/
```

The folder names may stay as GitHub gives them (`BEDMAP-main`, `BEDROCK-main`) or be shortened to `BEDMAP` and
`BEDROCK`.

### 1.3 The packages: venvCreator

BEDMAP and BEDROCK need some Python packages (numpy, scipy, pandas, pydicom, matplotlib, wgpu and a few more, about
0.4 GB). `venvCreator` installs them once, for both, in a virtual environment `Programs/.venv` beside the two
folders:

- **Windows:** double-click `venvCreator.bat` in `BEDMAP-main` (or in `BEDROCK-main`; either does both).
- **macOS:** double-click `venvCreator.command`. If macOS refuses to open a file from the internet, right-click it,
  choose *Open*, and confirm once.
- **Linux:** in a terminal, `sh venvCreator.sh` inside `BEDMAP-main`.

A window shows the progress; it takes a few minutes and needs the internet. It ends with
`Done: ...\Programs\.venv`. Run it again whenever you want to update the packages.

> **Already have a virtual environment, or a Python you prefer?** Skip `venvCreator`. Install the packages there
> (`pip install -r requirements.txt` in each of the two folders) and either start BEDMAP from that environment, or
> choose its Python once in the window (Settings, *Python for the starters*, [4.1](#41-the-top-of-the-tab)).

### 1.4 Open BEDMAP

- **Windows:** double-click `BEDMAP.bat`.
- **macOS:** double-click `BEDMAP.command` (the first time, right-click, *Open*, as above). The Terminal window that
  opens with it can be minimised.
- **Linux:** the first time from a terminal, `sh BEDMAP.sh` in `BEDMAP-main`. BEDMAP asks whether to list itself
  among your applications; answer *Yes*, and from then on open it from the applications list or the dock.

The starters find `Programs/.venv` by themselves. The first start takes a few seconds.

### 1.5 Check BEDROCK

At the bottom of the *Settings* tab, under *BEDROCK*, a green line says `found:` and the path of BEDROCK. If it says
`not found`, press *Browse...* beside *BEDROCK folder*, choose the BEDROCK folder and *Save settings*.

![BEDROCK found](images/en/bedrock.png)

## 2. Prepare the data

### 2.1 What to export from the TPS

For every plan:

| what | how | needed for |
|---|---|---|
| the archive, `.lgp` | the TPS's archive export of the patient | dose and BED: shots, times, sectors, skull, images |
| the DICOM-RT export | RTPLAN, RTDOSE and RTSTRUCT of the plan, into a folder | structure statistics, the check against the TPS's dose |

The archive alone is enough for the dose and BED maps; without it, see [2.4](#24-without-the-archive). Structure statistics (per target or organ at risk) need the
RTSTRUCT; the comparison with the TPS needs the RTDOSE. Export anonymised plans where you can; BEDMAP lists
patients under pseudonyms, but file names, plan names and comments can still identify them, and the files on your
disk still hold what the TPS wrote into them.

### 2.2 Names

BEDMAP tells patients, sessions and follow-up scans apart by the **names you give the files and folders**, not by
the patient ID (which can change at every export):

```
<code>-<tokens>
```

The code is your own patient code, never a name or an ID number. The tokens say which treatment, stage or fraction
a plan is:

| file or folder | is |
|---|---|
| `ALPHA-t1.lgp` | the archive of treatment 1 of patient ALPHA |
| `ALPHA-t1/` | the DICOM-RT export of that plan |
| `ALPHA-t2.lgp` | a second treatment, years later |
| `BRAVO-t1-s1.lgp`, `BRAVO-t1-s2.lgp` | stages 1 and 2 of a volume-staged treatment |
| `CHARLIE-t1-f1.lgp` ... `CHARLIE-t1-f3.lgp` | three fractions, each in an archive of its own |
| `ALPHA-m1/` | a follow-up MR (the folder of its DICOM series) |

A missing token means 1 (`ALPHA.lgp` is `ALPHA-t1-s1-f1`). The full rules are in the README,
[Naming files and folders](../README.md#naming-files-and-folders).

### 2.3 One data folder

Put everything in one folder; sub-folders are fine:

```
DATA/
  ALPHA-t1.lgp
  ALPHA-t1/        RTPLAN, RTDOSE, RTSTRUCT
  BRAVO-t1-f1.lgp
  BRAVO-t1-f1/
  BRAVO-t1-f2.lgp
  ...
```

Choose an **output folder** too, outside the data folder, on a disk with room: about 0.03-0.1 GB per plan and
profile, 0.45 GB more with the DICOM RT Dose files.

### 2.4 Without the archive

When a plan's archive cannot be shared, its DICOM-RT export can run on its own if a small table beside it gives the
collimator of every sector of every shot, which the export does not hold. Copy them from the TPS's shot list into a
CSV file named after the RTPLAN file with `sectors` added (`RP_plan.sectors.csv` beside `RP_plan.dcm`):

```
beam,sector1,sector2,sector3,sector4,sector5,sector6,sector7,sector8,x,y,z
1,8,8,16,8,0,8,8,8,102.7,100.0,94.8
2,4,4,4,4,4,4,4,4,100.9,92.9,96.2
```

- `beam`: the RTPLAN beam number (the shot); `sector1` ... `sector8`: 4, 8 or 16 mm, 0 for a blocked sector.
- `x`, `y`, `z` (the shot's Leksell coordinates) are optional but worth copying: they place the frame. When the shots
  are too few or too close together to give its rotation, BEDMAP measures the rods of the MR indicator in the planning
  MR instead; the Data tab then shows **Check frames**: rings on three slices of the MR mark the rods it found, and
  they should sit on the bright rod dots on both sides. Confirm or reject; until then the plan waits.
- An `order` column (1, 2, ...) gives the delivery order when the RTPLAN order is not the one delivered.
- The head is the `*Skull` of the RTSTRUCT. Without one, a table named with `ssi` gives the TPS's skull
  measurements: `ring,column,radiusMm`, ring 0 the vertex, rings 1-4 downwards, columns 0-7 around each ring
  (this needs `x`, `y`, `z` in the sectors table).

```
DATA/
  DELTA-t1/        RTPLAN, RTDOSE, RTSTRUCT, the planning MR, RP_plan.sectors.csv
  DELTA-m1/        a follow-up MR
```

In the Data tab the plan shows as "DICOM-RT export, no archive". An archive gives the calibration dose rate, decayed
to the treatment day; without it the dose rate comes from the RTPLAN's focus dose rates, worked back through the
placements of the sectors table, so the focus check of the run compares the shots with each other: a shot far from the others usually means a typing error in its
row. Follow-up MR is registered to the planning MR of the export (SimpleITK). The README,
[Running without the archive](../README.md#running-without-the-archive), has the details.

If a plan has an archive too, the table is listed but not used. Settings, *Tables beside the export*, "the tables, in
place of the archive" uses them anyway, for an experiment (for example another sector pattern or delivery order).

## 3. Data: list the plans

![The Data tab](images/en/data.png)

1. **Data folder** and **Output folder**: *Browse...* to each (*Open* shows it in the file manager).
2. **Build inventory**: BEDMAP reads every archive and DICOM file under the data folder and lists the plans. This
   takes from seconds to a few minutes; the list is kept in the output folder (`inventory/`), and *Reload inventory*
   reads it back the next time.
3. Each row is a plan: its pseudonym (`P-001`), the archive, the state of the plan in the TPS, shots, beam-on time,
   collimators, the head model (*Skull*), whether the RTPLAN and RTDOSE exports were found, the TPS's dose algorithm
   and *Flags* (what needs a look). Scroll right for the columns *Structures*, *Follow-up / session MR* and *Session*.
4. Tick the plans to run: *Select runnable* ticks every plan that can be run.

The link between pseudonyms and patient IDs is written once, to `OUTPUT/inventory/pseudonyms.csv`. It is the key to
the pseudonyms. `inventory/` also lists data paths, archive file names, the planning system's free text and DICOM UIDs,
and a plan's key is part of its run folders' names: **before you share an output folder, take out the whole
`inventory/` folder and look at the run folders' names.**

### 3.1 Structures

A click in the *Structures* cell of a plan opens its structures as the TPS named and typed them. Correct a role here
when the planning system has it wrong (a target typed as an organ at risk, a structure to leave out): the roles decide
which structures count as targets (V12 outside targets, conformity indices) and which appear in the results. *Back to
the plan* undoes your changes. The Output tab uses a changed role or target number at once, without a new run; the
run's own files (report, DVH, structure statistics) keep the roles they were run with until the next run, and a
structure left out at the run comes back only with a new run.

The column *Slot (colour)* gives each structure's slot (`tgt1`, `oar2`, `skull` ...: its place among the plan's targets,
organs at risk or structures not defined) and its colour, the same in every plan (Settings, *Structure colours*). A tick
in *0.25 mm* (targets and organs at risk) also computes the structure's statistics on a 0.25 mm grid of points inside its
contour, a second row `<name> (0.25 mm)` in its results: for small structures such as the cochlea. The tick holds for the
slot in every plan and is saved with the settings.

![Structures of a plan](images/en/structures.png)

### 3.2 The head model

The *Skull* cell says which head model the dose engine uses: the `*Skull` structure of the RTSTRUCT export when
the TPS exported one, otherwise the skull measurements stored in the archive. With both, *automatic* is the default:
the `*Skull`, unless the beams enter the head above its last contour (the export covers only the slices of the image
stack), then the skull measurements. A click lets you choose.

### 3.3 Sessions

*Session tree...* shows how BEDMAP placed each patient's plans by treatment, stage and fraction, read from the
names. Section [7](#7-sessions-fractions-stages-and-repeated-treatments) explains the sums.

![Session tree](images/en/sessionTree.png)

## 4. Settings

![The Settings tab](images/en/settings.png)

### 4.1 The top of the tab

- **Appearance:** light or dark.
- **Structure colours:** the colour of each slot (skull, SSI skull model, target 1 ..., organ at risk 1 ..., not defined
  1 ...), the same in every plan on the Slices and DVH tabs, in the structure view and in the plan report.
- **Python for the starters:** which Python `BEDMAP.bat`, `BEDMAP.command` and `BEDMAP.sh` open the window with.
  Leave it at *the first one they find* after `venvCreator`. *Use this one* keeps the Python of the window that is
  open now; *Choose...* picks a `python` file; *Clear* goes back to the default.

### 4.2 Single-beam profiles

The dose engine needs the dose profile of one beam, which published measurements disagree on; each profile is a
file in `profiles/`, and each ticked profile gives a result of its own.

- **physicsTmr10** (the default): beams computed from the Co-60 sources and an EGSnrc water kernel, on the TPS's beam
  model, with the off-axis dose changing along each beam and building up in the outer 5 mm under the skin.
- **physicsTps**: the same tables in the form the TPS's exported doses take (no build-up; the planning system's
  calculation matrices). It stays ticked while the comparison with the TPS's RTDOSE is on: the other profiles are
  checked against the TPS through it. Whether the RTDOSE was exported on a coarse grid outside the calculation
  matrices is read from the RTDOSE itself (the run's log says which); `--coarseExport` or `--fineExport` sets it.
- **pksTmr10**: every beam convolved on the head; the most physical dose, about 2 minutes per plan on an
  NVIDIA GPU.
- **microDiamondDerived** and **filmDerived** are sensitivity cases: how much a result depends on the
  single-beam profile.
- **gp** is not a profile: it reads the TPS's own dose (RTDOSE) as it is, without the engine and without BED, so that
  the TPS's numbers stand beside BEDMAP's in the Output table.

### 4.3 BED constants and delivery

The defaults are those of the radiosurgery BED literature (alpha/beta 2.47 Gy and two repair half-lives measured in
the rat spinal cord, Pop 2000) and of BEDROCK. The pause between shots and the delivery order change the BED, because tissue repairs during pauses.
Leave them as they are unless your study needs other values; the constants used are written into every result.
The pause between shots is 3.5 s by default (the couch and the collimators move at the same time). The delivery order
*automatic* takes, in turn: an order table (the `order` column of a sectors table, or `<archive name>.order.csv` beside
an archive, with the columns `plan`, `shot`, `order` filled in from the protocol's Run-Step list;
`python tools/tablesTemplate.py ARCHIVE.lgp` writes an empty one), the RTPLAN's order when it was exported, else the
shots from the lowest one on to the nearest. An archive does not hold the delivery order, so without an RTPLAN or an
order table the order is a stand-in, and the summary says so.
*Tissues* below them holds named sets of the four constants for structures that need others (a metastasis with
alpha/beta 10 Gy, for instance): *Add...* starts from the values above. *Tissue of the targets* and *Tissue of the
organs at risk* give every structure of that role its tissue; a single structure takes its own in the structure table
(Data tab, the structure column, *Tissue*). The BED map and the head keep the values above; the statistics of a
structure, its SFED and its BEDRx use its tissue.
*Compare the other delivery orders* (off by default) also computes the BED of the other orders: the summary gives the
median voxel change, and the Slices tab shows each order's BED or its change against the chosen order (%). It makes a
run longer.

### 4.4 Geometry, computation and outputs

Scroll down for the grid, the reach around a shot, the GPU, the gamma criteria, how many plans run at once and
memory use, and *Full low-dose check (research)*: leave it off. Ticked, the dose is also computed on every RTDOSE voxel
down to the floor given below it (1 % of the maximum dose), at any distance from the shots, kept in the dose map, and
compared with the TPS per dose band: for research and stress tests of the engine only, much slower, with large files; an orange note says so and *Run* asks first.
*Leksell grid voxels* (plans run on a Leksell box, without an RTDOSE grid): *automatic* takes 0.5 mm when the plan's
smallest target is below 4 cm³, else 1 mm; on 1 mm voxels a target of a few cm³ and its minimum dose come out a few per
cent off. 0.5 mm takes about eight times longer.
Without a GPU, *Dose on the CPU* offers a fast mode (single precision, the skull entry on a 2 mm grid): 1.3 to 2
times quicker, within 0.01 % of the reference mode, which stays the default. *From the saved dose of each shot*: when a
run saved the dose of each shot (Outputs, below), the next run of those plans computes the BED, the structures and the
outputs again from it with the BED settings of this page (alpha/beta, repair half-lives, interval, order), without the
engine and with the numbers of a full run. Then the outputs (DICOM RT Dose files, off by default and also written later from the Results tab; the interactive
report; NRRD volumes for 3D Slicer; the dose of each shot, not saved, where the BED is computed or wherever the dose is
computed; how patients are named in the files; compact dose and BED maps), the notifications ([5](#5-run)) and the BEDROCK folder.

![Settings, lower part](images/en/settings2.png)

**Save settings** keeps them for the next start; *Save to file...* and *Load from file...* keep a set for a study.

## 5. Run

![The Run tab](images/en/run.png)

1. **Run selected plans** runs every plan ticked on the Data tab, with every ticked profile.
2. The log shows each step of each plan; the line at the bottom estimates the time left. A plan takes from one to a
   few minutes on a GPU, longer on the CPU.
3. **Stop safely** lets the plans being computed finish and starts no new one; every finished plan is kept.
   **Stop now** ends the run at once, with every process it started (after a confirmation); a plan not finished is
   computed again later. **Resume** runs the last run's plans again with the same settings, skipping those already
   computed, and says how many are left first; it works after the window has been closed too. On the command line
   the safe stop is a file `stop.request` in the output folder (the run then ends with exit code 3), and the resume
   the same command with `--skipDone`.
4. **Registrations to confirm** and **Check registrations** open the registrations of session sums
   ([7](#7-sessions-fractions-stages-and-repeated-treatments)).

**Notifications** (Settings, at the bottom) send a message when everything is finished, or when BEDMAP needs you
(registrations to confirm), to your phone through [ntfy](https://ntfy.sh): install the ntfy app, subscribe to a topic
of your own (for example `bedmap-yourname`) and write the same topic there; *Test* sends one message. Messages carry
counts only, no names: an ntfy.sh topic can be read by anyone who knows it.

## 6. Results

Every run writes a folder `OUTPUT/plans/<pseudonym>_<plan>__<profile>/`. The *Results* tab shows them.

### 6.1 Summary

![Summary of a plan](images/en/summary.png)

Pick a plan on the left. *Summary* lists the plan (shots, beam-on time, delivery order), the maximum dose, BED and
SFED, the volumes above 12 Gy, the BED and SFED levels, and the **check against the TPS**: the dose difference in
bands, the Dice of the 50 % isodose and the gamma pass rates. A flag in the summary says what needs a look.

### 6.2 Structures

![Structures of a plan](images/en/structureTable.png)

One row per structure: role, volume, and mean, minimum, maximum, D98 and D2 of the dose, the BED and the SFED.
The dose agrees closely with the planning system's; a structure's volume and the statistics at its edge can still
differ slightly from the TPS's report, because both programs build the structure from its contours (and the head
from the SSI radii) in their own way. The minimum is one voxel at the edge and depends on which voxels the grid and the
outline take in or leave out (as a hand-drawn outline does too), so it can differ by a few per cent: compare D98 instead.
*Copy selected rows* and *Copy whole table* (right-click) paste into a spreadsheet.

### 6.3 DVH, BED and SFED histograms

![DVH](images/en/dvh.png)

Dose, BED and SFED volume histograms of the ticked structures. Type a value or click on a chart to read the
volumes at that level.

### 6.4 Slices

![Slices](images/en/slices.png)

Dose, BED or SFED on axial, coronal and sagittal slices, with the structures (*Structures* menu) and an isodose line
(white) at the level you type. *Go to maximum* jumps to the hottest voxel; the wheel zooms, dragging moves.
*MR underlay* puts the planning images or a registered follow-up MR under the colour wash. *Save PNG...* keeps the
view.

### 6.5 The report and the files

*Open report* opens `report.html` in the browser: the same tables and histograms, interactive, to keep or send. The
report also gives each target's BED on its prescription isodose: the same prescription dose is a different BED over
the surface, where the shots give it in other shares and at other times (its 5th, 50th and 95th percentile and the
spread).

![The report](images/en/report.png)

*Open folder* shows the result folder. It holds `summary.json`, `structures.csv`, `dvh.csv`, the maps
(`dose.sparse.npz`, `bed.sparse.npz`; `tools/mapFiles.py full` writes them as `dose.npy`, `bed.npy`) and, if chosen
or written with *Write DICOM RT Dose*, the DICOM RT Dose files of the dose, the BED and the SFED, which open on the planning
images in a planning system or a DICOM viewer (BED and SFED are marked as effective, not delivered, doses).

## 7. Sessions: fractions, stages and repeated treatments

When a patient has more than one plan (stages, fractions, a second treatment), BEDMAP runs each plan on its own and
then sums them voxel by voxel, in the Leksell frame of the first plan:

1. Name the archives with their tokens (section [2.2](#22-names)) or place the plans by hand in the *Session* column
   of the Data tab. *Session tree...* shows the result.
2. Run the plans (all of them).
3. The plans are carried into one frame by registering their planning images: the TPS's own registration when two
   archives share an image stack, otherwise BEDMAP's. **Every registration is shown to you before it is used.** A
   window shows the two image sets on top of each other (green and magenta, grey where they agree); *Confirm* when
   they match, *Reject* when they do not.
4. As soon as a patient's plans are run and the registrations confirmed, the sum is made. It appears among the
   results as `<pseudonym>__sessions__<profile>`: the BED of each treatment and in total, every structure, and the
   dose and SFED maps.

![The sum of three fractions](images/en/sum.png)

The registrations wait on the Run tab (*Registrations to confirm*). *Session tree...*, *Sum what is ready* queues
those still missing. *Confirm registrations without checking* is for a server that runs unattended; registrations
confirmed that way are marked, and *Check registrations* shows them later.

**Fractions in archives of their own** (`CHARLIE-t1-f1.lgp`, `-f2`, `-f3`): each archive is one fraction; its dose
and BED are those of that fraction, and the session sum gives the course. **Several fractions in one archive**
(the TPS's number of fractions above 1): the result is already the course.

## 8. DICOM RT agreement

![DICOM RT agreement](images/en/agreement.png)

How closely BEDMAP reproduces the exported RTDOSE and RTPLAN: it checks BEDMAP, not the plan. The *DICOM RT
agreement* tab collects the check against the TPS's exported files of every plan run so far with the shipped
`physicsTps` profile: gamma pass rates, the Dice of the 50 % isodose, the dose difference in bands, the focus dose
rate against the RTPLAN and the isocentres reproduced, as a summary over all plans, a list, and a trend over treatment
or analysis dates. Untick a plan to leave it out of the summary (a phantom, a test). *Export agreement
report* writes the page for the study's records. It is a consistency check of BEDMAP against the TPS, not a
measurement.

## 9. Output: one table for statistics

![Output](images/en/output.png)

The *Output* tab makes one table of all plans: one row per plan, one column per quantity, for SPSS, R or a
spreadsheet.

1. Choose the profile.
2. The default columns are a start. **Add a column** by typing a name from the catalogue in an empty header cell
   (`Dmean_tgt1`, `V12Gy_head`, `BEDmax_oar1` ...), or double-click a quantity in the list on the right. Drag a header
   to move a column; right-click it to remove it. Red means the name is not in the catalogue.
3. *Session sums* adds the rows of the sums. *Catalogue (Word)* opens the list of every quantity with its definition
   and source.
4. *Copy table* pastes into a spreadsheet; *Save CSV...* and *Save Excel...* write a file.

A column ending in `_gp` takes the same quantity from the TPS's own dose (profile `gp`), so the TPS's value stands
beside BEDMAP's in one row.

## 10. The command line

Everything the window does can run without it, for example on a server:

```
python bedmap.py inventory DATA --out OUTPUT
python bedmap.py run --out OUTPUT --all
python bedmap.py run --out OUTPUT --plans P-001:Plan1 P-002:Plan1 --profile physicsTmr10 pksTmr10
python bedmap.py frames --out OUTPUT
python bedmap.py sessions --out OUTPUT
python bedmap.py agreement --out OUTPUT
python bedmap.py bedrock
```

`python bedmap.py run --help` lists every setting with its default. Use the Python of `Programs/.venv`
(`Programs\.venv\Scripts\python` on Windows, `Programs/.venv/bin/python` on macOS and Linux).

### 10.1 From Python (advanced)

Some comparisons of two dose grids are not commands but Python functions of `bedmap/compare.py`, for the user who
wants them: the engine's dose of a run (`dose.npy` of a run folder, written by `python tools/mapFiles.py full OUTPUT`)
against another dose on the same grid, for example the TPS's RTDOSE read with pydicom.

```python
import numpy as np
from bedmap import compare

E = np.load('OUTPUT/plans/P-001_Plan1__physicsTmr10/dose.npy')   # evaluated dose (Gy)
G = ...                                                          # reference dose (Gy), the same grid
spacing = (0.5, 0.5, 0.5)                                         # mm along the array axes
compare.gammaIndices(E, G, spacing, [(3, 2), (2, 1)], local=True) # gamma pass rate, mean and p95 per (%, mm)
```

- `gammaIndices`: global (and with `local=True` local) gamma above a threshold of the reference maximum, exact (no
  search lattice; Ju et al. 2008), the DICOM RT agreement's gamma.
- `gammaExact`: gamma squared at chosen reference voxels, with any dose norm per criterion.
- `distanceToAgreement`: per reference voxel the distance (mm) to the nearest point where the evaluated dose equals
  the reference dose.
- `bedmap.wgpuSearch.bisection` (GPU only): per reference voxel the smallest dose tolerance that passes at a given
  distance, by bisection (the inverse gamma); a low-level function, its arguments as in its description.

Each function's description (`help(compare.gammaExact)`) gives its arguments; `compare.searchOnGpu()` moves the exact
searches to the GPU.

## 11. When something goes wrong

| what you see | what to do |
|---|---|
| `venvCreator`: *No Python 3.11 or newer was found* | Install Python (1.1) and run it again. |
| `venvCreator`: *The packages could not be installed* | Check the internet connection; a hospital proxy may block it. Install the packages by hand on a network that allows it (`pip install -r requirements.txt`). |
| `venvCreator`: *WinError 10013* (access to a socket not permitted) | Your security program, or your network or system administrator, may not let programs started from a script (`.bat`) reach the internet. Then install the packages by hand from PowerShell or a Command Prompt in `Programs`: `py -3 -m venv .venv`, then `.venv\Scripts\python -m pip install -r BEDMAP-main\requirements.txt -r BEDROCK-main\requirements.txt`. |
| *This Python ... lacks numpy, ...* when BEDMAP starts | The Python the starter found has no packages: run `venvCreator`, or choose another Python (Settings, *Python for the starters*). |
| Linux: *no tkinter* | `sudo apt install python3-tk` (Debian, Ubuntu) or `sudo dnf install python3-tkinter` (Fedora). |
| macOS: *cannot be opened* | Right-click the file, *Open*, confirm once. |
| The window does not open on a double-click (Windows) | Run `BEDMAP.bat` from a Command Prompt to see the message. |
| *BEDROCK folder: not found* | Settings, *Browse* beside it, choose the BEDROCK folder (1.5). |
| *GPU: not available, dose on the CPU* (About) | The card needs Vulkan, Metal or Direct3D 12; update its driver. The CPU runs the same model, many times slower, and gives the GPU's doses. |
| About (and the log of every plan) names the integrated card (Intel, AMD Radeon Graphics) of a laptop that has a separate one | BEDMAP asks for the high-performance card; Windows can still give Python the power-saving one. Windows Settings, *System*, *Display*, *Graphics*: add the Python BEDMAP runs with (`.venv\Scripts\python.exe`, or the one in Settings, *Python for the starters*), choose *High performance*, start BEDMAP again. |
| A plan is not runnable (*Skull: none*) | Export the `*Skull` structure with the RTSTRUCT, or measure the skull in the TPS and archive again. |
| The data folder is on another computer | BEDMAP asks where the same data folder is here; results and tables work without it. |

The About window (top right) shows the version, whether a GPU was found, the licence and how to cite BEDMAP.
