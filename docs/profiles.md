# Single-beam profiles

The dose engine needs, for each collimator (4, 8 and 16 mm), the relative dose P(r) of one beam at distance r from its
axis, measured in the focal plane, with P(0) = 1. Everything else (source directions, output factors, inverse square,
attenuation) comes from the machine and the formalism. Each ring and collimator has the three values of the TPS's
beam model (Hur et al. 2021, Table 1): the scaling distance (384-443 mm, `geometry.RING_DISTANCE`) places the source and
carries the distance from the beam axis to the focal plane, the virtual source distance (405-545 mm,
`geometry.VIRTUAL_DISTANCE`) gives the inverse square (Hur et al. 2021, eq. 4; Therriault-Proulx et al. 2019, eq. 1), and
the beam's attenuation coefficient mu_i (`geometry.BEAM_MU`) acts on the point's distance from the focus along the beam
axis, with mu0 = 0.00633 /mm on the depth along the ray (Chagas Saraiva et al. 2020, eq. 8). The profile is the one part
that is fitted, and the part where published measurements disagree most. BEDMAP therefore keeps it in interchangeable
files.

## The shipped profiles

| Profile | From | Use |
|---|---|---|
| `physicsTmr10` | each beam computed from the Co-60 sources, the collimator and an EGSnrc (EDKnrc) water kernel in the 80 mm water sphere, on the TPS's beam model; with a depth table and the build-up below the skin | the default |
| `pksTmr10` | not a profile: PKS, every beam of every shot convolved on the head (water inside the head), from the beam tables in `bedmap/data/pks` | the most physical dose; runs on any GPU (CuPy on NVIDIA, else WebGPU), slowly on the CPU |
| `microDiamondDerived` | PTW microDiamond profiles, Rudek 2022 and Maraghechi 2021 (detector volume modelled); the shot output factors Maraghechi 2021 measured with it (4 and 8 mm); with the build-up below the skin | sensitivity case; a detector's measured profiles |
| `filmDerived` | EBT3 film profiles, Rudek 2022 and Maraghechi 2021; the shot output factors Maraghechi 2021 measured with film (4 and 8 mm); with the build-up below the skin | sensitivity case; film reads high at low dose |
| `physicsTps` | the tables of `physicsTmr10` (no size table, no build-up) in the form the TPS's exported doses behave (below) | the profile of the comparison with the TPS (gamma) and of the DICOM RT agreement (in the code `TPS_CHECK_PROFILE`); not a physical dose |

`physicsTmr10` carries a depth table C(r, s): s is the distance from the focus along the beam (away from the source
positive), and P(r, s) = P(r) C(r, s) with C(r, 0) = C(0, s) = 1. The off-axis dose of a beam, mostly phantom scatter,
grows downstream and falls upstream, which a focal-plane profile carried along the beam with the attenuation alone does
not do. The axis keeps the TMR formalism. The table covers r up to 140 mm and s from -60 to +140 mm (the engine holds
its edge values beyond): within 68 mm of the focus it comes from the beams in the 80 mm sphere; beyond 74 mm, where a
head goes on past that sphere, from the same beams in a 160 mm sphere, joined to the first (their ratio at the nearest
point inside, spread over the 6 mm between); at the beam's edge the 80 mm sphere's value is held instead. Upstream of
-60 mm a point lies near the head's entry surface, which no single table knows; there the edge row is held.

Head size. The tables are those of the 80 mm sphere about the focus, the calibration phantom. A larger head, or a focus
nearer one side of the head, puts more water about a point and so more scatter into it. `physicsTmr10`,
`microDiamondDerived` and `filmDerived` (the last two use the depth table of the first) therefore carry a size table:
from the same beams in spheres of 80, 95, 110, 130 and 160 mm about the focus, F_R(r, s) = ln(Q_R(r, s) / Q_R(0, 0)) -
ln(Q_80(r, s) / Q_80(0, 0)), Q the dose over the inverse square and the attenuation in that sphere. Each point is given
R, the radius of the sphere about the shot's focus in which it would have the same mean distance to the surface (over
26 directions) as in this head (`dose.sizeRadius`), and its dose is multiplied by exp F, linear in R between the two
tabulated radii; R is held within 80-160 mm, so a head smaller than the 80 mm sphere gets no change. The focus and the
80 mm sphere keep their dose. On whole shots in spheres of 95-130 mm
(none of which made the table) the ray engine then agrees with PKS within 1.5 % beyond 40 mm from the focus, where it
was up to 11 % below it.

Near the surface. The water kernel comes from infinite water, so a convolution in a finite body counts the scatter of
photons whose path ran through water beyond the surface. PKS removes it per shot (`bedmap/pksBoundary.py`): a Monte
Carlo of photon chains started on the shot's TERMA (Klein-Nishina Compton interactions, photoelectric absorption and
Rayleigh scattering, with the cross-sections of water from Geant4) tallies the energy deposited after a path left the
head, and that dose is subtracted. The change depends on where the head's surface lies around each point, so it
belongs to an engine that sees the head: the profiles' tables, made once in the 80 mm sphere, do not carry it (they
would carry that sphere's surface to every head). The model alone was checked on Geant4's point kernel (one Compton interaction at the centre of a 195 mm
water sphere, against the same in 600 mm, which agrees with EDKnrc within 0.3 %): it gives the sphere's change of the
kernel within 0.4 % of the kernel in every shell to the surface.

At the skin. The same assumption of water beyond the surface moves dose outwards within the first millimetres: too much
in the outer 0.25 mm, too little below it. PKS multiplies its dose there by a factor of the depth under the surface
(`SKIN_FACTOR` in `bedmap/pks.py`, 0.25 mm steps, 1 from 3 mm on): Geant4 with the same sources and collimators over
PKS in the 80 mm water sphere, a centred shot of 4, 8 and 16 mm (alike within the Monte Carlo's noise), averaged and
smoothed. Against Geant4 elsewhere (a 16 mm shot 40 mm off the sphere's centre, whose beams meet the skin obliquely,
and the head of VS-SEG-034 (TCIA) with its own shots) PKS is then within 3 % from 0.5 mm deep and within 5 % above it; without the
factor it was 10 % high in the outer 0.25 mm and 3-6 % low from 0.5 to 3 mm.

The collimators' electrons. The phase space at the collimators' exit carries electrons and positrons (~0.15 % of its
energy, ~0.6 MeV) besides the photons; they cross the air to the skin and give dose in its outer millimetres (in
Geant4 about 13 % of the photons' dose in the outer 0.5 mm, 6 % at 0.5-1 mm, 3-4 % at 1-3 mm). PKS's beams are
photons, so it multiplies its dose by a second factor of the depth (`ELECTRON_FACTOR`, 1 from 4 mm on): Geant4 with
the electrons over PKS for the oblique 16 mm sphere shot. On the head of VS-SEG-034 (TCIA) PKS is then within 3 % of
Geant4 at every depth. `pks.SKIN` and `pks.ELECTRONS` turn either off.

The skin of the ray profiles. With the build-up (physicsTmr10, microDiamondDerived, filmDerived) every beam is first taken through Rogers & Bielajew's
curve along its own ray, which holds for a beam meeting the skin square (Geant4 in the sphere, centred 4 and 16 mm
shots: within 2 % from 0.5 mm deep). A head's skin meets most beams at an angle, and the electrons above add to it:
the dose is then multiplied by a table of the depth under the surface (`SKIN_TABLE` in `bedmap/dose.py`, 1 from 3.5 mm
on), Geant4 with the electrons over physicsTmr10 for the oblique sphere shot. On the head of VS-SEG-034 (TCIA)
physicsTmr10 is then within 1 % of Geant4 from 0.5 mm deep and 8-12 % low in the outer 0.5 mm (whose obliquity the sphere does not reach);
without the table it was 4-21 % low in the outer 2 mm. The measured profiles take the same curve and table: the
build-up is a matter of the depth, not of the profile across the beam. physicsTps has neither (the exported doses
show none).

The beams' own spectrum. A line's TERMA includes photons scattered in the source capsule and the collimator (9-11 % of
it below the line), which give less energy to the first interaction's electrons and more scatter than the line. PKS's
kernels are therefore polyenergetic: per collimator and line, the EDKnrc kernels of 0.25, 0.475, 0.70, 0.875 and
1.025 MeV and of the line(s) (the same EDKnrc input and grid as the line kernels) weighted by the TERMA shares of the
collimator's photons at those energies, from its beams' phase spaces. Against the line's own kernel this gives
0.987-0.990 of the energy within 10 mm and 1.015-1.021 of it at 10-170 mm (most for 16 mm, least for 8 mm); the photon
transport of the surface model, run on the same spectra, gives the same (0.988, 1.017-1.019).

For a 16 mm beam in water spheres of 80 and 160 mm radius, PKS's dose in the focal plane from 13 mm off axis to the
surface agrees with Geant4 within 1.6 % (80 mm) and 0.4 % (160 mm; 1.9 % in the outer 20 mm); without the two changes it
was up to 15 % above Geant4 in the outer 10 mm. At the focus the surface change is below 0.02 %. Relative to the focus of
the 80 mm sphere (the calibration), PKS gives the focus of the 160 mm sphere, 160 mm deep, 0.9 % less dose than Geant4.

The TPS-imitation form (`physicsTps`, `bedmap/tps.py`). The TPS computes a target's dose on a calculation cube of
31 x 31 x 31 nodes (the per-shot doses of Millar et al. 2015 and Hopewell et al. 2013 were exported on such a cube),
a cube for each target. `physicsTps` takes the cubes from the plan's archive when it has them (each target's centre
and side, the target's `width`, in the .lgp); else from the plan's RTDOSE when the dose is computed on its grid; else
a cube 15 mm beyond the outermost isocentres (an assumption). Inside the cubes it uses the full tables; outside them
the focal-plane profile alone (P(r): no change along the beam, no depth table); at every voxel, as an RTDOSE exported
on the fine grid shows it (no pattern of nodes inside the cubes, no coarser grid outside). It then differs from
`physicsTmr10` only outside the cubes and in the size table, which it never has.
Run together with `physicsTmr10`, on the GPU or the CPU, `physicsTps` takes its doses from the same pass over the beams: each point's geometry once, the tables of `physicsTmr10` without the size table inside the cubes and P(r) alone outside (the results stay apart, and are the same to the last bit as `physicsTps` run alone).

An RTDOSE exported coarsely, as those of the VS-SEG plans (TCIA). `physicsTps` reads the form from the plan's RTDOSE:
outside the cubes a coarse grid filled back linearly bends only at its nodes, so the second difference along an axis
repeats with the node spacing (`tps.exportedCoarsely`); without an RTDOSE grid it
takes the fine form. `--coarseExport` or `--fineExport` sets the form. Inside the cube the planning system
fills the dose trilinearly from the cube's nodes, so a larger cube has a coarser node spacing (its side / 30): on these
plans the RTDOSE's kinks inside the cube repeat with the period this spacing gives, and the one plan with two targets
has a second cube about its second target. Outside the cubes the dose is linear between the nodes of a coarser grid
every 3 mm along each of the grid's three axes. `physicsTps` then computes where the planning system computes: the
full tables at the cubes' nodes, filled in trilinearly, and P(r)
alone at the voxels the coarse grid reads, filled back linearly (zero beyond the head, a node counting as inside up to
0.75 mm beyond the exported surface, as the VS-SEG exports show on every side); the coarse nodes' phase comes
from the RTDOSE (else 0). A cube's nodes are measured in the RTDOSE (`tps.measureLattice`): the cube's side is a
multiple of 3 mm, so the spacing a multiple of 0.1 mm; each candidate lattice samples the cube's own dose at its nodes
and fills it back, and the lattice whose second differences best match the RTDOSE's on the voxels between 20 and 70 %
of the maximum is taken (the dose itself differs smoothly, the fill's kinks do not). The spacing and the nodes' offset
along each axis come from the RTDOSE in this way; voxels of the cube beyond its 31 nodes keep the cube's own dose.

Limitation: the outer layer under the skull surface. In the outer few millimetres the planning system's exported dose
does not follow `physicsTps` everywhere: besides the coarse grid above, it can fall further in the outer ~2 mm, for a
reason not identified here. The layer is set by the distance to the head's surface, not to a target; a target that is
not at the surface, and the dose about it, lie outside it. The VS-SEG exports are all coarse: they do not test the fine
form.

Each profile file lists the publications its values were derived from.

## Adding a profile

Put a file in `profiles/`, or in a folder named in the environment variable `BEDMAP_PROFILES`. It appears in the
window's profile list and in `python bedmap.py profiles`, and is chosen with `--profile name`. Three kinds of file
work:

**The function** (`name.json` with `"form": "tail3d"`; `examples/synthetic/knownProfile.json`): per collimator its `parameters`, and
optionally a `correction` and a `scatterTail`:

    F(r) = [(1 - a1 - a2) erfc((r - mu)/sigma)/2 + a1 exp(-max(r - mu, 0)/lambda1) + a2 exp(-max(r - mu, 0)/lambda2)]
           x (1 - beta min(r/mu, 1)^2), divided by its value at r = 0
    P(r) = F(r) c(r) up to R,   P(R) shape(r) beyond R,   0 beyond rangeMm (120 mm)

mu is the radius of the aperture projected to the focal plane, sigma the width of its edge, a1 and lambda1 a short
shoulder just outside the edge, a2 and lambda2 the tail of phantom scatter and leakage, beta a shallow dome inside the
aperture (a Monte Carlo 16 mm shot profile shows a slight drop near the centre, Pipek et al. 2014, a shape that a
single-beam profile flat inside the aperture does not reproduce; the sign of beta comes from the curves fitted).
c(r) is the smooth correction of the tail (`{"cInf", "ellMm"}`, below; 1 without one). Beyond R the profile
is the scatter tail of the beam in water (`{"fromMm": R, "knotsMm", "shape", "beyondMm"}`, below; none without one):
shape(r) is tabulated from R (1 there, ln shape linear between the knots) and falls as exp(-(r - last knot) / beyondMm)
after the last knot. The engine evaluates the function through one fine table (0.005 mm steps to 20 mm, 0.05 mm beyond,
to 200 mm; within 2e-6 of it), the same on the CPU and the GPU.

```json
{
  "name": "myProfile",
  "title": "My film measurements, 2026",
  "description": "What the profile was fitted to and how.",
  "sources": ["Author A et al. Journal 2026"],
  "form": "tail3d",
  "parameters": {"4": {"mu": 2.2, "sigma": 0.8, "a1": 0.1, "lambda1": 1.5, "a2": 0.01, "lambda2": 13.97, "beta": 0.0},
                 "8": {...}, "16": {...}},
  "correction": {"4": null, "8": null, "16": null},
  "scatterTail": {"4": {"fromMm": 20.0, "knotsMm": [20, 21, ...], "shape": [1.0, 0.932, ...], "beyondMm": 74.05},
                  "8": {...}, "16": {...}}
}
```

**A table** (`name.json` with `"table": {"knotsMm": [0, 0.5, ...], "4": [1.0, 0.99, ...], "8": [...], "16": [...]}`
instead): P(r) on radial knots in mm, interpolated linearly, zero beyond the last knot. Knots up to at least 60 mm are
needed for the low-dose tail, and knots finer than the steepest part of the edge (0.5 mm interpolates the edge of a
4 mm beam to about 1 % of P(0)). When a file has both a table and parameters, the table is used.

The shipped profiles are tables and keep their large tables in a binary file beside the JSON (`name.arrays.npz`,
named by the JSON's `"arrays"`; each table in the JSON as `"@arrays:<key>"`). BEDMAP reads them back as the lists they
were, so the numbers and the checksum (`profileSha`) are the same as with the tables in the JSON.

**A Python module** (`name.py`) with `NAME`, `TITLE`, `DESCRIPTION`, `SOURCES` and a function `value(collimator, r)`
returning P(r) for a NumPy array r. On the GPU the engine samples it on the fine knots of the function once per run. A
module is Python code that BEDMAP runs when it lists the profiles: keep only modules you trust in these folders.

## Fitting your own measurements

`tools/fitProfile.py` fits the analytic form to composite profiles of single shots (all eight sectors on one
collimator) measured in an 80 mm radius sphere: a CSV with the columns `collimator, axis, series, posMm, relDose`, then

```
python tools/fitProfile.py --name myProfile --curvesDir MY_FOLDER --curves "mydata.csv|film" --out profiles/myProfile.json
```

Where the form cannot follow the tail of the curves, it is multiplied outside the aperture by a smooth correction:
c(r) = 1 for r up to the aperture radius mu, cInf + (1 - cInf) exp(-(r - mu) / ell) beyond, with ell at least 5 mm.
The correction is kept only when it predicts the curves left out of its fit better
than the form alone by 1 % of the error or more (leave-one-curve-out cross-validation); on curves made from a known
profile with 1 % noise it is not kept. In the fit the profile enters on 0.05 mm knots (linear interpolation: the shot
doses it compares with the curves lie within 0.1 % of their maximum of those of the function); the file holds the
function itself.

Beyond 20 mm from the beam axis the published curves stop fixing the profile: there a shot's dose is below about 1 %
of its maximum, which the figures give to a pixel (0.2-0.5 % of the maximum). From R = 20 mm a profile of the
analytic form (the output of `tools/fitProfile.py`) therefore follows the scatter tail of the beam in water,
`tools/scatterTail.json` (how it was computed, with the EGSnrc inputs:
[`tools/scatterTail/`](../tools/scatterTail/README.md)): the dose of each collimator's beams in the
80 mm water sphere computed from the sources, the tungsten channels and a Co-60 energy-deposition kernel in water
(EGSnrc, EDKnrc), with scatter in the source capsule and the channel walls, out to 75 mm from the beam axis (beyond, the
sphere's edge; there the tail falls with the decay length of its last 20 mm). The tail is the profile's own value at
20 mm times that shape, so its level comes from the curves and its shape from the scatter calculation. The length
lambda2 of the form's scatter term is held at the decay length of the same calculation at 20 mm (13.97, 13.31 and
11.87 mm for 4, 8 and 16 mm), so value and slope meet there; `--lambda2` holds other values. The fit takes the tail
into the shot doses it compares with the curves.

The single-beam tail matters where BEDMAP is used only far from the shots: at a point d mm from the focus every beam
passes within d mm of the point, so the tail beyond 20 mm cannot change a shot's dose within 20 mm of its focus, and at
20 mm from the focus half of the dose of a 4 mm shot comes from beams passing within 3.5 mm.

The shipped profiles are tables and do not use this tail: `physicsTmr10` (and `physicsTps`, `pksTmr10`) are computed
from the sources and the collimator channels to their own range; `microDiamondDerived` and `filmDerived` take the
fitted form out to where it falls to 1 % of its axis value and the single-beam profile of `physicsTmr10` beyond, scaled
to meet it there, its slope joined to the form's over the next millimetres (the ratio to `physicsTmr10` is constant from
about 20-28 mm on, out to the tables' 120 mm); the profiles' descriptions give the radii, and the two files keep the
record of their fit (`fitRecord`). The fit itself put the scatter tail above beyond 20 mm; the tables do not. The tables are open; the programs that computed them (the source and collimator-channel model with the
EDKnrc kernel, PKS's beam tables and kernels, the Geant4 set-ups of the skin and collimator-electron tables) are not
in this repository. Channel lengths and positions were taken from published drawings (Schlesinger 2009; Best 2012;
Kim 2019; Pappas 2016); the drawings are not reproduced here.

A file written by `tools/fitProfile.py` keeps, per collimator, the fit record: every curve with its scale, shift and rms residual (also with the
correction), the reach of the data, the correction and its cross-validation, and `atBounds`, the parameters that ended
at a limit of the fit (the form, or its correction, could not follow the curves further in that direction). A shot
profile measures the single-beam profile weakly beyond 15-20 mm: at 20 mm from the focus half of the dose of a 4 mm shot
comes from beams passing within 3.5 mm of the point, so quite different single-beam tails fit the curves equally well;
beyond 20 mm the tail of such a profile is the scatter tail above.

Detector volumes (`det=microDiamond`, `det=W2`) and scans in which the phantom moves with the detector (`moving`) are
modelled. [`examples/`](../examples/README.md) has two worked examples: synthetic curves made from known profiles,
with the layout of a curve file to fill with your own scans.

Every run records the profile it used and the first 8 hex digits of the SHA-256 of the numbers the engine takes from
it (form, parameters, correction, scatter tail, range, table, shot output factors, engine, build-up and TPS form; not the
table of the PKS engine, which does not read it; for a module the file) in its summary, so a result can be
traced to the exact profile; a
description or a fit record added to the file leaves this checksum unchanged.
