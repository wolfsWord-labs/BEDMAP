# The scatter tail of the single-beam profiles

`tools/scatterTail.json` gives, per collimator, the shape of a single beam's dose beyond 20 mm from its axis, where
the published single-shot curves no longer fix the profile (below about 1 % of the shot's maximum they are read to a
pixel of their figures). A profile of the analytic form (`tools/fitProfile.py`) takes it there (`docs/profiles.md`):
P(r) = P(20 mm) shape(r). The shipped profiles are tables that do not use it (`docs/profiles.md`).

## What the table holds

- `fromMm` = 20: where the tail starts. `knotsMm` 20-75 mm in 1 mm steps and `shape` there (1 at 20 mm, ln shape
  linear between the knots). Beyond 75 mm: exp(-(r - 75) / `beyondMm`), the decay length of the computed dose over
  55-75 mm.
- `lambda2Mm`: the decay length of the computed dose at 20 mm (a straight line through ln P over 17-23 mm). The fit
  holds the length of the form's scatter term at this value, so value and slope meet at 20 mm.

## How it was computed

The dose in the focal plane of each collimator's beams in the 80 mm radius water sphere, from first principles:

1. The primary fluence of each source through its channel: a Co-60 cylinder (1 mm x 17 mm, self-absorption) at the
   ring's source-to-focus distance (Hur et al. 2021, Table 1), straight tungsten channels with their radii scaled to
   the published single-shot profiles, and the first Compton scatter in the source capsule and the channel walls.
2. TERMA in water along each ray, for each Co-60 line.
3. The TERMA convolved with the Co-60 energy-deposition kernel in water of that line: EGSnrc, user code EDKnrc, the
   inputs in this folder (10^7 histories per line, 48 cones x 65 spherical shells to 60 cm, ECUT 0.521 MeV, PCUT
   0.010 MeV). The convolution is done on a 0.25 mm grid within 10 mm and on a 1 mm grid over the whole sphere beyond.
4. The five rings of each collimator added, weighted by their number of sources and their focus dose, on a 1 mm grid
   to 80 mm from the beam axis. The table stops at 75 mm because of the sphere's edge.

The same calculation, done on the 0.25 mm grid, agrees with this one within 1 % up to 28 mm.

`scatterTail.json`: SHA-256 4a9457f117434b52498f0160dcf039a45644139382b763399eeec4c22905bf6b (the file as the
repository holds it, LF line ends).
