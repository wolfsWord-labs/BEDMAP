# Examples for tools/fitProfile.py

Two worked examples of fitting a single-beam profile to single-shot dose profiles, both synthetic: the engine computed
the curves from a known profile and added noise, so the fit can be checked against the answer. They show the format of
the curve files and the commands; fill a file of the same layout with your own scans (or with values of published
measurements you have the right to use) and fit it the same way. Run them from the repository folder; each writes a
profile file that can be copied to `profiles/` and chosen like the shipped ones.

A curve file is a CSV with the columns `collimator` (4, 8 or 16), `axis` (x, y or z), `series`, `posMm` and `relDose`:
the dose of a whole shot (all eight sectors on one collimator) along one axis through the focus, normalised to its
maximum. `examples/synthetic/makeCurves.py` writes such files from any profile.

## 1. A profile with the shape of measured ones

`synthetic/knownProfile.json` is an analytic profile whose parameters came from a fit of this tool to published
microDiamond scans (the sources the file names). `synthetic/syntheticShots.csv`: the three collimators along x, y and z
every 0.5 mm to +-30 mm, with 1 % Gaussian noise.

```
python tools/fitProfile.py --name syntheticFit --curvesDir examples/synthetic --curves "syntheticShots.csv|synthetic" --out build/syntheticFit.json
```

The curves are fitted to the noise (rms residual 0.009-0.011 of the maximum) and the fitted profile lies within 0.008,
0.038 and 0.020 (4, 8, 16 mm; P(r) normalised to P(0), out to 40 mm) of `synthetic/knownProfile.json`.

## 2. Fewer points, more noise

`synthetic/knownProfileB.json` has round parameters chosen for the example, fitted to no measurement.
`synthetic/syntheticShotsB.csv`: x and z only, every 1 mm to +-30 mm, with 2 % Gaussian noise, made with

```
python examples/synthetic/makeCurves.py --profile examples/synthetic/knownProfileB.json --noise 0.02 --step 1 --axes xz --out examples/synthetic/syntheticShotsB.csv
python tools/fitProfile.py --name syntheticFitB --curvesDir examples/synthetic --curves "syntheticShotsB.csv|synthetic" --out build/syntheticFitB.json
```

The rms residual is 0.018-0.025 of the maximum and the fitted profile lies within 0.039, 0.023 and 0.036 of
`synthetic/knownProfileB.json`. Its parameters differ from the known ones more than in the first example, and some end
at a limit of the fit: different parameter sets give nearly the same profile, and the fit reports them (`atBounds`).
What matters is the profile, P(r).

The fit takes seconds; it prints the parameters of each collimator, the correction if one is kept and the parameters
that ended at a limit, and writes the profile file with its fit record (see `docs/profiles.md`). Detector volumes
(`det=microDiamond`, `det=W2`) and scans in which the phantom moves with the detector (`moving`) are options of a curve
file (`"file.csv|series|moving|det=microDiamond"`).
