# Contributing

Corrections and improvements are welcome, particularly anything that shows a
number here to be wrong.

## Before a change

Run the tests:

```bash
python -m unittest discover tests
```

All of them should pass before and after your change. Tests that need a GPU, BEDROCK, SimpleITK, imagecodecs or
tkinter are skipped when one is missing; set `BEDMAP_REQUIRE_ALL=1` to make them fail instead, so that nothing is
skipped by accident (the comparison with CuPy is skipped on a computer without an NVIDIA card either way). If a
change is *meant* to move a number, say which test moved and why in the pull request; do not adjust the expected
value without explaining it.

`tests/golden/cpu.npz` and `gpu.npz` hold the doses, BED and comparisons of one synthetic plan, to the last bit; each
file records where it was written (numpy version, platform and, for the GPU file, the card: written with numpy 2.4.6
on Windows, NVIDIA GeForce RTX 3060 Laptop GPU through Vulkan). On the machine that wrote a file (the same numpy,
platform and, for the GPU file, card) the numbers must match to the last bit; on any other machine, never skipped, within
1e-5 relative (CPU) or 1e-3 (GPU) of the file's (GoldenValues.OTHER_MACHINE): an unknown CPU or GPU is held to them
too. These files check that the numbers stay as they were; they are not a reference measurement. A change that moves the
numbers on purpose writes both again with `BEDMAP_WRITE_GOLDEN=1 python -m unittest tests.testBedmap.GoldenValues`.

Versions follow the numbers (README, Versions): a change that keeps every computed number to the last bit can go
into the next patch release (1.0.x); a change that moves any number, however little, belongs to the next minor
version (1.1). Say in the pull request which of the two yours is; for the second, say which numbers move and by how
much.

If you are reporting a discrepancy rather than fixing one, an issue with the
input that produced it (synthetic, not patient data) is the most useful thing
you can send.

## House style

- Match the surrounding code. Names are camelCase, including function names.
- The BED of shots spread over time is computed in one place, `bedmap/bed.py`,
  which is checked against BEDROCK before a run; extend it rather than write a
  second one.
- A single-beam profile is a JSON file in `profiles/` that names the
  publications its values come from ([`docs/profiles.md`](docs/profiles.md)).
- Every text of the window is written in English and in Turkish; both
  dictionaries in `bedmap/guiText.py` carry the same keys (a test checks it).
- A calculation that departs from its source paper needs a comment saying so and
  why, and a test in `tests/` that pins the behaviour down.

## Please do not send patient data

Not in issues, not in pull requests, not in test fixtures: no `.lgp` archives,
no DICOM files, no screenshots of a patient's images. Anything needed to
reproduce a problem can be synthesised; see [`examples/README.md`](examples/README.md).

## Copyright in contributions: contributor licence agreement (CLA)

BEDMAP is under AGPL-3.0-or-later, and the author also grants commercial
licences to those who cannot meet the AGPL's terms (see
[`COMMERCIAL.md`](COMMERCIAL.md)). Granting those licences requires holding the
rights to the whole of the code.

So by opening a pull request you agree to this contributor licence agreement
(CLA), and confirm that:

1. the contribution is your own work, and you have the right to submit it;
2. you are not submitting it under an employment or funding arrangement that
   gives someone else a claim to it, or if you are, you have their permission;
3. you license it to the author under AGPL-3.0-or-later, **and** you grant the
   author permission to license your contribution on other terms as part of
   BEDMAP, including commercially.

Point 3 is what keeps the commercial licence possible. Without it, a single
merged contribution would make BEDMAP impossible to license to anyone who needs
terms other than the AGPL. You keep the copyright in what you wrote; this is
permission, not an assignment.

If you would rather not agree to the CLA, say so in the pull request. The change can
still be useful: described in an issue, it can be reimplemented independently.

## Generative AI

If a generative AI model helped you produce a contribution, say so in the pull
request, and confirm that you have read and checked what it produced. The same
statement applies to this repository as a whole; see
[`DISCLAIMER.md`](DISCLAIMER.md).
