# Disclaimer

## BEDMAP is not a medical device

It has not been submitted for, and has not received, regulatory clearance or certification from any authority: not
the FDA, not under the EU MDR, not from the Turkish Medicines and Medical Devices Agency, not from any other body. It
carries no CE mark. It has not been through design controls, clinical validation, or a quality management system of
the kind a medical device requires.

It is a research instrument, published so that its calculations can be inspected, repeated and built upon.

## Not for clinical use

BEDMAP is not intended for, and must not be used for, diagnosing, treating, preventing or monitoring disease, nor for
making or supporting any decision about the care of an individual patient. That includes prescribing dose, selecting
a target, comparing or changing treatment plans for a specific patient, checking a plan before treatment, and judging
whether a delivered treatment was adequate.

Hospital staff are welcome to use it for scientific work (retrospective analysis, method development, teaching),
separately from clinical service.

## What it does and does not tell you

BEDMAP recomputes the dose of a Gamma Knife plan with a published dose formalism and single-beam profiles (computed
from the sources and collimators, or fitted to published measurements), and from it a biologically effective dose with a published radiobiological equation. Its dose
is not the TPS's and is not a measurement; where the two differ, neither is shown to be right by the difference
alone. A biologically effective dose is a model output, and every value inherits every assumption of the model behind
it, including the constants you choose and the assumption that the model applies to the tissue at all.

## Responsibility

Responsibility for any use of this software, and for anything done on the basis of its output, rests entirely with
the user. BEDMAP is not for clinical use: its results must not be used in any decision about the care of a patient.

## How this was made

Generative AI (Claude Opus 5.5 and Claude Fable 5.1) assisted in writing and checking this software. The code and its
outputs were reviewed by hand; the dose engine was checked against the TPS's exported doses on a public collection
(VS-SEG, TCIA), and the BED against BEDROCK every time it runs.

## Trademarks

Leksell, Leksell Gamma Knife, Gamma Knife, Leksell GammaPlan, Perfexion, Icon and Esprit are trademarks of Elekta AB. BEDMAP is not affiliated with or endorsed by Elekta.

## Warranty

BEDMAP is distributed WITHOUT ANY WARRANTY, without even the implied warranty of merchantability or fitness for a
particular purpose. See sections 15 and 16 of [`LICENSE`](LICENSE) for the full terms.
