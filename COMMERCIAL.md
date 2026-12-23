# Commercial licensing

BEDMAP is released under the **GNU Affero General Public License, version 3 or
later** (AGPL; see [`LICENSE`](LICENSE)). For research, teaching, and any other use
where you can comply with the AGPL, that licence costs nothing and nothing further
is needed: use it, study it, change it, pass it on.

## When you need a different licence

The AGPL requires that if you distribute a work derived from BEDMAP, you
distribute it under the AGPL as well, with its source; and if you modify BEDMAP and
let others use it over a network (a web service, a hosted platform), you offer
them its source under the AGPL too. That is incompatible with shipping it inside a
closed-source product, or with running a modified version as a closed service.

So a separate, paid commercial licence is available if you want to:

- incorporate BEDMAP, in whole or in part, into a proprietary product,
  a treatment planning system, a dosimetry package, a clinical analytics
  platform, or anything else distributed without source;
- distribute a modified version without releasing your modifications;
- modify BEDMAP, or build it into your own program, and offer that as a
  network service without releasing its source;
- otherwise use it on terms the AGPL does not allow.

The author holds the copyright and can grant those terms. Nothing about the AGPL
release restricts that.

## What a BEDMAP licence does not include

- **BEDROCK.** BEDMAP checks its BED against BEDROCK before every run, and
  BEDROCK is a separate work with its own licence. A product that runs BEDROCK
  needs BEDROCK's terms as well; see BEDROCK's own `COMMERCIAL.md`.
- **Published data.** The single-beam profiles in `profiles/` are computed from
  published geometry and data or fitted to published measurements, which each
  file names. Those sources keep their own terms and are to be cited wherever
  their values are used.

## Getting in touch

Write to **a.sozer.md@gmail.com**. Enquiries are treated as confidential.

Please say what you intend to build, how BEDMAP would be used in it, and how it
would be distributed. Terms are agreed case by case.

Enquiries reach the copyright holder, Alperen Sözer
([ORCID 0000-0001-6475-7094](https://orcid.org/0000-0001-6475-7094)).

## What this does not cover

A licence governs copying, modification and distribution. It says nothing about
whether a given use is clinically or legally appropriate.

**BEDMAP is not a medical device.** It has not been submitted for or granted
regulatory clearance by any authority, and it is not intended for use in
diagnosing, treating, or making decisions about the care of patients. A
commercial licence does not change that, and buying one does not make the
software fit for clinical use. See [`DISCLAIMER.md`](DISCLAIMER.md).

Whoever places a product that contains BEDMAP on the market for a medical purpose is its manufacturer, and alone
responsible for its regulatory conformity (EU MDR, the Turkish Medical Device Regulation, FDA or any other). The
licensor supplies no technical documentation, clinical evaluation or quality-system evidence.
