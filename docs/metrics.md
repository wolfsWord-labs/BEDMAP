# Output quantities

```
Column name = <quantity>[_<region>][_t<k>][_gp][_BRa9 | _BRss | _BRa9SFED | _BRssSFED]
  quantity   a catalogue key; {x} is a number written with p for the decimal point: D0p1cc, V12Gy, VBED70, D98pct
  region     where the quantity is taken (for quantities with regions):
               head     the whole head (the skull structure: the exported *Skull or the SSI head model)
               nontgt   the head outside every target
               tgt      all targets together (their union)          tgt1, tgt2 ...  each target
               oar      all organs at risk together (their union)    oar1, oar2 ...  each organ at risk
             targets and organs at risk are numbered in the order of the plan's structure list (Data tab, column
             "Structures": the roles and names set there)
  _t<k>      in a sum of sessions: the BED of treatment k alone (without it: the total)
  _gp        the TPS's own value: the same quantity from the plan's run with profile gp (the RTDOSE export read as it
             is, no engine); empty for BED and SFED and where the RTDOSE grid cuts the region
  _BRa9      (last) the dose of the column taken as a reference-point dose and turned into a BED by BEDROCK's
             bedrockApproximatedBed (Jones & Hopewell 2019, eq. A9: the plan's n shots as equal isocentres; beam-on
             time, shot count, total time = the run's treatment time, beam-on and the pauses of its pause model)
  _BRss      (last) the same by BEDROCK's bedrockSingleShot (Millar & Canney 1993, eq. 27: the whole beam-on time as
             one continuous exposure).  Both take a dose in Gy: Dmin, Dmean, Dmax, D<x>pct, D<x>cc, Rx; the
             constants (alpha/beta, repair) are the run's.  A plan of n fractions: n times the BED of the dose / n
             (beam-on time and shots are one fraction's).  Not in sums of sessions.
  _BRa9SFED, _BRssSFED   (last) the SFED of that BED: the dose that, given at once, has it (Gy)
Examples: Dmean_head, IntBED_tgt1, D0p03cc_oar2, V12Gy_nontgt, BEDmean_tgt1_t2, CIpaddick_tgt1, Gamma2pc1mm, nShots.

Each entry: key, regions (None: one value per plan), unit, en / tr labels, definition, status, source.
  status   available  written by a run (summary.json, structures.csv)
           derived    computed by the Output tab from what a run writes (the dose and BED maps, far.npz, regions.npz)
Doses in Gy, BED in Gy_ab (alpha/beta of the run), SFED (the single-fraction dose that, given at once, has the voxel's
BED) in Gy, volumes in cm3, integrals in Gy*L.  Statistics use two grids (fine where the dose is 1 Gy or more, 2 mm
below; README "Two grids").  EQD2 is left out on purpose (single-session radiosurgery).
```

| name | quantity | unit | regions | definition | status | source |
|---|---|---|---|---|---|---|
| `patient` | Patient (pseudonym) |  | - | Pseudonym of the inventory, or the StudyID of studyid.csv. | available |  |
| `plan` | Plan |  | - | Plan ID: pseudonym:key. | available |  |
| `archive` | Archive file |  | - | Name of the .lgp archive (your code and session tokens). | available |  |
| `planName` | Plan name |  | - | Name of the plan in the TPS. | available |  |
| `planStatus` | Plan status |  | - | TPS state 5: 'Exported'. State 2: 'Draft/Anonymized' (no export in the archive: a draft or an anonymised copy) with the RTPLAN in brackets: approved, not-approved or missing. A plan without an archive: 'DICOM-RT export' with its RTPLAN's approval in brackets. Always in the table (drafts must not pass for treated plans). | available |  |
| `rtplanApproval` | RTPLAN approval |  | - | ApprovalStatus of the RTPLAN export (APPROVED, UNAPPROVED, REJECTED). | available |  |
| `sessT` | Treatment t |  | - | From the name tokens or the window. | available |  |
| `sessS` | Stage s |  | - | Stage of a volume-staged treatment. | available |  |
| `sessF` | Fraction f |  | - | Number of the fraction. | available |  |
| `treatDate` | Treatment date | date | - | YYYY-MM-DD. | available |  |
| `gpVersion` | TPS version |  | - | Version of the TPS that wrote the archive. | available |  |
| `gpAlgorithm` | TPS dose algorithm |  | - | TMR classic, TMR 10 or Convolution. | available |  |
| `nTargets` | Targets |  | - | Structures with the role target. | available |  |
| `nOars` | Organs at risk |  | - | Structures with the role organ at risk. | derived |  |
| `nShots` | Shots |  | - | Number of shots (isocentres). | available |  |
| `nFractions` | Fractions |  | - | Fractions of the course (archive). With more than one, dose and BED are the totals of the course: n x one fraction, BED with full repair between fractions. | available |  |
| `collimators` | Collimators used | mm | - | E.g. 4/8/16. | available |  |
| `nMixedShots` | Shots with mixed sectors |  | - | Shots whose sectors are not all of one collimator size. | available |  |
| `nBlockedShots` | Shots with blocked sectors |  | - | Shots with at least one blocked sector. | available |  |
| `gammaAngles` | Gamma angles | deg | - | E.g. 90 or 70/90/110. | available |  |
| `beamOnMin` | Beam-on time | min | - | Sum of the shot times. | available |  |
| `treatMin` | Treatment time with pauses | min | - | Beam-on time plus the modelled pauses. | available |  |
| `doseRate` | Dose rate of the engine, 16 mm, treatment day | Gy/min | - | CDR decayed to the treatment date with the Co-60 half-life of 5.26 years (of 365.25 days), as the TPS decays it (Smith DR et al. Neurosurgery 2019;85(6):E1084-E1094, doi:10.1093/neuros/nyz229): the rate the dose engine uses. TDR16 is the same rate from the TPS's own shot times. | available |  |
| `CDR` | Calibration dose rate | Gy/min | - | The dose rate measured at calibration (16 mm, centre of the calibration phantom), on calibDate, as the archive holds it. | available |  |
| `TDR` | Treatment dose rate | Gy/min | - | The "Treatment dose rate" of the TPS's treatment report: CDR decayed to the treatment date as the TPS decays it, the 16 mm value (TDR16). | available |  |
| `TDR{x}` | Treatment dose rate, x mm collimator | Gy/min | - | CDR decayed to the treatment date as the TPS decays it (the shots' beam-on time at the calibration date against their time on the treatment date, both in the archive; without them (older archives), with the TPS's half-life of 5.26 years), times the effective output factor of the x mm collimator (archive; 16 mm: 1), as the TPS's treatment report prints it; x = 4, 8 or 16. | available |  |
| `nSect{x}` | Sectors with the x mm collimator |  | - | Open sectors set to x mm, over all shots (8 sectors a shot); x = 4, 8 or 16. | available |  |
| `nSectBlocked` | Blocked sectors |  | - | Blocked sectors over all shots. | available |  |
| `SectBlockedPct` | Blocked sectors, % of all | % | - | Blocked / (shots x 8) x 100. | available |  |
| `Sect{x}Pct` | x mm sectors, % of all | % | - | x mm sectors / (shots x 8) x 100; x = 4, 8 or 16. | available |  |
| `Sect{x}OpenPct` | x mm sectors, % of the open ones | % | - | x mm sectors / open (not blocked) sectors x 100; x = 4, 8 or 16. | available |  |
| `calibDate` | Calibration date | date | - | Calibration date of the dose rate in the archive. | available |  |
| `skullModel` | Head model |  | - | Exported *Skull or SSI model. | available |  |
| `frameSource` | Frame from |  | - | Archive registration or RTPLAN shot positions. | available |  |
| `profile` | Single-beam profile |  | - | Single-beam profile the dose was computed with. | available |  |
| `deliveryOrder` | Delivery order |  | - | Order of the shots used for the BED. | available |  |
| `pauseModel` | Pause model |  | - | Fixed interval or couch travel. | available |  |
| `alphaBeta` | alpha/beta | Gy | - | BED constant of the run. | available |  |
| `repairFastH` | Fast repair half-time | h | - | Half-time of the fast repair component. | available |  |
| `repairSlowH` | Slow repair half-time | h | - | Half-time of the slow repair component. | available |  |
| `repairFastShare` | Fast repair share |  | - | Share of the repair in the fast component, 1/(1 + partition). | available |  |
| `bedmapVersion` | BEDMAP version |  | - | Version of BEDMAP that ran the plan. | available |  |
| `profileSha` | Profile checksum |  | - | First 8 hex digits of the SHA-256 of what the engine takes from the profile file (profiles.digest). | available |  |
| `analysedDate` | Analysis date | date | - | End of the run. | available |  |
| `flags` | Flags |  | - | Warnings of the inventory and the run. | available |  |
| `BED12Gy` | BED of 12 Gy at once | Gy_ab | - | 12 + 144 / (alpha/beta). | available |  |
| `orderSensPct` | BED change with another order | % | - | Median voxel change, largest over the other orders (when they are compared, Settings). | available |  |
| `Vol` | Volume | cm3 | head, nontgt, tgt, tgtN, oar, oarN | Volume of the region (both grids). | available |  |
| `Dmin` | Minimum dose | Gy | head, nontgt, tgt, tgtN, oar, oarN | Smallest dose in the region: one voxel at its edge, so it depends on how the edge is sampled (the grid, the contour between its planes) and can differ from the planning system by a few per cent; D98pct is the stable near-minimum to compare. | available |  |
| `Dmean` | Mean dose | Gy | head, nontgt, tgt, tgtN, oar, oarN | Volume-weighted (both grids). | available |  |
| `Dmax` | Maximum dose | Gy | head, nontgt, tgt, tgtN, oar, oarN | Point maximum. | available |  |
| `D{x}pct` | Dose to x % of the volume | Gy | head, nontgt, tgt, tgtN, oar, oarN | D98pct (near minimum: stable, the one to compare in place of Dmin), D95pct, D50pct, D2pct (near maximum). | derived | ICRU91 |
| `D{x}cc` | Dose to the hottest x cm3 | Gy | head, nontgt, tgt, tgtN, oar, oarN | D0p03cc, D0p1cc, D1cc. | derived | ICRU91 |
| `V{x}Gy` | Volume with x Gy or more | cm3 | head, nontgt, tgt, tgtN, oar, oarN | V12Gy_head, V12Gy_nontgt (V12). | derived | Flickinger1997 |
| `V{x}GyPct` | Volume with x Gy or more, % of the region | % | head, nontgt, tgt, tgtN, oar, oarN | As a percentage of the region volume. | derived |  |
| `IntDose` | Integral dose | Gy*L | head, nontgt, tgt, tgtN, oar, oarN | Sum of dose x volume (both grids). | derived |  |
| `BEDmin` | Minimum BED | Gy_ab | head, nontgt, tgt, tgtN, oar, oarN | Smallest BED in the region. | available |  |
| `BEDmean` | Mean BED | Gy_ab | head, nontgt, tgt, tgtN, oar, oarN | Volume-weighted. | available | MillarCanney1993 |
| `BEDmax` | Maximum BED | Gy_ab | head, nontgt, tgt, tgtN, oar, oarN | Largest BED in the region. | available |  |
| `BED{x}pct` | BED to x % of the volume | Gy_ab | head, nontgt, tgt, tgtN, oar, oarN | BED98pct, BED2pct ... | derived |  |
| `BED{x}cc` | BED to the hottest x cm3 | Gy_ab | head, nontgt, tgt, tgtN, oar, oarN | Smallest BED received by the x cm3 with the highest BED. | derived |  |
| `VBED{x}` | Volume with BED of x or more | cm3 | head, nontgt, tgt, tgtN, oar, oarN | x in Gy_ab, e.g. VBED70. | derived |  |
| `VBED{x}Pct` | Volume with BED of x or more, % | % | head, nontgt, tgt, tgtN, oar, oarN | As a percentage of the region volume. | derived |  |
| `IntBED` | Integral BED | Gy_ab*L | head, nontgt, tgt, tgtN, oar, oarN | Sum of BED x volume (both grids). | derived |  |
| `SFEDmin` | Minimum SFED | Gy | head, nontgt, tgt, tgtN, oar, oarN | Smallest SFED in the region. | available | Park2008 |
| `SFEDmean` | Mean SFED | Gy | head, nontgt, tgt, tgtN, oar, oarN | Volume-weighted. SFED: the dose that, given at once, has the voxel's BED under the linear-quadratic model (Park 2008 use the universal survival curve above its transition dose). | available | Park2008 |
| `SFEDmax` | Maximum SFED | Gy | head, nontgt, tgt, tgtN, oar, oarN | Largest SFED in the region. | available | Park2008 |
| `SFED{x}pct` | SFED to x % of the volume | Gy | head, nontgt, tgt, tgtN, oar, oarN | Smallest SFED received by x % of the volume. | derived |  |
| `VSFED{x}` | Volume with SFED of x Gy or more | cm3 | head, nontgt, tgt, tgtN, oar, oarN | VSFED8, VSFED10, VSFED12. | derived | Park2008 |
| `VSFED{x}Pct` | Volume with SFED of x Gy or more, % | % | head, nontgt, tgt, tgtN, oar, oarN | As a percentage of the region volume. | derived |  |
| `Protraction` | BED over BED at once |  | head, nontgt, tgt, tgtN, oar, oarN | Mean BED over the mean BED of the same doses given at once (the loss to repair during the treatment); empty where part of the region is below 1 Gy. | available |  |
| `Rx` | Prescription dose | Gy | tgt, tgtN | From the archive (tgt: the lowest of the targets); of a fractionated plan the whole course, as its dose and BED; of one fraction in an archive of its own, the course Rx divided by its number of fractions. | available |  |
| `RxIso` | Prescription isodose | % | tgt, tgtN | Prescription isodose in the archive. | available |  |
| `PIV` | Prescription isodose volume | cm3 | tgt, tgtN | Volume with Rx or more, in the whole head (with several targets their prescription isodoses can merge; PIVsplit gives each target its part). | derived | ICRU91 |
| `PIV50` | Half-prescription isodose volume | cm3 | tgt, tgtN | As PIV, with Rx / 2. | derived | Paddick2006 |
| `TVPIV` | Target volume covered | cm3 | tgt, tgtN | Target volume with Rx or more. | derived |  |
| `Coverage` | Coverage |  | tgt, tgtN | TVPIV / Vol. | derived | Paddick2000 |
| `Selectivity` | Selectivity |  | tgt, tgtN | TVPIV / PIV. | derived | Paddick2000 |
| `CIpaddick` | Paddick conformity index |  | tgt, tgtN | TVPIV^2 / (Vol x PIV). | derived | Paddick2000 |
| `CIrtog` | RTOG conformity index |  | tgt, tgtN | PIV / Vol. | derived | Shaw1993 |
| `GIpaddick` | Paddick gradient index |  | tgt, tgtN | PIV50 / PIV. | derived | Paddick2006 |
| `CGI` | Conformity/gradient index |  | tgt, tgtN | Mean of the conformity score 100 x Vol / PIV and the gradient score 100 - 100 x ((Reff(PIV50) - Reff(PIV)) - 0.3 cm); Reff: radius (cm) of the sphere of that volume. | derived | Wagner2003 |
| `PIVsplit` | Prescription isodose volume, split by target | cm3 | tgt, tgtN | As PIV, in the part of the head nearer to this target than to any other; equal to PIV for one target. | derived |  |
| `PIV50split` | Half-prescription isodose volume, split by target | cm3 | tgt, tgtN | As PIV50, split as PIVsplit. | derived |  |
| `SelectivitySplit` | Selectivity, split by target |  | tgt, tgtN | TVPIV / PIVsplit. | derived |  |
| `CIpaddickSplit` | Paddick conformity index, split by target |  | tgt, tgtN | TVPIV^2 / (Vol x PIVsplit); not the Paddick index of the literature when isodoses merge. | derived |  |
| `CIrtogSplit` | RTOG conformity index, split by target |  | tgt, tgtN | PIVsplit / Vol. | derived |  |
| `GIpaddickSplit` | Paddick gradient index, split by target |  | tgt, tgtN | PIV50split / PIVsplit; not the Paddick index of the literature when isodoses merge. | derived |  |
| `CGIsplit` | Conformity/gradient index, split by target |  | tgt, tgtN | CGI with PIVsplit and PIV50split. | derived |  |
| `HIicru` | Homogeneity index (ICRU 83) |  | tgt, tgtN | (D2pct - D98pct) / D50pct. | derived | ICRU83 |
| `HIrtog` | RTOG homogeneity index |  | tgt, tgtN | Dmax / Rx. | derived | Shaw1993 |
| `QoC` | RTOG quality of coverage |  | tgt, tgtN | Dmin / Rx. | derived | Shaw1993 |
| `BEDRx` | BED of Rx at once | Gy_ab | tgt, tgtN | Rx + Rx^2 / (alpha/beta); a plan of n fractions: n (Rx/n + (Rx/n)^2 / (alpha/beta)). Empty in a sum of sessions. | derived |  |
| `BEDcoverage` | BED coverage |  | tgt, tgtN | Target share with a BED of BEDRx or more. Empty in a sum of sessions. | derived |  |
| `Gamma2pc1mm` | Gamma 2 %/1 mm pass rate | % | - | Global, reference above 10 % of its maximum. | available |  |
| `Gamma3pc1mm` | Gamma 3 %/1 mm pass rate | % | - | Global; above 10 % of the reference maximum. | available |  |
| `Band50` | Median |E - G| / G where G > 50 % | % | - | Also Band25, Band10. | available |  |
| `Band25` | Median |E - G| / G where G > 25 % | % | - | Over the voxels where G is above 25 % of its maximum. | available |  |
| `Band10` | Median |E - G| / G where G > 10 % | % | - | Over the voxels where G is above 10 % of its maximum. | available |  |
| `Dice50` | Dice of the 50 % isodose |  | - | Overlap of the 50 % isodoses of BEDMAP and the TPS. | available |  |
| `DiceShiftMm` | Dice as an equivalent shift | mm | - | Upper bound of the position difference. | available |  |
| `V50Rtdose` | Volume of the 50 % isodose (RTDOSE) | cm3 | - | Volume of the 50 % isodose of the TPS RTDOSE. | available |  |
| `BestScale` | Best single scale factor |  | - | RTDOSE / engine dose, least squares. | available |  |
| `FocusVsRtplanPct` | Focus dose rate vs RTPLAN | % | - | Median over the shots. | available |  |
| `IsoCheckMm` | RTPLAN isocentres reproduced | mm | - | Largest distance. | available |  |
| `nSessions` | Plans in the sum |  | - | Rows of a session sum. | available |  |
| `IsoCheckDice` | Isodose check: Dice |  | - | Sum of sessions: the TPS's isodose surface carried into a later session (*Plan1_TgtA_18.0Gy@50%) against our dose of that plan at the same level, carried by our registration; the worst when there are several. | derived |  |
| `IsoCheckShiftMm` | Isodose check: equivalent shift | mm | - | The same comparison as an equivalent shift; above 1 mm the registration is worth a look. | derived |  |
| `nTreatments` | Treatments in the sum |  | - | Distinct t. | available |  |
| `IntervalDays` | Days from the first to the last session | d | - | Between the treatment dates of the first and the last session. | derived |  |
| `nFollowups` | Confirmed follow-up MR |  | - | Confirmed follow-up MR registrations. | derived |  |
| `FollowupDays{x}` | Days from treatment to follow-up x | d | - | In date order; in a sum of sessions from its last session. | derived |  |

Examples: `patient`, `treatDate`, `sessT`, `nShots`, `beamOnMin`, `Vol_head`, `Dmean_head`, `IntDose_head`, `IntBED_head`, `IntBED_tgt`, `IntBED_tgt1`, `IntBED_oar`, `IntBED_oar1`, `Dmax_oar1`, `D0p03cc_oar1`, `D98pct_tgt1`, `D2pct_tgt1`, `V12Gy_head`, `V12Gy_nontgt`, `V12GyPct_head`, `VBED70_nontgt`, `VSFED10_nontgt`, `BEDmean_tgt1`, `SFEDmean_tgt1`, `Protraction_tgt1`, `Rx_tgt1`, `CIpaddick_tgt1`, `GIpaddick_tgt1`, `HIicru_tgt1`, `BEDcoverage_tgt1`, `Gamma2pc1mm`, `DiceShiftMm`, `BEDmean_tgt1_t2`, `IntBED_head_t1`, `FollowupDays1`, `Dmean_tgt1_gp`, `planStatus`, `Rx_tgt1_gp_BRa9`, `Dmax_tgt1_BRss`, `Rx_tgt1_gp_BRa9SFED`

## References

- **JonesHopewell2019**: Jones B, Hopewell JW. Modelling the influence of treatment time on the biological effectiveness of single radiosurgery treatments: derivation of "protective" dose modification factors. Br J Radiol 2019;92:20180111. doi:10.1259/bjr.20180111 (eq. A9: the _BRa9 columns)
- **ICRU91**: ICRU Report 91. Prescribing, recording, and reporting of stereotactic treatments with small photon beams. J ICRU 2014;14(2).
- **ICRU83**: ICRU Report 83. Prescribing, recording, and reporting photon-beam intensity-modulated radiation therapy (IMRT). J ICRU 2010;10(1).
- **Paddick2000**: Paddick I. A simple scoring ratio to index the conformity of radiosurgical treatment plans. J Neurosurg 2000;93 Suppl 3:219-222. PMID 11143252.
- **Paddick2006**: Paddick I, Lippitz B. A simple dose gradient measurement tool to complement the conformity index. J Neurosurg 2006;105 Suppl:194-201. doi:10.3171/sup.2006.105.7.194
- **Shaw1993**: Shaw E, Kline R, Gillin M, et al. Radiation Therapy Oncology Group: radiosurgery quality assurance guidelines. Int J Radiat Oncol Biol Phys 1993;27:1231-1239. doi:10.1016/0360-3016(93)90548-a
- **Wagner2003**: Wagner TH, Bova FJ, Friedman WA, et al. A simple and reliable index for scoring rival stereotactic radiosurgery plans. Int J Radiat Oncol Biol Phys 2003;57:1141-1149. doi:10.1016/s0360-3016(03)01563-3
- **Flickinger1997**: Flickinger JC, Kondziolka D, Pollock BE, et al. Complications from arteriovenous malformation radiosurgery: multivariate analysis and risk modeling. Int J Radiat Oncol Biol Phys 1997;38:485-490. doi:10.1016/s0360-3016(97)89481-3
- **Park2008**: Park C, Papiez L, Zhang S, Story M, Timmerman RD. Universal survival curve and single fraction equivalent dose. Int J Radiat Oncol Biol Phys 2008;70:847-852. doi:10.1016/j.ijrobp.2007.10.059
- **MillarCanney1993**: Millar WT, Canney PA. Int J Radiat Biol 1993;64:275-291. doi:10.1080/09553009314551431
