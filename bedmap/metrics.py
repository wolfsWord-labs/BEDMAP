# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""The catalogue of the quantities a user can put in an output table (the Output tab): one row per plan (or session
sum), one column per quantity, chosen by name.  The names are valid SPSS variable names as they stand (a letter first,
then letters, digits and underscores, at most 64 characters, no reserved word), so a table goes into SPSS, R or a
spreadsheet without renaming.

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
"""
import re

REFERENCES = {
    'JonesHopewell2019': 'Jones B, Hopewell JW. Modelling the influence of treatment time on the biological effectiveness '
                         'of single radiosurgery treatments: derivation of "protective" dose modification factors. '
                         'Br J Radiol 2019;92:20180111. doi:10.1259/bjr.20180111 (eq. A9: the _BRa9 columns)',
    'ICRU91':'ICRU Report 91. Prescribing, recording, and reporting of stereotactic treatments with small photon beams. '
              'J ICRU 2014;14(2).',
    'ICRU83': 'ICRU Report 83. Prescribing, recording, and reporting photon-beam intensity-modulated radiation therapy (IMRT). '
              'J ICRU 2010;10(1).',
    'Paddick2000': 'Paddick I. A simple scoring ratio to index the conformity of radiosurgical treatment plans. '
                   'J Neurosurg 2000;93 Suppl 3:219-222. PMID 11143252.',
    'Paddick2006': 'Paddick I, Lippitz B. A simple dose gradient measurement tool to complement the conformity index. '
                   'J Neurosurg 2006;105 Suppl:194-201. doi:10.3171/sup.2006.105.7.194',
    'Shaw1993': 'Shaw E, Kline R, Gillin M, et al. Radiation Therapy Oncology Group: radiosurgery quality assurance '
                'guidelines. Int J Radiat Oncol Biol Phys 1993;27:1231-1239. doi:10.1016/0360-3016(93)90548-a',
    'Wagner2003': 'Wagner TH, Bova FJ, Friedman WA, et al. A simple and reliable index for scoring rival stereotactic '
                  'radiosurgery plans. Int J Radiat Oncol Biol Phys 2003;57:1141-1149. doi:10.1016/s0360-3016(03)01563-3',
    'Flickinger1997': 'Flickinger JC, Kondziolka D, Pollock BE, et al. Complications from arteriovenous malformation '
                      'radiosurgery: multivariate analysis and risk modeling. Int J Radiat Oncol Biol Phys 1997;38:485-490. '
                      'doi:10.1016/s0360-3016(97)89481-3',
    'Park2008': 'Park C, Papiez L, Zhang S, Story M, Timmerman RD. Universal survival curve and single fraction equivalent '
                'dose. Int J Radiat Oncol Biol Phys 2008;70:847-852. doi:10.1016/j.ijrobp.2007.10.059',
    'MillarCanney1993': 'Millar WT, Canney PA. Int J Radiat Biol 1993;64:275-291. doi:10.1080/09553009314551431',
}

ALL = ('head', 'nontgt', 'tgt', 'tgtN', 'oar', 'oarN')      # tgtN, oarN: tgt1, tgt2 ... / oar1, oar2 ...
TARGETS = ('tgt', 'tgtN')
RESERVED = {'ALL', 'AND', 'BY', 'EQ', 'GE', 'GT', 'LE', 'LT', 'NE', 'NOT', 'OR', 'TO', 'WITH'}


def q(key, regions, unit, en, tr, definition, status='available', source=''):
    return dict(key=key, regions=regions, unit=unit, en=en, tr=tr, definition=definition, status=status, source=source)


CATALOG = [
    # ------------------------------------------------------------------------------------------------ plan: who, what
    q('patient', None, '', 'Patient (pseudonym)', 'Hasta (takma ad)', 'Pseudonym of the inventory, or the StudyID of studyid.csv.'),
    q('plan', None, '', 'Plan', 'Plan', 'Plan ID: pseudonym:key.'),
    q('archive', None, '', 'Archive file', 'Arşiv dosyası', 'Name of the .lgp archive (your code and session tokens).'),
    q('planName', None, '', 'Plan name', 'Plan adı', 'Name of the plan in the TPS.'),
    q('planStatus', None, '', 'Plan status', 'Plan durumu',
      "TPS state 5: 'Exported'. State 2: 'Draft/Anonymized' (no export in the archive: a draft or an anonymised "
      "copy) with the RTPLAN in brackets: approved, not-approved or missing. A plan without an archive: 'DICOM-RT export' "
      "with its RTPLAN's approval in brackets. Always in the table (drafts must not pass for treated plans)."),
    q('rtplanApproval', None, '', 'RTPLAN approval', 'RTPLAN onayı', 'ApprovalStatus of the RTPLAN export (APPROVED, UNAPPROVED, REJECTED).'),
    q('sessT', None, '', 'Treatment t', 'Tedavi t', 'From the name tokens or the window.'),
    q('sessS', None, '', 'Stage s', 'Aşama s', 'Stage of a volume-staged treatment.'),
    q('sessF', None, '', 'Fraction f', 'Fraksiyon f', 'Number of the fraction.'),
    q('treatDate', None, 'date', 'Treatment date', 'Tedavi tarihi', 'YYYY-MM-DD.'),
    q('gpVersion', None, '', 'TPS version', 'TPS sürümü', 'Version of the TPS that wrote the archive.'),
    q('gpAlgorithm', None, '', 'TPS dose algorithm', 'TPS doz algoritması', 'TMR classic, TMR 10 or Convolution.'),
    q('nTargets', None, '', 'Targets', 'Hedef sayısı', 'Structures with the role target.'),
    q('nOars', None, '', 'Organs at risk', 'Risk organı sayısı', 'Structures with the role organ at risk.', 'derived'),
    q('nShots', None, '', 'Shots', 'Atış sayısı', 'Number of shots (isocentres).'),
    q('nFractions', None, '', 'Fractions', 'Fraksiyon sayısı',
      'Fractions of the course (archive). With more than one, dose and BED are the totals of the course: n x one fraction, '
      'BED with full repair between fractions.'),
    q('collimators', None, 'mm', 'Collimators used', 'Kullanılan kolimatörler', 'E.g. 4/8/16.'),
    q('nMixedShots', None, '', 'Shots with mixed sectors', 'Karışık sektörlü atış', 'Shots whose sectors are not all of one collimator size.'),
    q('nBlockedShots', None, '', 'Shots with blocked sectors', 'Bloklu sektörlü atış', 'Shots with at least one blocked sector.'),
    q('gammaAngles', None, 'deg', 'Gamma angles', 'Gamma açıları', 'E.g. 90 or 70/90/110.'),
    q('beamOnMin', None, 'min', 'Beam-on time', 'Işınlama süresi', 'Sum of the shot times.'),
    q('treatMin', None, 'min', 'Treatment time with pauses', 'Boşluklarla tedavi süresi', 'Beam-on time plus the modelled pauses.'),
    q('doseRate', None, 'Gy/min', 'Dose rate of the engine, 16 mm, treatment day', 'Motorun doz hızı, 16 mm, tedavi günü',
      'CDR decayed to the treatment date with the Co-60 half-life of 5.26 years (of 365.25 days), as the TPS decays it '
      '(Smith DR et al. Neurosurgery 2019;85(6):E1084-E1094, doi:10.1093/neuros/nyz229): '
      "the rate the dose engine uses. TDR16 is the same rate from the TPS's own shot times."),
    q('CDR', None, 'Gy/min', 'Calibration dose rate', 'Kalibrasyon doz hızı',
      'The dose rate measured at calibration (16 mm, centre of the calibration phantom), on calibDate, as the archive '
      'holds it.'),
    q('TDR', None, 'Gy/min', 'Treatment dose rate', 'Tedavi doz hızı',
      "The \"Treatment dose rate\" of the TPS's treatment report: CDR decayed to the treatment date as the TPS decays it, "
      "the 16 mm value (TDR16)."),
    q('TDR{x}', None, 'Gy/min', 'Treatment dose rate, x mm collimator', 'Tedavi doz hızı, x mm kolimatör',
      "CDR decayed to the treatment date as the TPS decays it (the shots' beam-on time at the calibration date against "
      "their time on the treatment date, both in the archive; without them (older archives), with the TPS's half-life of 5.26 "
      "years), times the effective output "
      "factor of the x mm collimator (archive; 16 mm: 1), as the TPS's treatment report prints it; x = 4, 8 or 16."),
    q('nSect{x}', None, '', 'Sectors with the x mm collimator', 'x mm kolimatörlü sektör sayısı',
      'Open sectors set to x mm, over all shots (8 sectors a shot); x = 4, 8 or 16.'),
    q('nSectBlocked', None, '', 'Blocked sectors', 'Bloklu sektör sayısı', 'Blocked sectors over all shots.'),
    q('SectBlockedPct', None, '%', 'Blocked sectors, % of all', 'Bloklu sektör oranı (%)', 'Blocked / (shots x 8) x 100.'),
    q('Sect{x}Pct', None, '%', 'x mm sectors, % of all', 'x mm sektör oranı (%, tümü)', 'x mm sectors / (shots x 8) x 100; x = 4, 8 or 16.'),
    q('Sect{x}OpenPct', None, '%', 'x mm sectors, % of the open ones', 'x mm sektör oranı (%, açıklar)',
      'x mm sectors / open (not blocked) sectors x 100; x = 4, 8 or 16.'),
    q('calibDate', None, 'date', 'Calibration date', 'Kalibrasyon tarihi', 'Calibration date of the dose rate in the archive.'),
    q('skullModel', None, '', 'Head model', 'Kafa modeli', 'Exported *Skull or SSI model.'),
    q('frameSource', None, '', 'Frame from', 'Çerçeve kaynağı', 'Archive registration or RTPLAN shot positions.'),
    q('profile', None, '', 'Single-beam profile', 'Tek ışın profili', 'Single-beam profile the dose was computed with.'),
    q('deliveryOrder', None, '', 'Delivery order', 'Uygulama sırası', 'Order of the shots used for the BED.'),
    q('pauseModel', None, '', 'Pause model', 'Boşluk modeli', 'Fixed interval or couch travel.'),
    q('alphaBeta', None, 'Gy', 'alpha/beta', 'alfa/beta', 'BED constant of the run.'),
    q('repairFastH', None, 'h', 'Fast repair half-time', 'Hızlı onarım yarı ömrü', 'Half-time of the fast repair component.'),
    q('repairSlowH', None, 'h', 'Slow repair half-time', 'Yavaş onarım yarı ömrü', 'Half-time of the slow repair component.'),
    q('repairFastShare', None, '', 'Fast repair share', 'Hızlı onarım payı', 'Share of the repair in the fast component, 1/(1 + partition).'),
    q('bedmapVersion', None, '', 'BEDMAP version', 'BEDMAP sürümü', 'Version of BEDMAP that ran the plan.'),
    q('profileSha', None, '', 'Profile checksum', 'Profil sağlama toplamı',
      'First 8 hex digits of the SHA-256 of what the engine takes from the profile file (profiles.digest).'),
    q('analysedDate', None, 'date', 'Analysis date', 'Analiz tarihi', 'End of the run.'),
    q('flags', None, '', 'Flags', 'Uyarılar', 'Warnings of the inventory and the run.'),
    q('BED12Gy', None, 'Gy_ab', 'BED of 12 Gy at once', '12 Gy' + "'" + 'in anlık BED' + "'" + 'i', '12 + 144 / (alpha/beta).'),
    q('orderSensPct', None, '%', 'BED change with another order', 'Başka sırayla BED değişimi', 'Median voxel change, largest over the other orders (when they are compared, Settings).'),

    # ------------------------------------------------------------------- regions: volume, dose, BED, SFED, integrals
    q('Vol', ALL, 'cm3', 'Volume', 'Hacim', 'Volume of the region (both grids).'),
    q('Dmin', ALL, 'Gy', 'Minimum dose', 'Minimum doz', 'Smallest dose in the region: one voxel at its edge, so it depends on how '
      'the edge is sampled (the grid, the contour between its planes) and can differ from the planning system by a few per cent; '
      'D98pct is the stable near-minimum to compare.'),
    q('Dmean', ALL, 'Gy', 'Mean dose', 'Ortalama doz', 'Volume-weighted (both grids).'),
    q('Dmax', ALL, 'Gy', 'Maximum dose', 'Maksimum doz', 'Point maximum.'),
    q('D{x}pct', ALL, 'Gy', 'Dose to x % of the volume', 'Hacmin %x' + "'" + 'ine doz', 'D98pct (near minimum: stable, the one to compare in place of Dmin), D95pct, D50pct, D2pct (near maximum).',
      'derived', 'ICRU91'),
    q('D{x}cc', ALL, 'Gy', 'Dose to the hottest x cm3', 'En sıcak x cm3' + "'" + 'e doz', 'D0p03cc, D0p1cc, D1cc.', 'derived', 'ICRU91'),
    q('V{x}Gy', ALL, 'cm3', 'Volume with x Gy or more', 'x Gy veya fazlasını alan hacim', 'V12Gy_head, V12Gy_nontgt (V12).', 'derived',
      'Flickinger1997'),
    q('V{x}GyPct', ALL, '%', 'Volume with x Gy or more, % of the region', 'x Gy alan hacim (bölgenin %)', 'As a percentage of the region volume.', 'derived'),
    q('IntDose', ALL, 'Gy*L', 'Integral dose', 'İntegral doz', 'Sum of dose x volume (both grids).', 'derived'),
    q('BEDmin', ALL, 'Gy_ab', 'Minimum BED', 'Minimum BED', 'Smallest BED in the region.'),
    q('BEDmean', ALL, 'Gy_ab', 'Mean BED', 'Ortalama BED', 'Volume-weighted.', source='MillarCanney1993'),
    q('BEDmax', ALL, 'Gy_ab', 'Maximum BED', 'Maksimum BED', 'Largest BED in the region.'),
    q('BED{x}pct', ALL, 'Gy_ab', 'BED to x % of the volume', 'Hacmin %x' + "'" + 'ine BED', 'BED98pct, BED2pct ...', 'derived'),
    q('BED{x}cc', ALL, 'Gy_ab', 'BED to the hottest x cm3', 'En sıcak x cm3' + "'" + 'e BED', 'Smallest BED received by the x cm3 with the highest BED.', 'derived'),
    q('VBED{x}', ALL, 'cm3', 'Volume with BED of x or more', 'BED' + "'" + 'i x veya fazla olan hacim', 'x in Gy_ab, e.g. VBED70.', 'derived'),
    q('VBED{x}Pct', ALL, '%', 'Volume with BED of x or more, %', 'BED >= x hacmi (%)', 'As a percentage of the region volume.', 'derived'),
    q('IntBED', ALL, 'Gy_ab*L', 'Integral BED', 'İntegral BED', 'Sum of BED x volume (both grids).', 'derived'),
    q('SFEDmin', ALL, 'Gy', 'Minimum SFED', 'Minimum SFED', 'Smallest SFED in the region.', source='Park2008'),
    q('SFEDmean', ALL, 'Gy', 'Mean SFED', 'Ortalama SFED', 'Volume-weighted. SFED: the dose that, given at once, has the '
      'voxel\'s BED under the linear-quadratic model (Park 2008 use the universal survival curve above its transition '
      'dose).', source='Park2008'),
    q('SFEDmax', ALL, 'Gy', 'Maximum SFED', 'Maksimum SFED', 'Largest SFED in the region.', source='Park2008'),
    q('SFED{x}pct', ALL, 'Gy', 'SFED to x % of the volume', 'Hacmin %x' + "'" + 'ine SFED', 'Smallest SFED received by x % of the volume.', 'derived'),
    q('VSFED{x}', ALL, 'cm3', 'Volume with SFED of x Gy or more', 'SFED' + "'" + 'i x Gy veya fazla olan hacim', 'VSFED8, VSFED10, VSFED12.',
      'derived', 'Park2008'),
    q('VSFED{x}Pct', ALL, '%', 'Volume with SFED of x Gy or more, %', 'SFED >= x hacmi (%)', 'As a percentage of the region volume.', 'derived'),
    q('Protraction', ALL, '', 'BED over BED at once', 'BED / anlık BED', 'Mean BED over the mean BED of the same doses given at once '
      '(the loss to repair during the treatment); empty where part of the region is below 1 Gy.'),

    # ---------------------------------------------------------------------- targets: conformity, gradient, homogeneity
    q('Rx', TARGETS, 'Gy', 'Prescription dose', 'Reçete dozu', 'From the archive (tgt: the lowest of the targets); of a fractionated plan the whole course, as its dose and BED; of one fraction in an archive of its own, the course Rx divided by its number of fractions.'),
    q('RxIso', TARGETS, '%', 'Prescription isodose', 'Reçete izodozu', 'Prescription isodose in the archive.'),
    q('PIV', TARGETS, 'cm3', 'Prescription isodose volume', 'Reçete izodoz hacmi', 'Volume with Rx or more, in the whole head (with '
      "several targets their prescription isodoses can merge; PIVsplit gives each target its part).", 'derived', 'ICRU91'),
    q('PIV50', TARGETS, 'cm3', 'Half-prescription isodose volume', 'Yarım reçete izodoz hacmi', 'As PIV, with Rx / 2.', 'derived', 'Paddick2006'),
    q('TVPIV', TARGETS, 'cm3', 'Target volume covered', 'Kapsanan hedef hacmi', 'Target volume with Rx or more.', 'derived'),
    q('Coverage', TARGETS, '', 'Coverage', 'Kapsama', 'TVPIV / Vol.', 'derived', 'Paddick2000'),
    q('Selectivity', TARGETS, '', 'Selectivity', 'Seçicilik', 'TVPIV / PIV.', 'derived', 'Paddick2000'),
    q('CIpaddick', TARGETS, '', 'Paddick conformity index', 'Paddick uygunluk indeksi', 'TVPIV^2 / (Vol x PIV).', 'derived', 'Paddick2000'),
    q('CIrtog', TARGETS, '', 'RTOG conformity index', 'RTOG uygunluk indeksi', 'PIV / Vol.', 'derived', 'Shaw1993'),
    q('GIpaddick', TARGETS, '', 'Paddick gradient index', 'Paddick gradyan indeksi', 'PIV50 / PIV.', 'derived', 'Paddick2006'),
    q('CGI', TARGETS, '', 'Conformity/gradient index', 'Uygunluk/gradyan indeksi', 'Mean of the conformity score 100 x Vol / PIV and the gradient score 100 - 100 x ((Reff(PIV50) - Reff(PIV)) - 0.3 cm); '
      'Reff: radius (cm) of the sphere of that volume.', 'derived',
      'Wagner2003'),
    q('PIVsplit', TARGETS, 'cm3', 'Prescription isodose volume, split by target', 'Reçete izodoz hacmi, hedefe bölünmüş',
      'As PIV, in the part of the head nearer to this target than to any other; equal to PIV for one target.', 'derived'),
    q('PIV50split', TARGETS, 'cm3', 'Half-prescription isodose volume, split by target', 'Yarım reçete izodoz hacmi, hedefe bölünmüş',
      'As PIV50, split as PIVsplit.', 'derived'),
    q('SelectivitySplit', TARGETS, '', 'Selectivity, split by target', 'Seçicilik, hedefe bölünmüş', 'TVPIV / PIVsplit.', 'derived'),
    q('CIpaddickSplit', TARGETS, '', 'Paddick conformity index, split by target', 'Paddick uygunluk indeksi, hedefe bölünmüş',
      'TVPIV^2 / (Vol x PIVsplit); not the Paddick index of the literature when isodoses merge.', 'derived'),
    q('CIrtogSplit', TARGETS, '', 'RTOG conformity index, split by target', 'RTOG uygunluk indeksi, hedefe bölünmüş',
      'PIVsplit / Vol.', 'derived'),
    q('GIpaddickSplit', TARGETS, '', 'Paddick gradient index, split by target', 'Paddick gradyan indeksi, hedefe bölünmüş',
      'PIV50split / PIVsplit; not the Paddick index of the literature when isodoses merge.', 'derived'),
    q('CGIsplit', TARGETS, '', 'Conformity/gradient index, split by target', 'Uygunluk/gradyan indeksi, hedefe bölünmüş',
      'CGI with PIVsplit and PIV50split.', 'derived'),
    q('HIicru', TARGETS, '', 'Homogeneity index (ICRU 83)', 'Homojenlik indeksi (ICRU 83)', '(D2pct - D98pct) / D50pct.', 'derived', 'ICRU83'),
    q('HIrtog', TARGETS, '', 'RTOG homogeneity index', 'RTOG homojenlik indeksi', 'Dmax / Rx.', 'derived', 'Shaw1993'),
    q('QoC', TARGETS, '', 'RTOG quality of coverage', 'RTOG kapsama kalitesi', 'Dmin / Rx.', 'derived', 'Shaw1993'),
    q('BEDRx', TARGETS, 'Gy_ab', 'BED of Rx at once', 'Rx' + "'" + 'in anlık BED' + "'" + 'i', 'Rx + Rx^2 / (alpha/beta); a plan of n fractions: n (Rx/n + (Rx/n)^2 / (alpha/beta)). Empty in a sum of sessions.', 'derived'),
    q('BEDcoverage', TARGETS, '', 'BED coverage', 'BED kapsaması', 'Target share with a BED of BEDRx or more. Empty in a sum of sessions.', 'derived'),

    # ------------------------------------------------------------------------------------ check against the TPS
    q('Gamma2pc1mm', None, '%', 'Gamma 2 %/1 mm pass rate', 'Gamma 2 %/1 mm geçme oranı', 'Global, reference above 10 % of its maximum.'),
    q('Gamma3pc1mm', None, '%', 'Gamma 3 %/1 mm pass rate', 'Gamma 3 %/1 mm geçme oranı', 'Global; above 10 % of the reference maximum.'),
    q('Band50', None, '%', 'Median |E - G| / G where G > 50 %', '|E - G| / G medyanı, G > %50', 'Also Band25, Band10.'),
    q('Band25', None, '%', 'Median |E - G| / G where G > 25 %', '|E - G| / G medyanı, G > %25', 'Over the voxels where G is above 25 % of its maximum.'),
    q('Band10', None, '%', 'Median |E - G| / G where G > 10 %', '|E - G| / G medyanı, G > %10', 'Over the voxels where G is above 10 % of its maximum.'),
    q('Dice50', None, '', 'Dice of the 50 % isodose', '%50 izodoz Dice', 'Overlap of the 50 % isodoses of BEDMAP and the TPS.'),
    q('DiceShiftMm', None, 'mm', 'Dice as an equivalent shift', 'Dice eşdeğer kayması', 'Upper bound of the position difference.'),
    q('V50Rtdose', None, 'cm3', 'Volume of the 50 % isodose (RTDOSE)', '%50 izodoz hacmi (RTDOSE)', 'Volume of the 50 % isodose of the TPS RTDOSE.'),
    q('BestScale', None, '', 'Best single scale factor', 'En iyi tek ölçek çarpanı', 'RTDOSE / engine dose, least squares.'),
    q('FocusVsRtplanPct', None, '%', 'Focus dose rate vs RTPLAN', 'Odak doz hızı / RTPLAN', 'Median over the shots.'),
    q('IsoCheckMm', None, 'mm', 'RTPLAN isocentres reproduced', 'RTPLAN izomerkez uyumu', 'Largest distance.'),

    # -------------------------------------------------------------------------------------------- sessions, follow-up
    q('nSessions', None, '', 'Plans in the sum', 'Toplamdaki plan sayısı', 'Rows of a session sum.'),
    q('IsoCheckDice', None, '', 'Isodose check: Dice', 'İzodoz kontrolü: Dice',
      "Sum of sessions: the TPS's isodose surface carried into a later session (*Plan1_TgtA_18.0Gy@50%) against our dose "
      "of that plan at the same level, carried by our registration; the worst when there are several.", 'derived'),
    q('IsoCheckShiftMm', None, 'mm', 'Isodose check: equivalent shift', 'İzodoz kontrolü: eşdeğer kayma',
      'The same comparison as an equivalent shift; above 1 mm the registration is worth a look.', 'derived'),
    q('nTreatments', None, '', 'Treatments in the sum', 'Toplamdaki tedavi sayısı', 'Distinct t.'),
    q('IntervalDays', None, 'd', 'Days from the first to the last session', 'İlk ve son seans arası gün', 'Between the treatment dates of the first and the last session.', 'derived'),
    q('nFollowups', None, '', 'Confirmed follow-up MR', 'Onaylı takip MR', 'Confirmed follow-up MR registrations.', 'derived'),
    q('FollowupDays{x}', None, 'd', 'Days from treatment to follow-up x', 'Tedaviden takip x' + "'" + 'e gün', 'In date order; in a sum of sessions from its '
      'last session.', 'derived'),
]


DEF_TR = {   # the definitions in Turkish (the names stay as they are)
    'patient': "Envanterdeki takma ad ya da studyid.csv dosyasındaki StudyID.",
    'plan': "Plan kimliği: takmaad:anahtar.",
    'archive': ".lgp arşivinin adı (sizin kodunuz ve seans etiketleri).",
    'planName': "Planın TPS'deki adı.",
    'planStatus': "TPS durum kodu 5: 'Exported'. Kod 2: 'Draft/Anonymized' (arşivde dışa aktarım yok: taslak ya da anonimleştirilmiş "
                  "kopya), parantez içinde RTPLAN: approved, not-approved ya da missing. Arşivsiz plan: 'DICOM-RT export', "
                  "parantez içinde RTPLAN'ın onayı. Tabloda hep bulunur (taslaklar tedavi edilen plan sanılmasın).",
    'rtplanApproval': "RTPLAN dışa aktarımının ApprovalStatus alanı (APPROVED, UNAPPROVED, REJECTED).",
    'sessT': "Ad etiketlerinden ya da pencereden.",
    'sessS': "Volume-staged tedavinin aşaması.",
    'sessF': "Fraksiyon numarası.",
    'treatDate': "YYYY-AA-GG.",
    'gpVersion': "Arşivi yazan TPS sürümü.",
    'gpAlgorithm': "TMR classic, TMR 10 ya da Convolution.",
    'nTargets': "Rolü hedef olan yapılar.",
    'nOars': "Rolü risk organı olan yapılar.",
    'nShots': "Atış (izomerkez) sayısı.",
    'CDR': "Kalibrasyonda ölçülen doz hızı (16 mm, kalibrasyon fantomunun merkezi), calibDate tarihinde, arşivdeki değer.",
    'TDR': "TPS tedavi raporundaki \"Treatment dose rate\": CDR'nin tedavi tarihine TPS'nin yaptığı gibi "
           "bozunmuş değeri, 16 mm değeri (TDR16).",
    'TDR{x}': "CDR'nin tedavi tarihine TPS'nin yaptığı gibi bozunmuş değeri (atışların kalibrasyon tarihindeki ışınlama "
              "süresi ile tedavi tarihindeki süresi, ikisi de arşivde; bu süreler yoksa (eski arşivler), TPS'nin 5,26 yıllık "
              "yarı ömrüyle) x x mm kolimatörün etkin "
              "çıkış faktörü (arşivden; 16 mm: 1), TPS tedavi raporundaki gibi; x = 4, 8 ya da 16.",
    'nSect{x}': "Bütün atışlarda x mm'ye ayarlı açık sektör sayısı (atış başına 8 sektör); x = 4, 8 ya da 16.",
    'nSectBlocked': "Bütün atışlarda bloklu sektör sayısı.",
    'SectBlockedPct': "Bloklu / (atış x 8) x 100.",
    'Sect{x}Pct': "x mm sektör / (atış x 8) x 100; x = 4, 8 ya da 16.",
    'Sect{x}OpenPct': "x mm sektör / açık (bloklu olmayan) sektör x 100; x = 4, 8 ya da 16.",
    'IsoCheckDice': "Seans toplamı: TPS'nin sonraki seansa taşıdığı izodoz yüzeyi (*Plan1_TgtA_18.0Gy@50%) ile aynı "
                    "seviyedeki bizim dozumuz (bizim çakıştırmamızla taşınmış) arasındaki Dice; birden fazlaysa en kötüsü.",
    'IsoCheckShiftMm': "Aynı karşılaştırmanın eşdeğer kayması (mm); 1 mm'nin üstü çakıştırmayı kontrol etmeye değer.",
    'nFractions': "Tedavinin fraksiyon sayısı (arşivden). Birden fazlaysa doz ve BED tedavinin toplamıdır: n x bir fraksiyon, "
                  "fraksiyonlar arasında tam onarımla BED.",
    'collimators': "Örneğin 4/8/16.",
    'nMixedShots': "Sektörleri tek boyutta olmayan atışlar.",
    'nBlockedShots': "En az bir sektörü bloklu atışlar.",
    'gammaAngles': "Örneğin 90 ya da 70/90/110.",
    'beamOnMin': "Atış sürelerinin toplamı.",
    'treatMin': "Işınlama süresi artı modellenen boşluklar.",
    'doseRate': "CDR'nin tedavi tarihine Co-60'ın 5,26 yıllık (yılı 365,25 gün) yarı ömrüyle, TPS'nin yaptığı gibi "
                "bozunmuş değeri (Smith DR et al. Neurosurgery 2019;85(6):E1084-E1094, doi:10.1093/neuros/nyz229): doz motorunun kullandığı hız. TDR16 aynı hızın TPS'nin kendi atış sürelerinden "
                "hesaplanmış hâlidir.",
    'calibDate': "Arşivdeki doz hızının kalibrasyon tarihi.",
    'skullModel': "Dışa aktarılmış *Skull ya da SSI modeli.",
    'frameSource': "Arşivdeki çakıştırma ya da RTPLAN atış konumları.",
    'profile': "Dozun hesaplandığı tek ışın profili.",
    'deliveryOrder': "BED için kullanılan atış sırası.",
    'pauseModel': "Sabit aralık ya da masa hareketi.",
    'alphaBeta': "Çalıştırmanın BED sabiti.",
    'repairFastH': "Hızlı onarım bileşeninin yarı ömrü.",
    'repairSlowH': "Yavaş onarım bileşeninin yarı ömrü.",
    'repairFastShare': "Onarımın hızlı bileşene düşen payı, 1/(1 + partition).",
    'bedmapVersion': "Planı çalıştıran BEDMAP sürümü.",
    'profileSha': "Motorun profil dosyasından aldıklarının SHA-256'sının ilk 8 onaltılık hanesi (profiles.digest).",
    'analysedDate': "Çalıştırmanın bittiği zaman.",
    'flags': "Envanterin ve çalıştırmanın uyarıları.",
    'BED12Gy': "12 + 144 / (alfa/beta).",
    'orderSensPct': "Diğer uygulama sıralarıyla voksel BED değişiminin medyanı (en büyüğü; sıralar karşılaştırıldıysa, Ayarlar).",
    'Vol': "Bölgenin hacmi (iki ızgara).",
    'Dmin': "Bölgedeki en küçük doz.",
    'Dmean': "Hacimle ağırlıklı ortalama (iki ızgara).",
    'Dmax': "Nokta maksimumu.",
    'D{x}pct': "D98pct (yaklaşık minimum), D95pct, D50pct, D2pct (yaklaşık maksimum).",
    'D{x}cc': "D0p03cc, D0p1cc, D1cc.",
    'V{x}Gy': "V12Gy_head, V12Gy_nontgt (V12).",
    'V{x}GyPct': "Bölge hacminin yüzdesi olarak.",
    'IntDose': "Doz x hacim toplamı (iki ızgara).",
    'BEDmin': "Bölgedeki en küçük BED.",
    'BEDmean': "Hacimle ağırlıklı ortalama.",
    'BEDmax': "Bölgedeki en büyük BED.",
    'BED{x}pct': "BED98pct, BED2pct ...",
    'BED{x}cc': "BED'i en yüksek x cm3'ün en az aldığı BED.",
    'VBED{x}': "x, Gy_ab cinsinden; örneğin VBED70.",
    'VBED{x}Pct': "Bölge hacminin yüzdesi olarak.",
    'IntBED': "BED x hacim toplamı (iki ızgara).",
    'SFEDmin': "Bölgedeki en küçük SFED.",
    'SFEDmean': "Hacimle ağırlıklı ortalama.",
    'SFEDmax': "Bölgedeki en büyük SFED.",
    'SFED{x}pct': "Hacmin %x'inin en az aldığı SFED.",
    'VSFED{x}': "VSFED8, VSFED10, VSFED12.",
    'VSFED{x}Pct': "Bölge hacminin yüzdesi olarak.",
    'Protraction': "Ortalama BED'in, aynı dozların bir anda verilmesiyle oluşacak ortalama BED'e oranı (tedavi sırasında "
                   "onarımla kaybedilen kısım); bölgenin bir kısmı 1 Gy'in altındaysa boş.",
    'Rx': "Arşivden (tgt: hedeflerin en düşük reçetesi); fraksiyonlu planda tedavinin tamamı, dozu ve BED'i gibi; kendi arşivindeki tek fraksiyonda tedavininki fraksiyon sayısına bölünür.",
    'RxIso': "Arşivdeki reçete izodozu.",
    'PIV': "Reçete dozunu veya fazlasını alan hacim, bütün kafada (birden çok hedefte reçete izodozları birleşebilir; "
           "PIVsplit her hedefe kendi kısmını verir).",
    'PIV50': "PIV gibi, Rx / 2 ile.",
    'TVPIV': "Reçete dozunu veya fazlasını alan hedef hacmi.",
    'Coverage': "TVPIV / Vol.",
    'Selectivity': "TVPIV / PIV.",
    'CIpaddick': "TVPIV^2 / (Vol x PIV).",
    'CIrtog': "PIV / Vol.",
    'GIpaddick': "PIV50 / PIV.",
    'CGI': "Uygunluk puanı 100 x Vol / PIV ile gradyan puanı 100 - 100 x ((Reff(PIV50) - Reff(PIV)) - 0,3 cm) ortalaması; "
           "Reff: o hacimdeki kürenin yarıçapı (cm).",
    'PIVsplit': "PIV gibi, kafanın bu hedefe diğerlerinden daha yakın olan kısmında; tek hedefte PIV'e eşit.",
    'PIV50split': "PIV50 gibi, PIVsplit gibi bölünmüş.",
    'SelectivitySplit': "TVPIV / PIVsplit.",
    'CIpaddickSplit': "TVPIV^2 / (Vol x PIVsplit); izodozlar birleştiğinde literatürdeki Paddick indeksi değildir.",
    'CIrtogSplit': "PIVsplit / Vol.",
    'GIpaddickSplit': "PIV50split / PIVsplit; izodozlar birleştiğinde literatürdeki Paddick indeksi değildir.",
    'CGIsplit': "PIVsplit ve PIV50split ile CGI.",
    'HIicru': "(D2pct - D98pct) / D50pct.",
    'HIrtog': "Dmax / Rx.",
    'QoC': "Dmin / Rx.",
    'BEDRx': "Rx + Rx^2 / (alfa/beta); n fraksiyonlu planda n (Rx/n + (Rx/n)^2 / (alfa/beta)). Seans toplamında boş.",
    'BEDcoverage': "BED'i BEDRx veya fazla olan hedef payı. Seans toplamında boş.",
    'Gamma2pc1mm': "Global; referans dozu maksimumunun %10'unun üstünde.",
    'Gamma3pc1mm': "Global; referans dozu maksimumunun %10'unun üstünde.",
    'Band50': "G, maksimumunun %50'sinden büyük olan voksellerde; ayrıca Band25, Band10.",
    'Band25': "G, maksimumunun %25'inden büyük olan voksellerde.",
    'Band10': "G, maksimumunun %10'undan büyük olan voksellerde.",
    'Dice50': "BEDMAP ve TPS %50 izodozlarının örtüşmesi.",
    'DiceShiftMm': "Konum farkının üst sınırı.",
    'V50Rtdose': "TPS RTDOSE'unun %50 izodoz hacmi.",
    'BestScale': "RTDOSE / motor dozu, en küçük kareler.",
    'FocusVsRtplanPct': "Atışlar üzerinden medyan.",
    'IsoCheckMm': "En büyük uzaklık.",
    'nSessions': "Seans toplamındaki plan sayısı.",
    'nTreatments': "Farklı t sayısı.",
    'IntervalDays': "İlk ve son seansın tedavi tarihleri arası.",
    'nFollowups': "Onaylanmış takip MR çakıştırmaları.",
    'FollowupDays{x}': "Tarih sırasıyla; seans toplamında son seanstan itibaren.",
}
for _c in CATALOG:
    _c['definitionTr'] = DEF_TR.get(_c['key'], '')


# ------------------------------------------------------------------------------------------------ names and grammar
def tokenNumber(s):
    """'0p03' -> 0.03 (SPSS names allow no point)."""
    return float(s.replace('p', '.'))


def validSpss(name):
    """True when `name` is a valid SPSS variable name (our stricter form: no periods)."""
    return bool(re.fullmatch(r'[A-Za-z][A-Za-z0-9_]{0,63}', name)) and not name.endswith('_') and name.upper() not in RESERVED


_PATTERNS = []
for _c in CATALOG:
    _rx = re.escape(_c['key']).replace(re.escape('{x}'), r'(?P<x>\d+(?:p\d+)?)')
    _PATTERNS.append((re.compile(f'^{_rx}$'), _c))


BR_SUFFIXES = ('BRa9', 'BRss', 'BRa9SFED', 'BRssSFED')   # BEDROCK's whole-plan (A9) and single-shot (27) BED of a
#                                                            dose column, or the SFED of that BED
BR_KEYS = ('Dmin', 'Dmean', 'Dmax', 'D{x}pct', 'D{x}cc', 'Rx')


def parse(column):
    """A column name -> dict(entry, x (number or None), region (or None), treatment (or None), source (None, or 'gp':
    the value of the plan's TPS-values run, from the RTDOSE export), bedrock (None, or one of BR_SUFFIXES: that
    dose turned into a BED by BEDROCK, or the SFED of that BED)); raises ValueError."""
    if not validSpss(column):
        raise ValueError(f'{column}: not a valid SPSS name')
    parts = column.split('_')
    bedrock = None
    if len(parts) > 1 and parts[-1] in BR_SUFFIXES:
        bedrock = parts.pop()
    source = None
    if len(parts) > 1 and parts[-1] == 'gp':
        source = parts.pop()
    treatment = None
    if len(parts) > 1 and re.fullmatch(r't\d+', parts[-1]):
        treatment = int(parts.pop()[1:])
    region = None
    if len(parts) > 1 and re.fullmatch(r'(head|nontgt|tgt\d*|oar\d*)', parts[-1]):
        region = parts.pop()
    base = '_'.join(parts)
    for rx, c in _PATTERNS:
        mt = rx.match(base)
        if mt:
            x = tokenNumber(mt.group('x')) if 'x' in rx.groupindex else None
            allowed = c['regions'] or ()
            kind = None if region is None else ('tgtN' if re.fullmatch(r'tgt\d+', region) else
                                                'oarN' if re.fullmatch(r'oar\d+', region) else region)
            if (region is None) != (not allowed) or (kind is not None and kind not in allowed):
                raise ValueError(f'{column}: {c["key"]} takes ' + (f"a region ({', '.join(allowed)})" if allowed else 'no region'))
            if source and treatment is not None:
                raise ValueError(f'{column}: _gp does not go with _t<k> (TPS values have no BED)')
            if bedrock and (c['key'] not in BR_KEYS or treatment is not None):
                raise ValueError(f'{column}: _{bedrock} takes a dose in Gy (Dmin, Dmean, Dmax, D<x>pct, D<x>cc, Rx), '
                                 f'without _t<k>')
            return dict(entry=c, x=x, region=region, treatment=treatment, source=source, bedrock=bedrock)
    raise ValueError(f'{column}: no such quantity')


EXAMPLES = ['patient', 'treatDate', 'sessT', 'nShots', 'beamOnMin', 'Vol_head', 'Dmean_head', 'IntDose_head', 'IntBED_head',
            'IntBED_tgt', 'IntBED_tgt1', 'IntBED_oar', 'IntBED_oar1', 'Dmax_oar1', 'D0p03cc_oar1', 'D98pct_tgt1', 'D2pct_tgt1',
            'V12Gy_head', 'V12Gy_nontgt', 'V12GyPct_head', 'VBED70_nontgt', 'VSFED10_nontgt', 'BEDmean_tgt1', 'SFEDmean_tgt1',
            'Protraction_tgt1', 'Rx_tgt1', 'CIpaddick_tgt1', 'GIpaddick_tgt1', 'HIicru_tgt1', 'BEDcoverage_tgt1',
            'Gamma2pc1mm', 'DiceShiftMm', 'BEDmean_tgt1_t2', 'IntBED_head_t1', 'FollowupDays1', 'Dmean_tgt1_gp', 'planStatus', 'Rx_tgt1_gp_BRa9', 'Dmax_tgt1_BRss', 'Rx_tgt1_gp_BRa9SFED']


def markdown(language='en'):
    """The catalogue as Markdown (docs/metrics.md)."""
    lab = 'en' if language == 'en' else 'tr'
    head = __doc__.split('\n\n')[1:3]
    out = ['# Output quantities', '', '```', *'\n\n'.join(head).splitlines(), '```', '',
           '| name | quantity | unit | regions | definition | status | source |', '|---|---|---|---|---|---|---|']
    out += [f"| `{c['key']}` | {c[lab]} | {c['unit']} | {', '.join(c['regions']) if c['regions'] else '-'} | "
            f"{c.get('definitionTr') or c['definition'] if language == 'tr' else c['definition']} | "
            f"{c['status']} | {c['source']} |" for c in CATALOG]
    out += ['', 'Examples: ' + ', '.join(f'`{e}`' for e in EXAMPLES), '', '## References', '']
    out += [f'- **{k}**: {v}' for k, v in REFERENCES.items()]
    return '\n'.join(out) + '\n'
