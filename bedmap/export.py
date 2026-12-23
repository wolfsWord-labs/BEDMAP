# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""DICOM RT Dose files of the computed dose, BED and SFED, in the frame of the plan's images.

The volume is written as an RTDOSE object that a planning system or a DICOM viewer places on the planning images:
  RTDOSE grid    the grid of the TPS's exported RTDOSE; the new objects take its study, frame of reference and plan
                 reference from it
  Leksell grid   the box the dose was computed on, carried into DICOM coordinates by the Leksell -> DICOM transform of
                 the registered image stack; study and frame of reference from the stack's images in the archive
The physical dose is written with DoseType PHYSICAL.  The BED is written with DoseType EFFECTIVE (dose corrected for a
biological effect, DICOM PS3.3 C.8.8.3) and units GY, with the alpha/beta ratio and "not physical dose" in its series
description and dose comment, so that a viewer showing it as Gy still labels it.

Every object says in its series description and comments that it is for research only.

Patient identity: with patient='pseudonym' (the default) the patient's name and ID are the BEDMAP pseudonym; birth date,
sex and the study's date, time, ID, accession number, referring physician and description are written empty, and only
the study and frame of reference UIDs and the RTPLAN's SOP instance UID (the plan reference) are taken over.  The files then open next to the images by their frame of
reference, but a planning system that matches by patient ID will not file them with the patient.  patient='source'
copies all of these from the source object (for re-import into the planning system; the files then identify the
patient).
"""
import datetime

import numpy as np
import pydicom
from pydicom.dataset import Dataset, FileDataset, FileMetaDataset
from pydicom.uid import ExplicitVRLittleEndian, generate_uid

from . import __version__

RT_DOSE_STORAGE = '1.2.840.10008.5.1.4.1.1.481.2'
RT_PLAN_STORAGE = '1.2.840.10008.5.1.4.1.1.481.5'
PATIENT_TAGS = ('PatientName', 'PatientID', 'PatientBirthDate', 'PatientSex')
STUDY_TAGS = ('StudyDate', 'StudyTime', 'StudyID', 'AccessionNumber', 'ReferringPhysicianName', 'StudyDescription')
RESEARCH = 'RESEARCH ONLY'


def leksellGrid(origin, spacing, leksellToDicom):
    """(volume axes order, origin, M) of a Leksell box (indexed x, y, z) in DICOM coordinates, slices along Leksell z.
    The volume must be transposed with `order` before writing.  None when the transform is not a rotation (an RTDOSE
    grid must have orthogonal axes)."""
    R = np.asarray(leksellToDicom, float)[:3, :3]
    if not np.allclose(R.T @ R, np.eye(3), atol=2e-3):
        return None
    M = np.column_stack([R[:, 2] * spacing, R[:, 1] * spacing, R[:, 0] * spacing])     # k = z, i = y, j = x
    o = np.asarray(leksellToDicom, float) @ np.r_[np.asarray(origin, float), 1.0]
    return (2, 1, 0), o[:3], M


def writeRtdose(path, volume, origin, M, source, description, comment, effective=False, patient='pseudonym', pseudonym='',
                rtplanUid=None, series=None):
    """Write `volume` (k, i, j), voxel (k, i, j) at origin + M @ (k, i, j), as an RTDOSE file.  `source`: a DICOM
    dataset of the same study and frame of reference (the TPS's RTDOSE or a planning image)."""
    volume = np.asarray(volume)                                        # read in double precision a slice at a time
    dk, di, dj = (np.linalg.norm(M[:, n]) for n in range(3))
    rowDir, colDir = M[:, 2] / dj, M[:, 1] / di
    normal = np.cross(rowDir, colDir)
    step = float(M[:, 0] @ normal)                                     # signed slice step along the normal
    if not np.allclose(M[:, 0] / dk, np.sign(step) * normal, atol=1e-3):
        raise ValueError('the slice axis is not perpendicular to the image plane')
    meta = FileMetaDataset()
    meta.MediaStorageSOPClassUID = RT_DOSE_STORAGE
    meta.MediaStorageSOPInstanceUID = generate_uid()
    meta.TransferSyntaxUID = ExplicitVRLittleEndian
    ds = FileDataset(path, {}, file_meta=meta, preamble=b'\0' * 128)
    now = datetime.datetime.now()
    ds.SOPClassUID, ds.SOPInstanceUID = RT_DOSE_STORAGE, meta.MediaStorageSOPInstanceUID
    ds.Modality = 'RTDOSE'
    ds.Manufacturer, ds.ManufacturerModelName, ds.SoftwareVersions = 'BEDMAP', 'BEDMAP', __version__
    ds.ContentDate, ds.ContentTime = now.strftime('%Y%m%d'), now.strftime('%H%M%S')
    ds.InstanceCreationDate, ds.InstanceCreationTime = ds.ContentDate, ds.ContentTime
    for tag in PATIENT_TAGS + STUDY_TAGS:                 # type 2: present, empty unless taken over
        setattr(ds, tag, source.data_element(tag).value if patient == 'source' and tag in source else '')
    if patient != 'source':
        ds.PatientName, ds.PatientID = pseudonym, pseudonym
    ds.StudyInstanceUID = source.StudyInstanceUID
    ds.FrameOfReferenceUID = source.FrameOfReferenceUID
    ds.PositionReferenceIndicator = ''
    ds.SeriesInstanceUID = generate_uid()
    ds.SeriesNumber, ds.InstanceNumber = series or 900 + (2 if effective else 1), 1
    ds.SeriesDescription = f'{RESEARCH}: {description}'[:64]       # the warning first: viewers cut a long description at its end
    ds.DoseUnits = 'GY'
    ds.DoseType = 'EFFECTIVE' if effective else 'PHYSICAL'
    ds.DoseSummationType = 'PLAN'
    ds.DoseComment = f'{RESEARCH}. {comment}'[:64]   # LO: 64 characters; the whole text in ImageComments (LT)
    ds.ImageComments = f'For research only, not for clinical use. {comment}'[:10240]
    if rtplanUid:
        ref = Dataset(); ref.ReferencedSOPClassUID = RT_PLAN_STORAGE; ref.ReferencedSOPInstanceUID = rtplanUid
        ds.ReferencedRTPlanSequence = [ref]
    nk, ni, nj = volume.shape
    ds.ImagePositionPatient = [float(x) for x in origin]
    ds.ImageOrientationPatient = [float(x) for x in np.r_[rowDir, colDir]]
    ds.PixelSpacing = [float(di), float(dj)]
    ds.SliceThickness = float(abs(step))
    ds.GridFrameOffsetVector = [float(step * k) for k in range(nk)]
    ds.FrameIncrementPointer = pydicom.tag.Tag(0x3004, 0x000C)
    ds.NumberOfFrames, ds.Rows, ds.Columns = nk, ni, nj
    ds.SamplesPerPixel, ds.PhotometricInterpretation = 1, 'MONOCHROME2'
    ds.BitsAllocated, ds.BitsStored, ds.HighBit, ds.PixelRepresentation = 32, 32, 31, 0
    top = float(volume.max()) if volume.size else 0.0
    scale = top / 4294967295.0 if top > 0 else 1.0
    ds.DoseGridScaling = f'{scale:.10g}'
    pixels = np.empty(volume.shape, '<u4')                            # slice by slice: no copies of the whole volume
    for k in range(nk):
        pixels[k] = np.clip(np.round(np.clip(volume[k].astype(float), 0, None) / float(ds.DoseGridScaling)), 0, 4294967295)
    ds.PixelData = pixels.tobytes()
    ds.save_as(path, enforce_file_format=True)
    return path
