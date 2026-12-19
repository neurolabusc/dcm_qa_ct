#!/usr/bin/env python3
"""Synthetic gantry-tilt CT series for In/Synthetic, and a geometric check: the
raw (non-_Tilt) NIfTI sform must place every slice at its ImagePositionPatient,
and pixdim x*y*z must equal the voxel volume (|det| of the sform); each _Tilt image
must keep every voxel where the raw image has it (checked on a row/column gradient copy). Classic slices, Enhanced CT without
SpacingBetweenSlices (the parser stores the IPP distance) and Enhanced CT with a
perpendicular SpacingBetweenSlices, each at 0 and +/-20 degrees; classic slices
whose instance order is descending (z flip) or permuted, and feet-first (slice
column pointing down). Also: overlay planes of a 4D stack (_ROI1, one volume per
frame). Cases from external and internal audits (2026-11-18).

Regenerate the fixtures (deterministic UIDs, so the files do not change), then
convert them with dcm2niix and check the geometry; batch.sh compares Ref as usual:
  uv run --no-project --with pydicom --with numpy python3 make_synthetic.py [path/to/dcm2niix]
"""
import hashlib, json, math, struct, subprocess, sys, tempfile
from pathlib import Path

import numpy as np
import pydicom
from pydicom.dataset import Dataset, FileMetaDataset
from pydicom.uid import ExplicitVRLittleEndian

IN = Path(__file__).resolve().parent / "In" / "Synthetic"


def uid(*parts):
    """A stable 2.25 UID from the case name and role (fixtures regenerate byte-identical)."""
    return "2.25." + str(int(hashlib.sha256("/".join(map(str, parts)).encode()).hexdigest()[:30], 16))

EXE = sys.argv[1] if len(sys.argv) > 1 else "dcm2niix"
STEP = 2.0  # bed step (mm) between slice origins


def item(**kw):
    ds = Dataset()
    for k, v in kw.items():
        setattr(ds, k, v)
    return ds


def write_series(folder, number, enhanced, spacing, tilt, inst=(1, 2, 3), row_x=1, position="HFS", maker="SIEMENS", zs=None, rows_tilted=False, rot=0):
    name = folder.name
    c, s = math.cos(math.radians(tilt)), math.sin(math.radians(tilt))
    orient = [0, round(c, 10), round(s, 10), -1, 0, 0] if rows_tilted else [row_x, 0, 0, 0, round(c, 10), round(s, 10)]
    if rot:  # in-plane rotation
        a, r, cl = math.radians(rot), np.array(orient[:3]), np.array(orient[3:])
        orient = [round(float(x), 10) for x in np.r_[math.cos(a) * r + math.sin(a) * cl, -math.sin(a) * r + math.cos(a) * cl]]
    ds = Dataset()
    ds.file_meta = FileMetaDataset()
    ds.file_meta.TransferSyntaxUID = ExplicitVRLittleEndian
    ds.SOPClassUID = ds.file_meta.MediaStorageSOPClassUID = "1.2.840.10008.5.1.4.1.1.2" + (".1" if enhanced else "")
    ds.SOPInstanceUID = ds.file_meta.MediaStorageSOPInstanceUID = uid(name, "sop")
    ds.StudyInstanceUID, ds.SeriesInstanceUID, ds.FrameOfReferenceUID = uid("study"), uid(name, "series"), uid(name, "for")
    ds.Modality, ds.Manufacturer, ds.PatientPosition = "CT", maker, position
    ds.SeriesNumber, ds.InstanceNumber, ds.SeriesDescription, ds.ProtocolName = number, 1, name, name
    ds.ImageType = ["ORIGINAL", "PRIMARY", "AXIAL"]
    ds.StudyDate, ds.StudyTime, ds.SeriesTime = "20260101", "120000", "120000"
    ds.Rows = ds.Columns = 4
    ds.SamplesPerPixel, ds.PhotometricInterpretation = 1, "MONOCHROME2"
    ds.BitsAllocated, ds.BitsStored, ds.HighBit, ds.PixelRepresentation = 16, 16, 15, 1
    ds.RescaleSlope, ds.RescaleIntercept = 1, 0
    ds.GantryDetectorTilt = tilt
    measures = item(PixelSpacing=[1, 1], SliceThickness=round(STEP * c, 10))
    if spacing:
        measures.SpacingBetweenSlices = round(STEP * c, 10)  # perpendicular
    n = len(inst)
    pixels = np.stack([np.full((4, 4), 100 + k, dtype="<i2") for k in range(n)])
    if enhanced:
        ds.NumberOfFrames = 3
        ds.SharedFunctionalGroupsSequence = [
            item(PlaneOrientationSequence=[item(ImageOrientationPatient=orient)], PixelMeasuresSequence=[measures])
        ]
        org = uid(name, "org")
        ds.DimensionOrganizationSequence = [item(DimensionOrganizationUID=org)]
        ds.DimensionIndexSequence = [
            item(DimensionOrganizationUID=org, DimensionIndexPointer=0x00209057, FunctionalGroupPointer=0x00209111)
        ]
        ds.PerFrameFunctionalGroupsSequence = [
            item(
                FrameContentSequence=[item(DimensionIndexValues=k + 1, InStackPositionNumber=k + 1, StackID="1")],
                PlanePositionSequence=[item(ImagePositionPatient=[0, 0, k * STEP])],
            )
            for k in range(3)
        ]
        ds.PixelData = pixels.tobytes()
        ds.save_as(folder / "enh.dcm", enforce_file_format=True)
        return
    ds.ImageOrientationPatient, ds.PixelSpacing, ds.SliceThickness = orient, [1, 1], round(STEP * c, 10)
    for k in range(n):
        ds.SOPInstanceUID = ds.file_meta.MediaStorageSOPInstanceUID = uid(name, "sop", k)
        ds.ImagePositionPatient, ds.InstanceNumber = [0, 0, zs[k] if zs else k * STEP], inst[k]
        ds.PixelData = pixels[k].tobytes()
        ds.save_as(folder / f"{k}.dcm", enforce_file_format=True)


def ipp_error(nii, n, zs=None):
    """Worst distance from slice k's ImagePositionPatient (pixel value 100+k) to
    the sform position of its nearest corner voxel (rows and columns may flip);
    with unequal spacing (zs) also slice 0's error and the worst error of the
    sidecar's SlicePositions placement."""
    b = nii.read_bytes()
    m = np.array([struct.unpack("<4f", b[280 + 16 * r : 296 + 16 * r]) for r in range(3)] + [(0, 0, 0, 1)])
    off = int(struct.unpack("<f", b[108:112])[0])
    img = np.frombuffer(b[off : off + 2 * 16 * n], "<i2").reshape(n, 4, 4)
    pos = json.loads(nii.with_suffix(".json").read_text()).get("SlicePositions") if zs else None
    unit = m[:3, 2] / np.linalg.norm(m[:3, 2])
    err = first = sp = 0.0
    for k in range(n):
        kk = int(np.nonzero(img[:, 0, 0] == 100 + k)[0][0])
        want = [0, 0, zs[k] if zs else k * STEP]
        best = min(np.linalg.norm((m @ [i, j, kk, 1])[:3] - want) for i in (0, 3) for j in (0, 3))
        err = max(err, best)
        if kk == 0:
            first = best
        if pos:
            at = lambda i, j: (m @ [i, j, 0, 1])[:3] + pos[kk] * unit
            sp = max(sp, min(np.linalg.norm(at(i, j) - want) for i in (0, 3) for j in (0, 3)))
    if zs and not pos:
        sp = float("inf")  # unequal spacing must write SlicePositions
    # pixdim x*y*z must be the voxel volume, |det| of the sform (sheared or not).
    px = struct.unpack("<8f", b[76:108])
    det = abs(np.linalg.det(m[:3, :3]))
    if abs(px[1] * px[2] * px[3] - det) > 1e-4 * det:
        err = float("inf")
    return m[2, 2], err, first, sp


def read_nii(p):
    b = p.read_bytes()
    dim = struct.unpack("<8h", b[40:56])
    m = np.array([struct.unpack("<4f", b[280 + 16 * r : 296 + 16 * r]) for r in range(3)] + [(0, 0, 0, 1)])
    off = int(struct.unpack("<f", b[108:112])[0])
    return m, np.frombuffer(b[off : off + 2 * dim[1] * dim[2] * dim[3]], "<i2").reshape(dim[3], dim[2], dim[1])


def tilt_error(src, tmp):
    """Worst _Tilt misregistration, in pixel-value units (one row is 10), against the raw image
    (IPP-exact above): both are converted from a 16x16 copy holding 1000 + 10 * row + column, so a
    voxel's value is a linear function of its raw row and column (padding inside the raw rows
    counts as an error: a lost row). Also the worst slice offset."""
    grad = Path(tmp, "grad")
    grad.mkdir(parents=True)
    r, c = np.mgrid[0:16, 0:16]
    for f in src.glob("*.dcm"):
        ds = pydicom.dcmread(f)
        frames = int(getattr(ds, "NumberOfFrames", 1))
        ds.Rows = ds.Columns = 16
        ds.PixelData = np.repeat((1000 + 10 * r + c)[None].astype("<i2"), frames, 0).tobytes()
        ds.save_as(grad / f.name, enforce_file_format=True)
    subprocess.run([EXE, "-z", "n", "-b", "n", "-f", "out", "-o", str(grad), str(grad)], capture_output=True)
    if not (grad / "out_Tilt_1.nii").exists():
        return float("inf"), float("inf")
    m_raw, raw = read_nii(grad / "out.nii")
    m_tilt, tilt = read_nii(grad / "out_Tilt_1.nii")
    k, j, i = np.indices(raw.shape).reshape(3, -1)
    fit = np.linalg.lstsq(np.c_[i, j, np.ones_like(i)], raw.ravel().astype(float), rcond=None)[0]
    k, j, i = np.indices(tilt.shape).reshape(3, -1)
    v = np.linalg.inv(m_raw) @ m_tilt @ np.vstack([i, j, k, np.ones_like(i)])
    inside = (v[1] >= -1e-4) & (v[1] <= raw.shape[1] - 1 + 1e-4)  # not padding or clamped rows; float residual at the edges
    err = np.abs(tilt.ravel() - (fit[0] * v[0] + fit[1] * v[1] + fit[2]))[inside]
    return err.max(), np.abs(v[2] - k).max()


CASES = [
    (f"tilt_{'enhanced' if e else 'classic'}_{'spacing' if sp else 'nospacing'}_{t if t >= 0 else 'm' + str(-t)}", dict(enhanced=e, spacing=sp, tilt=t))
    for e, sp in [(False, False), (True, False), (True, True)]
    for t in [0, 20, -20]
] + [
    ("tilt_classic_descending_20", dict(enhanced=False, spacing=False, tilt=20, inst=(4, 3, 2, 1))),
    ("tilt_classic_permuted_20", dict(enhanced=False, spacing=False, tilt=20, inst=(1, 2, 4, 3), maker="TOSHIBA")),
    ("tilt_classic_ffs_20", dict(enhanced=False, spacing=False, tilt=20, inst=(1, 2, 3, 4), row_x=-1, position="FFS")),
    ("tilt_classic_ffsdescending_20", dict(enhanced=False, spacing=False, tilt=20, inst=(4, 3, 2, 1), row_x=-1, position="FFS")),
    # Unequal spacing without tilt: slice 0 exact, minimax step (worst 2 mm for
    # these positions; the mean would give 3.5), SlicePositions exact.
    ("unequal_classic_0", dict(enhanced=False, spacing=False, tilt=0, inst=(1, 2, 3, 4, 5), zs=[0, 2, 3, 4, 10])),
    ("unequal_classic_descending_0", dict(enhanced=False, spacing=False, tilt=0, inst=(5, 4, 3, 2, 1), zs=[0, 2, 3, 4, 10])),
    # Tilt rounding: the zero-shift slice once lost a row (2026-12-19).
    ("tilt_classic_nospacing_25", dict(enhanced=False, spacing=False, tilt=25)),
    # Shear along the columns: rows cannot be shifted to correct it, so no _Tilt.
    ("tilt_classic_rows_20", dict(enhanced=False, spacing=False, tilt=20, rows_tilted=True)),
    # ... nor _Eq: the pixels still follow the sheared stack, not the scanner transform.
    ("tilt_classic_rows_gap_20", dict(enhanced=False, spacing=False, tilt=20, rows_tilted=True, zs=[0, 2, 6])),
    # In-plane rotation leaves a column shear below half a pixel: _Tilt once rotated the plane to absorb it.
    ("tilt_classic_rot_20", dict(enhanced=False, spacing=False, tilt=20, rot=10)),
]
MINIMAX_WORST = 2.0


failures = 0
with tempfile.TemporaryDirectory() as tmp:
    for number, (name, kw) in enumerate(CASES, start=1):
        src, out = IN / name, Path(tmp, name)
        src.mkdir(parents=True, exist_ok=True)
        out.mkdir()
        write_series(src, number, **kw)
        subprocess.run([EXE, "-z", "n", "-b", "y", "-f", "out", "-o", str(out), str(src)], capture_output=True)
        nii = out / "out.nii"
        if not nii.exists():
            print(f"FAIL {name}: no output")
            failures += 1
            continue
        zs = kw.get("zs")
        col_z, err, first, sp = ipp_error(nii, len(kw.get("inst", (1, 2, 3))), zs)
        ok = (first < 1e-3 and err <= MINIMAX_WORST + 1e-3 and sp < 1e-3) if zs else err < 1e-3
        failures += not ok
        extra = f", slice 0 {first:.6f}, SlicePositions {sp:.6f} mm" if zs else ""
        print(f"{'ok  ' if ok else 'FAIL'} {name}: sform slice column z {col_z:.4f}, max IPP error {err:.6f} mm{extra}")
        if kw.get("rows_tilted"):
            ok = not (set(p.name for p in out.glob("*.nii")) - {"out.nii"})
            failures += not ok
            print(f"{'ok  ' if ok else 'FAIL'} {name}_Tilt: {'skipped' if ok else 'written'}")
        elif kw["tilt"]:  # within int16 rounding
            value_err, slice_err = tilt_error(src, Path(tmp, name + "_grad"))
            ok = value_err <= 1 and slice_err < 1e-3
            failures += not ok
            print(f"{'ok  ' if ok else 'FAIL'} {name}_Tilt: max value error {value_err:.2f} (one row = 10), max slice offset {slice_err:.4f}")

    # Two images at one position (a surview's frames) stack as 4D; each carries
    # its own overlay plane (60xx), which must become one _ROI1 volume per frame,
    # not an empty 3D plane. Bits set per frame: 1 and 2.
    name = "overlay_4d"
    src, out = IN / name, Path(tmp, name)
    src.mkdir(parents=True, exist_ok=True)
    out.mkdir()
    write_series(src, 16, enhanced=False, spacing=False, tilt=0, inst=(1, 2), zs=[0, 0])  # series number fixed: Ref names
    for k, bits in enumerate((b"\x01\x00", b"\x01\x80")):
        f = src / f"{k}.dcm"
        ds = pydicom.dcmread(f)
        ds.add_new((0x6000, 0x0010), "US", 4)  # OverlayRows
        ds.add_new((0x6000, 0x0011), "US", 4)  # OverlayColumns
        ds.add_new((0x6000, 0x0040), "CS", "G")
        ds.add_new((0x6000, 0x0050), "SS", [1, 1])
        ds.add_new((0x6000, 0x0100), "US", 1)
        ds.add_new((0x6000, 0x0102), "US", 0)
        ds.add_new((0x6000, 0x3000), "OW", bits)
        ds.save_as(f, enforce_file_format=True)
    subprocess.run([EXE, "-z", "n", "-f", "out", "-o", str(out), str(src)], capture_output=True)
    roi = out / "out_ROI1.nii"
    b = roi.read_bytes() if roi.exists() else b""
    dims = struct.unpack("<5h", b[40:50]) if b else ()
    counts = [sum(1 for v in b[352 + 16 * t : 352 + 16 * (t + 1)] if v) for t in range(2)] if b else []
    ok = dims[:1] == (4,) and dims[4:5] == (2,) and counts == [1, 2]
    failures += not ok
    print(f"{'ok  ' if ok else 'FAIL'} {name}: _ROI1 dims {dims}, overlay voxels per frame {counts}")
sys.exit(1 if failures else 0)
