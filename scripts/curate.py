#!/usr/bin/env python3
"""Curate tpl-B2K (Black et al. 2001 Baboon MRI/PET template) for TemplateFlow 2.0.

Downloads or reads cached official B2K SPM-format Analyze 7.5 images from
Zenodo record 1228293 (https://doi.org/10.5281/zenodo.1228293, CC-BY-4.0),
verifies SHA-256 checksums, verifies L/R neurologic orientation against
b2k_spm_readme.txt, appendix.html, and SPM big-endian originator (64, 86, 29),
converts to RAS+ NIfTI-1 (.nii.gz) centered at the anterior commissure (AC),
and writes TemplateFlow 2.0 metadata, sidecars, LICENSE, README.md, and CHANGES.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import struct
import tempfile
import urllib.request
import zipfile
from pathlib import Path

import nibabel as nib
import numpy as np

ZENODO_RECORD = "1228293"
ZENODO_BASE = f"https://zenodo.org/records/{ZENODO_RECORD}/files"
SPM_ZIP_NAME = "b2k_spm_images.zip"
SPM_ZIP_SHA256 = "b7f5722b47a978d785e4a8cebcfab35bd687a9b1a62744f0e65a2dde47f5a637"
CC_BY_40_URL = "https://creativecommons.org/licenses/by/4.0/legalcode.txt"

# Verified from b2k_spm_readme.txt ("Neurologic orientation, R on R"),
# appendix.html ("AC falls at (65, 86, 29) in radiologic R->L ANALYZE"),
# and big-endian SPM originator bytes [253:263] = (64, 86, 29) (1-based) ->
# 0-based AC voxel index (63, 85, 28) at 1.0 mm isotropic RAS+.
RAS_AFFINE = np.array(
    [
        [1.0, 0.0, 0.0, -63.0],
        [0.0, 1.0, 0.0, -85.0],
        [0.0, 0.0, 1.0, -28.0],
        [0.0, 0.0, 0.0, 1.0],
    ],
    dtype=np.float64,
)

README_TEXT = """# B2K Baboon MRI and PET Brain Template

## Overview

`tpl-B2K` is the **B2K** stereotaxic neuroimaging template of the adult olive baboon
(*Papio anubis*) built at Washington University School of Medicine (Black et al., 2001;
archived at Zenodo `https://doi.org/10.5281/zenodo.1228293`). It provides a T1-weighted
MPRAGE structural template, an `[15O]water` cerebral blood flow PET template, and two
brain masks aligned to the Davis and Huffman (1968) baboon stereotaxic atlas.

## Construction Summary

- **T1-weighted template (`T1w`):** Spatial average of MPRAGE structural MRI scans from
  9 normal adult olive baboons.
- **Blood-flow PET template (`pet`):** Spatial average of 397 `[15O]water` PET images
  from 7 normal adult olive baboons.
- **Masks:**
  - `desc-brain_mask`: Hand-drawn tight brain mask (`b2ktightmask`, 185,479 voxels,
    185 mL), corresponding to the median brain boundary across subjects.
  - `desc-brainLoose_mask`: Loose registration brain mask (`b2kmask > 0`, 241,739 voxels,
    242 mL) used for automated 12-parameter affine registration.
- **Coordinate system and orientation:** Upstream files are distributed in SPM99
  Analyze 7.5 format (`b2k_spm_images.zip`) using **neurologic orientation** (Right on
  Right, X increasing Left to Right) with big-endian SPM originator `(64, 86, 29)`
  (1-based), placing the center of the anterior commissure (AC) at 0-based voxel
  `(63, 85, 28)`. Conversion to NIfTI-1 explicitly preserves neurologic RAS+ orientation
  (`shape = [128, 128, 64]`, `zooms = [1.0, 1.0, 1.0]` mm, `origin = [-63.0, -85.0, -28.0]`
  mm, `sform == qform`, code `4`), avoiding the default radiological X-flip of generic
  Analyze 7.5 readers.

## Included Files

- `tpl-B2K_res-1_T1w.nii.gz`: Unscaled `int16` T1-weighted MPRAGE average template.
- `tpl-B2K_res-1_pet.nii.gz`: Unscaled `int16` `[15O]water` PET blood flow template.
- `tpl-B2K_res-1_desc-brain_mask.nii.gz`: Unscaled `uint8` tight brain mask (185 mL).
- `tpl-B2K_res-1_desc-brainLoose_mask.nii.gz`: Unscaled `uint8` loose brain mask (242 mL).

## License and Citation

Released under Creative Commons Attribution 4.0 International (`CC-BY-4.0`) on Zenodo
(`https://doi.org/10.5281/zenodo.1228293`).

Please cite:

- Black KJ, Snyder AZ, Koller JM, Gado MH, Perlmutter JS (2001). *Template images for
  nonhuman primate neuroimaging: 1. Baboon.* NeuroImage, 14(3):736-743.
  https://doi.org/10.1006/nimg.2001.0752
- Black KJ, Snyder AZ, Koller JM, Gado MH, Perlmutter JS (2018). *B2K template images
  for neuroimaging in baboon* [Data set]. Zenodo.
  https://doi.org/10.5281/zenodo.1228293
"""

CHANGES_TEXT = """1.0.0 2026-12-14
  - Initial TemplateFlow 2.0.0 curation of the B2K baboon MRI/PET template from
    Zenodo record 1228293 (b2k_spm_images.zip, CC-BY-4.0).
  - Converted SPM Analyze 7.5 neurologic-orientation volumes to RAS+ NIfTI-1 (.nii.gz)
    centered at the anterior commissure (origin [-63, -85, -28] mm) with verified
    big-endian SPM originator (64, 86, 29) and unscaled int16 / uint8 dtypes.
  - Added BIDS 1.11 / TemplateFlow 2.0.0 metadata, sidecars, LICENSE, and README.md.
"""


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def dump_json(obj: dict) -> str:
    return json.dumps(obj, indent=2) + "\n"


def fetch_zip(cache_dir: Path) -> Path:
    local = cache_dir / SPM_ZIP_NAME
    if local.exists() and local.stat().st_size > 1000:
        return local
    local.parent.mkdir(parents=True, exist_ok=True)
    url = f"{ZENODO_BASE}/{SPM_ZIP_NAME}?download=1"
    print(f"Downloading {url} ...")
    tmp = local.with_suffix(".zip.part")
    urllib.request.urlretrieve(url, tmp)
    os.replace(tmp, local)
    return local


def load_license_body(license_text_path: Path | None) -> str:
    if license_text_path is not None and license_text_path.exists():
        return license_text_path.read_text(encoding="utf-8").strip()
    with urllib.request.urlopen(CC_BY_40_URL, timeout=30) as resp:
        return resp.read().decode("utf-8").strip()


def write_nifti(data: np.ndarray, dtype: np.dtype, dst_path: Path) -> None:
    hdr = nib.Nifti1Header()
    hdr.set_data_dtype(dtype)
    hdr.set_xyzt_units(xyz="mm", t="sec")
    hdr.set_slope_inter(np.nan, np.nan)
    img = nib.Nifti1Image(data.astype(dtype), RAS_AFFINE.copy(), hdr)
    img.header.set_sform(RAS_AFFINE, 4)
    img.header.set_qform(RAS_AFFINE, 4)
    img.to_filename(dst_path)


def curate(out_dir: Path, cache_dir: Path, license_text_path: Path | None) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    zip_path = fetch_zip(cache_dir)
    actual_sha = sha256_file(zip_path)
    if actual_sha != SPM_ZIP_SHA256:
        raise RuntimeError(
            f"SHA-256 mismatch for {SPM_ZIP_NAME}: expected {SPM_ZIP_SHA256}, got {actual_sha}"
        )

    with tempfile.TemporaryDirectory(prefix="b2k_extract_") as work:
        work_dir = Path(work)
        with zipfile.ZipFile(zip_path) as zf:
            zf.extractall(work_dir)

        # Verify big-endian SPM originator = (64, 86, 29) on every header
        for stem in ("b2k", "b2kf", "b2kmask", "b2ktightmask"):
            raw_hdr = (work_dir / f"{stem}.hdr").read_bytes()
            orig = struct.unpack(">5h", raw_hdr[253:263])[:3]
            if orig != (64, 86, 29):
                raise RuntimeError(f"Unexpected SPM originator in {stem}.hdr: {orig}")

        # Load neurologic-orientation arrays directly (do NOT flip X; SPM99 file is R-on-R)
        t1_data = np.asanyarray(nib.load(work_dir / "b2k.hdr").dataobj).squeeze()
        pet_data = np.asanyarray(nib.load(work_dir / "b2kf.hdr").dataobj).squeeze()
        tight_data = np.asanyarray(nib.load(work_dir / "b2ktightmask.hdr").dataobj).squeeze()
        loose_raw = np.asanyarray(nib.load(work_dir / "b2kmask.hdr").dataobj).squeeze()

        if t1_data.shape != (128, 128, 64):
            raise RuntimeError(f"Unexpected B2K shape: {t1_data.shape}")
        if not np.all(np.mod(t1_data, 1) == 0) or not np.all(np.mod(pet_data, 1) == 0):
            raise RuntimeError("Expected integer voxel values in b2k and b2kf")

        tight_mask = (tight_data > 0).astype(np.uint8)
        loose_mask = (loose_raw > 0).astype(np.uint8)
        if int(tight_mask.sum()) != 185479:
            raise RuntimeError(f"Unexpected tight mask voxel count: {int(tight_mask.sum())}")

        write_nifti(t1_data, np.dtype(np.int16), out_dir / "tpl-B2K_res-1_T1w.nii.gz")
        write_nifti(pet_data, np.dtype(np.int16), out_dir / "tpl-B2K_res-1_pet.nii.gz")
        write_nifti(tight_mask, np.dtype(np.uint8), out_dir / "tpl-B2K_res-1_desc-brain_mask.nii.gz")
        write_nifti(
            loose_mask, np.dtype(np.uint8), out_dir / "tpl-B2K_res-1_desc-brainLoose_mask.nii.gz"
        )

    common = {
        "SourceArchive": SPM_ZIP_NAME,
        "SourceURL": f"{ZENODO_BASE}/{SPM_ZIP_NAME}?download=1",
        "SourceArchiveSHA256": SPM_ZIP_SHA256,
        "CoordinateSystem": (
            "RAS+ centered at the anterior commissure (AC at 0-based voxel [63, 85, 28], "
            "origin [-63.0, -85.0, -28.0] mm), aligned to Davis & Huffman (1968)."
        ),
        "Orientation": (
            "RAS+ preserved verbatim from SPM99 neurologic-orientation (R-on-R) Analyze 7.5 "
            "source volume (verified against b2k_spm_readme.txt and big-endian SPM originator "
            "(64, 86, 29))."
        ),
    }

    sidecars = {
        "tpl-B2K_res-1_T1w.json": {
            "Description": (
                "B2K T1-weighted MPRAGE baboon brain template averaged from 9 normal adult "
                "olive baboons (Papio anubis)."
            ),
            "SourceFile": "b2k.hdr/.img",
            "SkullStripped": False,
            **common,
        },
        "tpl-B2K_res-1_pet.json": {
            "Description": (
                "B2K [15O]water PET cerebral blood flow baboon template averaged from 397 "
                "scans in 7 normal adult olive baboons (Papio anubis)."
            ),
            "SourceFile": "b2kf.hdr/.img",
            "TracerName": "[15O]water",
            **common,
        },
        "tpl-B2K_res-1_desc-brain_mask.json": {
            "Description": (
                "Tight hand-drawn brain mask (b2ktightmask, 185,479 voxels, 185 mL) "
                "defining the median edge of the brain across template subjects."
            ),
            "SourceFile": "b2ktightmask.hdr/.img",
            **common,
        },
        "tpl-B2K_res-1_desc-brainLoose_mask.json": {
            "Description": (
                "Loose brain mask derived as b2kmask > 0 (241,739 voxels, 242 mL), "
                "per b2k_spm_readme.txt, used for automated 12-parameter affine registration."
            ),
            "SourceFile": "b2kmask.hdr/.img",
            "DerivationRule": "b2kmask > 0 (uint8, unscaled)",
            **common,
        },
    }
    for name, content in sidecars.items():
        (out_dir / name).write_text(dump_json(content), encoding="utf-8")

    template_desc = {
        "Identifier": "B2K",
        "Name": "B2K Template Images for Neuroimaging in Baboon",
        "Description": (
            "Stereotaxic T1-weighted MRI and [15O]water PET blood-flow brain template "
            "for the adult olive baboon (Papio anubis) aligned to the Davis and Huffman "
            "(1968) atlas."
        ),
        "Authors": [
            "Black KJ",
            "Snyder AZ",
            "Koller JM",
            "Gado MH",
            "Perlmutter JS",
        ],
        "License": "CC-BY-4.0",
        "Species": "Papio anubis",
        "ReferencesAndLinks": [
            "https://doi.org/10.1006/nimg.2001.0752",
            "https://doi.org/10.5281/zenodo.1228293",
        ],
        "HowToAcknowledge": (
            "Please cite Black et al. (2001), NeuroImage 14(3):736-743 "
            "(https://doi.org/10.1006/nimg.2001.0752) and Zenodo record 1228293 "
            "(https://doi.org/10.5281/zenodo.1228293)."
        ),
        "BIDSVersion": "1.11.0",
        "TemplateFlowVersion": "2.0.0",
        "res": {
            "1": {
                "zooms": [1.0, 1.0, 1.0],
                "shape": [128, 128, 64],
                "origin": [-63.0, -85.0, -28.0],
            }
        },
    }
    (out_dir / "template_description.json").write_text(
        dump_json(template_desc), encoding="utf-8"
    )

    license_body = load_license_body(license_text_path)
    license_text = (
        "SPDX-License-Identifier: CC-BY-4.0\n\n"
        "Copyright (c) 2000-2018 Kevin J. Black, Abraham Z. Snyder, Jonathan M. Koller, "
        "Mokhtar H. Gado, Joel S. Perlmutter.\n"
        "Zenodo record 1228293 (https://doi.org/10.5281/zenodo.1228293), CC-BY-4.0.\n\n"
        f"{license_body}\n"
    )
    (out_dir / "LICENSE").write_text(license_text, encoding="utf-8")
    (out_dir / "README.md").write_text(README_TEXT.lstrip(), encoding="utf-8")
    (out_dir / "CHANGES").write_text(CHANGES_TEXT.lstrip(), encoding="utf-8")
    print(f"Curated tpl-B2K cleanly into {out_dir}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path(__file__).resolve().parent.parent,
        help="Target tpl-B2K directory.",
    )
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=None,
        help="Directory holding cached b2k_spm_images.zip (downloads if absent).",
    )
    parser.add_argument(
        "--license-text",
        type=Path,
        default=None,
        help="Optional local path to verbatim CC-BY-4.0.txt legal text.",
    )
    args = parser.parse_args()

    if args.cache_dir is not None:
        curate(args.out_dir, args.cache_dir, args.license_text)
    else:
        with tempfile.TemporaryDirectory(prefix="b2k_") as tmpdir:
            curate(args.out_dir, Path(tmpdir), args.license_text)


if __name__ == "__main__":
    main()
