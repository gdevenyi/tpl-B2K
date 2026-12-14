# B2K Baboon MRI and PET Brain Template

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
