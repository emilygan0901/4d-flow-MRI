# 4D Flow MRI Analysis Pipeline for the Thoracic Aorta

An automated, validated pipeline for cardiac 4D Flow MRI of the thoracic aorta, developed for a study of aortic haemodynamics in Loeys-Dietz syndrome (LDS).

The pipeline corrects and segments 4D Flow MRI scans, samples the velocity field on 20 planes along the aortic centreline, and measures established haemodynamic parameters such as flow, flow reversal, in-plane rotational flow and pulse wave velocity. The same planes feed a compact convolutional autoencoder, with principal component analysis (PCA) as a linear baseline, which learns features of the time-resolved velocity field without labels.

Every processing step was validated before any study data were used, on digital phantoms with analytic ground truth, on public clinical scans with independent reference measurements, and on synthetic aortas with known geometry, flow and acquisition.

> **No patient data are stored in this repository.** All study scans, and everything derived from them, are processed only inside the Imperial College Secure Enclave, which has no internet access. The `.gitignore` blocks imaging, mask, feature and table formats. The only data used here are digital phantoms, synthetic aortas and public clinical scans released under CC BY 4.0.

## Contents

- [Repository structure](#repository-structure)
- [Installation](#installation)
- [Processing pipeline](#processing-pipeline)
- [Validation results](#validation-results)
- [Reproducing the results](#reproducing-the-results)
- [Figures](#figures)
- [Settings policy](#settings-policy)
- [Limitations](#limitations)
- [Author](#author)
- [How to cite](#how-to-cite)
- [Acknowledgements](#acknowledgements)
- [Licence](#licence)

## Repository structure

| Path | Contents |
|---|---|
| [`config/pipeline_config.yaml`](config/pipeline_config.yaml) | Locked processing settings (v1.0), the phantom evidence for each choice, and the change log |
| [`pipeline/planes.py`](pipeline/planes.py) | Parallel-transport centreline frames and 16 × 32 polar sampling of each analysis plane |
| [`pipeline/timing.py`](pipeline/timing.py) | Normalisation to 20 cardiac phases and PWV by arrival-time regression |
| [`validation/phantom/`](validation/phantom) | Ten digital phantom tests of the processing steps |
| [`validation/clinical/`](validation/clinical) | Dry run on the public SlicerHeart clinical scans and comparison with Circle cvi42 |
| [`validation/results/`](validation/results) | Summary results of every test (JSON, numbers only) |
| [`validation/record_versions.py`](validation/record_versions.py) | Writes the 3D Slicer, Python and package versions into the config |
| [`synthetic/`](synthetic) | Synthetic 4D Flow aortas, the autoencoder and PCA baseline, and their evaluation |
| [`figures/`](figures) | Scripts and outputs of the validation figures |
| [`figures/matlab/`](figures/matlab) | MATLAB (or GNU Octave) versions of the validation figures, with their result tables |

## Installation

Developed with Python 3.12 on Windows 11. A GPU is not required.

```bash
git clone https://github.com/emilygan0901/4d-flow-MRI.git
cd 4d-flow-MRI
python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

The processing functions come from [`slicerheart_4dflow`](https://github.com/JolleyLab/slicerheart_4dflow) 0.5.2, which runs as a plain Python library. 3D Slicer (5.12.4 was used) is needed only to view cases interactively (`validation/clinical/open_case_in_slicer.py`) and to record versions inside Slicer. MATLAB or GNU Octave 8 or later is needed only for the MATLAB figure versions.

## Processing pipeline

Every subject is processed with the same locked settings. Each choice was fixed from the phantom tests before any study data were seen.

| Step | Method | Setting | Evidence |
|---|---|---|---|
| Velocity encoding check | Divergence ratio and expected cranial flow in the ascending aorta | `encoding_check`, `expected_flow_sign` | Test 1 |
| Background phase correction | Wrap-around rejection with M-estimate sample consensus (WAR+MSAC), 2nd-order polynomial | Library default | Background test |
| Phase unwrapping | Laplacian, then temporal | Up to 3 wraps, applied to all subjects | Unwrapping test |
| Angiogram | Phase-contrast MRA, `sqrt(mean_t mag² ‖v‖²)` | Segmentation and QC only | – |
| Segmentation | TotalSegmentator MRI, manual correction in ITK-SNAP, nnU-Net as fallback | Include the wall voxel when uncertain | Test 6 |
| Centreline and planes | VMTK centreline, parallel-transport frame | 20 planes (8 ascending, 4 arch, 8 descending) | Tests 2, 3 |
| Plane sampling | Polar grid normalised to lumen radius | 16 radii × 32 angles, axial, radial and circumferential components | Test 3 |
| Cardiac phase | Fourier resampling over the RR interval (linear if gating is prospective) | 20 phases | Test 4 |
| PWV | Intersecting-tangent foot, regression of arrival time on centreline distance | All 20 planes | Test 5 |
| WSS | Quadratic wall fit, viscosity 3.5 mPa·s | Relative comparisons only | WSS test, test 7 |
| Feature learning | Convolutional autoencoder (258,276 parameters, 8 latent features), PCA with 8 components as baseline | One plane at a time, features averaged per subject | Synthetic test |

The autoencoder takes 60 channels per plane (20 phases × 3 velocity components) on the 16 × 32 polar grid. Its convolutions wrap around the vessel circumference, and the loss is the mean squared error over lumen points only.

## Validation results

### 1. Digital phantoms

The tests use the analytic digital phantoms of `slicerheart_4dflow` 0.5.2. They are numerical phantoms, not scanned physical phantoms.

| Test | Phantom | Result | Pass rule |
|---|---|---|---|
| Background phase correction, 5 methods | Chest, 5 seeds | Residual static-tissue velocity 15.16 mm/s uncorrected, 0.23 mm/s with WAR+MSAC (WRLS 0.21, MSAC 0.43, ARTO 0.46, OLS 0.89) | WAR+MSAC chosen. It is within seed SD of WRLS and also rejects wrap-around |
| Phase unwrapping | Womersley tube, radius 12 mm, 2.5 mm voxels, SNR 1.8, 5 seeds | VENC 600 mm/s with 9.7% of voxels wrapped. Stroke volume error −41.7% raw, −1.0% after unwrapping | **Pass** |
| WSS against voxel size | Womersley and steady tubes, noise free | Peak WSS error −12% at 0.5 mm, −39% at 1 mm, −59% at 2 mm, −65% at 2.5 mm | Bias quantified |
| 1. Encoding axes and sign | Stenosis, 6 known swaps and flips, 3 seeds | 21 of 21 corrupted inputs recovered | **Pass** |
| 2. Flow conservation | 30% stenosis at 2.5 mm, SNR 12, 13 planes, 5 seeds, plus bifurcation | Net flow within 3.6% at every plane (SD between planes 1.2%). Bifurcation split 0.600 (true 0.600) | < 5%: **pass** |
| 3a. Polar sampling | Poiseuille tube oblique to the grid | At 2.5 mm and SNR 12, profile RMSE 2.7% of peak, in-plane 0.4%, flow −0.5% | < 2%: **pass** |
| 3b. Local frame | Aorta-like centreline, 305 mm, 0.3 mm jitter | Parallel transport orthonormal to 1e−16 with no flips. Frenet frame flipped 88 times | **Pass** (Frenet rejected) |
| 4. 20-phase resampling | 15–40 frames, RR 600–1000 ms, 50 repeats | Mean flow within 0.1%. Peak flow −1% to −12% with linear interpolation, within 0.3% with Fourier | **Pass** |
| 5. PWV timing | Known delay over 250 mm, 20 planes, 20–40 frames, 3% noise, 200 repeats | Median bias within ±4%. Interquartile range 11–12% at 4 m/s and 34–43% at 12 m/s. Regression roughly halves the spread of the two-plane method | Bias < 10%: **pass** |
| 6. Mask sensitivity | Womersley tube, mask eroded or dilated by one voxel | Eroded −14.8% flow, dilated +2.7% flow | Reported. Under-segmentation is the costly error |
| 7. Divergence-free filter | Same tube, three filters | Velocity noise down 18% with `fdm`, but WSS error stays −62% to −65% with every filter | Not adopted |

<p align="center"><img src="figures/Figure_phantom_validation_matlab.png" width="85%" alt="Phantom validation figure"></p>

*Phantom validation. (A) Residual static-tissue velocity after each background correction. (B) Flow in an aliased pulsatile tube before and after unwrapping. (C) WSS error against voxel size. (D) Estimated against true PWV for two-plane and 20-plane estimates.*

### 2. Public clinical scans

`validation/clinical/dry_run.py` applies the locked settings, unchanged, to the 15 anonymised clinical scans released with `slicerheart_4dflow` under CC BY 4.0. These are paediatric and congenital cases (Siemens Avanto fit, 1.4–1.8 mm voxels, 12–30 frames) and are not study data. Aortic net flow is compared with measurements made independently in Circle cvi42 by the dataset authors.

| Check | Result |
|---|---|
| Cases processed | 15 of 15, median 10 s per case (maximum 20 s) |
| Velocity encoding consistent | 15 of 15 |
| Gating coverage of the RR interval | 99–101% (retrospective), so Fourier phase normalisation applies |
| Net flow against cvi42, locked settings (29 planes) | Bias −0.7 mL per beat (−2.6%), 95% limits of agreement −4.8 to +3.5 mL |
| Net flow against cvi42, SlicerHeart's own outputs | Bias −1.0 mL, limits −4.5 to +2.4 mL |
| Net flow against cvi42, no background correction | Bias +0.1 mL, limits −8.0 to +8.2 mL |
| Flow conservation between neighbouring planes | Median spread 12.1% (maximum 63%), above the 5% consensus tolerance |
| Polar grid flow against plane flow | Bias −8.3%, smaller in large vessels (−2.6% median above 8 mm radius) |

Background correction halves the limits of agreement. Agreement improves with vessel size, and adult aortas (radius about 12–20 mm) are larger than any vessel in these scans. The median 12% spread between neighbouring planes in these small paediatric vessels exceeds the 5% consensus tolerance. Flow outcomes are measured with `plane_flow`. The polar grid, which assumes a circular lumen of equal area, is used only as the autoencoder input.

<p align="center"><img src="figures/Figure_clinical_agreement_matlab.png" width="85%" alt="Bland-Altman agreement with cvi42"></p>

*Bland–Altman comparison of aortic net flow from this pipeline and from Circle cvi42 in 29 planes, (A) with WAR+MSAC background correction and (B) without.*

### 3. Synthetic aortas

The synthetic test asks whether the learned features reflect flow rather than geometry or acquisition, which cannot be answered on patient data. `synthetic/generator3d.py` builds 300 full 4D Flow volumes of aorta-like vessels in which geometry (ascending dilation, arch shape), haemodynamics (helicity, jet eccentricity, flow reversal, peak flow) and acquisition (voxel size, frames, VENC, SNR, background offset) are varied independently. A further 40 flow configurations are each acquired four times with different settings to test invariance. Every case passes through the same plane sampling as study data. The autoencoder and PCA are cross-fitted in 5 folds by case, with 3 training seeds.

| Check | Autoencoder | PCA |
|---|---|---|
| Held-out reconstruction error (MSE) | 5.67 × 10⁻⁴ | 5.38 × 10⁻⁴ |
| Helicity recovered beyond geometry (cross-validated R²) | 0.85 | 0.86 |
| Peak velocity recovered beyond geometry (R²) | 0.87 | 0.85 |
| Flow reversal recovered beyond geometry (R²) | −0.25 | 0.13 |
| Acquisition settings recovered (R²) | ≤ 0 for all five | ≤ 0 for all five |
| Share of feature variance due to acquisition, mean (largest feature) | 5.5% (15.6%) | 7.6% (42.3%) |
| Reproducibility across seeds, median r (minimum) | 0.93 (0.88) | 1.00 (1.00) |
| Planted cohorts of 21 versus 12, false-positive rate with dilation only | 5.7% | 4.5% |
| Detection rate, helicity difference d = 0.85 | 31% | 29% |
| Detection rate, helicity difference d = 1.52 | 65% | 71% |

Detection rates come from 1,000 resampled cohorts per scenario, with rank regression adjusted for lumen radius and Benjamini–Hochberg correction over the 8 features. The learned features capture haemodynamics rather than acquisition and are stable across seeds. They partly encode diameter through flow speed, so diameter adjustment is required. Near-wall flow reversal is poorly captured by either feature set, so it is better measured directly. The autoencoder shows no clear advantage over PCA, and with 21 versus 12 cases only large group differences are detectable.

<p align="center"><img src="figures/Figure_synthetic_recovery_matlab.png" width="85%" alt="Synthetic feature recovery"></p>

*Synthetic test. (A) Variance of each known factor explained by the learned features. (B) Proportion of 1,000 planted cohorts of 21 versus 12 in which a difference was detected, against the planted helicity difference.*

## Reproducing the results

Run from the repository root. Results are written to `validation/results/` and `synthetic/results/`.

```bash
# Digital phantoms
python validation/phantom/background_correction.py
python validation/phantom/unwrapping_flow_wss.py
python validation/phantom/wss_voxel_size.py
python validation/phantom/test1_encoding_sign.py
python validation/phantom/test2_flow_conservation.py
python validation/phantom/test3_plane_sampling.py
python validation/phantom/test4_temporal_resampling.py
python validation/phantom/test5_pwv_timing.py         # about 3 minutes
python validation/phantom/test6_mask_sensitivity.py
python validation/phantom/test7_divergence_free_wss.py

# Public clinical scans (downloads about 4 GB on first use)
python validation/clinical/dry_run.py
python validation/clinical/summarise_dry_run.py

# Synthetic aortas
python synthetic/build_dataset.py --n 300 --m 40 --k 4
python synthetic/train_features.py
python synthetic/evaluate.py
```

## Figures

| Figure | Script | Output |
|---|---|---|
| Phantom validation | `figures/make_phantom_figures.py` (MATLAB version `figures/matlab/Figure_phantom_validation.m`) | `figures/Figure_phantom_validation.*` |
| Parallel-transport against Frenet frames | `figures/make_phantom_figures.py` | `figures/Figure_frame_comparison.*` |
| Agreement with Circle cvi42 on public scans | `figures/make_dry_run_figure.py` (MATLAB version `figures/matlab/Figure_clinical_agreement.m`) | `figures/Figure_clinical_agreement.*` |
| Example public case (flow curves, peak-systolic speed, pathlines) | `validation/clinical/save_case_figure.py` | `figures/clinical_Patient0007/` |
| Synthetic feature recovery and planted cohorts | `synthetic/plot_results.py` (MATLAB version `figures/matlab/Figure_synthetic_recovery.m`) | `synthetic/results/Figure_synthetic_recovery.*` |

For the MATLAB figures, first write the result tables with `python figures/matlab/export_csv.py`, then run the scripts in MATLAB or Octave (see [`figures/matlab/README.md`](figures/matlab/README.md)).

## Settings policy

The settings in `config/pipeline_config.yaml` were fixed from the phantom results before any study data were processed, and are never tuned on LDS data. They are applied unchanged to every subject. Any later change is entered in the change log at the end of the file with its date and reason, and all subjects are re-processed. Software versions are recorded automatically by `validation/record_versions.py`, and the versions used inside the Secure Enclave will be recorded there.

## Limitations

- **WSS.** At clinical voxel sizes WSS is underestimated by up to 65%, and no filter removes this bias, so absolute WSS values should not be compared with other software or studies.
- **PWV.** PWV is unbiased, but at 12 m/s the transit time over the aorta is about one frame, so individual values in stiff aortas are imprecise.
- **Phantoms.** The phantoms are numerical. They do not reproduce respiratory motion, irregular anatomy or a specific scanner.
- **Public scans.** The public scans are paediatric and congenital, from a different scanner, with vessels smaller than adult aortas.
- **Synthetic flows.** The synthetic flows are simplified analytical fields. They show that the method can separate flow from geometry and acquisition under controlled conditions, not that it will do so in LDS.
- **Sample size.** With groups of 21 and 12, only large differences (about one standard deviation) are detectable.

## Author

**Emily Gan**, Department of Bioengineering, Imperial College London.
Questions and issues can be raised through [GitHub Issues](https://github.com/emilygan0901/4d-flow-MRI/issues).

## How to cite

If you use this code, please cite:

> Gan E. *Deep learning analysis of cardiac 4D Flow MRI in patients with Loeys-Dietz syndrome.* Final year project, Department of Bioengineering, Imperial College London; 2027. https://github.com/emilygan0901/4d-flow-MRI

Citation metadata are also given in [`CITATION.cff`](CITATION.cff). Please also cite the tools and data this work builds on:

- Lasso A, Iacovella J, Pinter C, *et al.* Open-source framework for the visualization, quantification, and analysis of 4D flow and high-dimensional magnetic resonance images. arXiv:2610.38948. 2026. (`slicerheart_4dflow` and the public clinical scans)
- Lasso A, Herz C, Nam H, *et al.* SlicerHeart: an open-source computing platform for cardiac image analysis and modeling. *Front Cardiovasc Med.* 2022;9:886549.
- Bissell MM, Raimondi F, Ait Ali L, *et al.* 4D Flow cardiovascular magnetic resonance consensus statement: 2023 update. *J Cardiovasc Magn Reson.* 2023;25:40.

## Acknowledgements

- **Processing library and public scans.** The processing functions and the public clinical test scans come from the [SlicerHeart](https://github.com/SlicerHeart/SlicerHeart) project and [`slicerheart_4dflow`](https://github.com/JolleyLab/slicerheart_4dflow). The scans are used under the CC BY 4.0 licence.
- **Other open-source software.** The project also uses 3D Slicer, VMTK, TotalSegmentator, nnU-Net, ITK-SNAP, PyTorch, scikit-learn, NumPy and SciPy.
- **Computing.** The study data are processed in the Imperial College Secure Enclave.

## Licence

No licence has been added yet. Until one is, all rights are reserved by the author, so please get in touch before reusing the code. The public clinical scans and `slicerheart_4dflow` remain under their own licences (CC BY 4.0 and MIT).
