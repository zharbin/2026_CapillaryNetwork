# 2026_CapillaryNetwork

Capillary network generation framework for estimating **volumetric capillary density** from **histological %CD31+** measurements.

**Publication:**
Harbin Z, Fisher C, Morrison RA, Gomez H, Voytik-Harbin S, Buganza Tepole A.
*Capillary Network Generation Framework for Estimating Volumetric Capillary Density from Histological Vascular Measurements.*

---

## What the code does

Given the %CD31+ measured on one 500 × 500 µm histology cross-section, the framework:

1. grows a random 3D capillary network inside a 500 µm cube (representative volume element, RVE), using
   - branch order and segment length distributions from published microCT data (refs. 19, 20)
   - capillary diameter and wall thickness distributions measured from our histology (paper Fig. 2)
2. cuts a 4 µm virtual histology slice through the centre of the cube after each new branch structure
3. keeps adding branches until the slice's simulated %CD31+ matches the measured value (within 1%)
4. reports **volumetric capillary density** = number of capillaries / RVE volume (capillaries per mm³)
5. repeats this for 50 independent networks and reports mean ± SD

See paper Sec. 2.2 and Fig. 1 for details.

## Quick start

```bash
git clone https://github.com/zharbin/2026_CapillaryNetwork.git
cd 2026_CapillaryNetwork
pip install -r requirements.txt
jupyter notebook notebooks/01_Example_Capillary_Network.ipynb
```

There are two notebooks, both saved with their outputs so they can be read without running anything:

- **`01_Example_Capillary_Network.ipynb`** (Table 1, Fig. 4): runs one cross-section (week 4, %CD31+ = 1.4082%) from start to finish in about 1 minute. It shows the input data, the settings to change, the outputs, the 3D network and virtual histology slice, and a comparison with the published result for the same cross-section.
- **`02_microCT_Validation.ipynb`** (Sec. 3.2, Fig. 3): generates 50 networks in the cylindrical wound domain of ref. 20 with ≈ 11,660 branches and compares total branch junctions and total branch length with the microCT data (Fig. 3B). Runtime about 1–2 minutes.
- **`03_RVE_Size_Convergence.ipynb`**: the same target %CD31+ (2%, week-16 morphology) run in 250, 500 and 1000 µm RVEs, with a summary table, density vs. RVE size, and side-by-side networks and slices. Runtime about 5 minutes.

Tested with Python 3.13, numpy 2.5, networkx 3.7, matplotlib 3.11, pandas 3.0.

## Repository contents

```
├── README.md
├── requirements.txt
├── capillary_network.py          Framework code (commented; same algorithm as the paper)
├── notebooks/
│   ├── 01_Example_Capillary_Network.ipynb   Worked example: %CD31+ → volumetric density (start here)
│   ├── 02_microCT_Validation.ipynb          microCT validation of network architecture (Fig. 3)
│   └── 03_RVE_Size_Convergence.ipynb        Density vs. RVE size (250, 500, 1000 µm)
├── data/
│   ├── cd31_percent_by_cross_section.csv            Input: measured %CD31+ per cross-section
│   ├── cd31_percent_summary.csv                     Input summary (Table 1, %CD31+ column)
│   ├── network_input_distributions.csv              Input: branch order, length, diameter, wall thickness
│   ├── published_simulation_results_by_cross_section.csv   Outputs reported in the paper
│   └── microct_validation_reference.csv             microCT values from ref. 20 + simulated values (Fig. 3B)
└── original/
    ├── Capillary Network Histology Code.py          Original histology script as used for the paper
    └── Capillary Network Validation Code.py         Original microCT validation script (Fig. 3)
```

## Running your own case

In the notebook (Section 2), or directly in Python:

```python
import capillary_network as cn

res = cn.run_simulations(
    target_cd31=1.4082,   # measured %CD31+ of the cross-section (%)
    timepoint=4,          # 0 = healthy, 4 = week 4, 16 = week 16 (selects Fig. 2 distributions)
    n_networks=50,        # independent networks (paper: 50)
    seed=2026,            # optional, for a repeatable run
)
print(res['mean_density'], res['sd_density'])     # capillaries / mm^3
```

| Parameter | Meaning | Paper value |
|---|---|---|
| `target_cd31` | measured %CD31+ of one cross-section | from `data/cd31_percent_by_cross_section.csv` |
| `timepoint` | which diameter/wall-thickness distributions to use | 0 (healthy adipose and glandular), 4, 16 |
| `n_networks` | networks per cross-section | 50 |
| `cube_length` | RVE side length (µm) | 500 |
| `slice_thickness` | histology section thickness (µm) | 4 |
| `slice_z` | z-position of virtual slice (µm) | 250 (RVE centre) |
| `tolerance` | relative %CD31+ convergence tolerance | 0.01 (1%) |
| `seed` | random seed | none (random) |

The input distributions are defined at the top of `capillary_network.py`, with their sources, and are also listed in `data/network_input_distributions.csv`.

## Where each result in the paper comes from

| Paper result | Data | How to reproduce |
|---|---|---|
| Table 1: %CD31+ | `data/cd31_percent_by_cross_section.csv` | summary in `data/cd31_percent_summary.csv` |
| Table 1: capillary density | same | run `run_simulations` for every cross-section (notebook Section 6b; ~3 h). Published per-cross-section outputs: `data/published_simulation_results_by_cross_section.csv` |
| Fig. 4: example networks and slices | one %CD31+ value | notebook Sections 3–4 |
| Capillary counts in the slice (Sec. 3.3) | same | `capillaries_in_slice` output of `run_simulations` |
| RVE size convergence | — | `03_RVE_Size_Convergence.ipynb`: change `CUBE_SIZES`, `TARGET_CD31`, `TIMEPOINT` |
| Fig. 3: microCT validation | ref. 20 | `02_microCT_Validation.ipynb` (`generate_validation_network`): cylindrical domain (8 mm × 2.7 mm), fixed ≈ 11,660 branches, full ref. 20 branch-length distribution |

Histology image processing (%CD31+ quantification in ImageJ) is described step by step in Appendix A of the paper.

## Data dictionary

**`cd31_percent_by_cross_section.csv`**: one row per 500 × 500 µm histology cross-section (25 per section, 2 sections per condition)

| Column | Description |
|---|---|
| `condition` | Healthy - Adipose, Healthy - Glandular, Week 1, Week 4, Week 16 (post-surgery) |
| `timepoint_for_morphology` | value to pass as `timepoint` (0 = healthy) |
| `histology_section` | animal ID and section label |
| `cross_section` | cross-section number within the section (1–25) |
| `percent_cd31` | %CD31+ = CD31-positive area / tissue area × 100. Week 1 is set to 0: the cavity was filled by seroma/hematoma with no identifiable capillaries (paper Sec. 3.3) |

**`network_input_distributions.csv`**: histograms used for sampling. A bin is chosen with probability proportional to `count`, and a value is then drawn uniformly between `bin_min` and `bin_max`.

| Column | Description |
|---|---|
| `quantity` | `branch_order`, `branch_length_um`, `min_feret_diameter_um`, `wall_thickness_um` |
| `source` | literature reference or this study |
| `timepoint` | healthy / week 4 / week 16, or `all` |
| `bin_min`, `bin_max`, `count` | histogram bin edges and counts |

**`published_simulation_results_by_cross_section.csv`**: simulation outputs reported in the paper, 50 networks per cross-section

| Column | Description |
|---|---|
| `percent_cd31` | target (measured) %CD31+ |
| `sim_mean_percent_cd31` | mean simulated %CD31+ of the virtual slices |
| `sim_mean_capillaries_in_slice`, `sim_sd_capillaries_in_slice` | capillaries appearing in the virtual slice |
| `sim_mean_density_cap_per_mm3`, `sim_sd_density_cap_per_mm3` | volumetric capillary density (capillaries/mm³) |

The Table 1 density is the mean ± SD over all simulated networks in a condition (50 cross-sections × 50 networks).

## Note on reproducibility

Network generation is stochastic. Rerunning the code gives results within the reported mean ± SD, not identical values. For example, the notebook's run for cross-section `3235_R1A` #13 gives 4002 ± 1058 capillaries/mm³ against the published 3995 ± 1095. Passing a `seed` makes a run exactly repeatable. `capillary_network.py` and the original scripts in `original/` produce identical networks for the same seed.

## Contact

Adrian Buganza Tepole (corresponding author), abuganza@purdue.edu
Zachary Harbin, harbinz@purdue.edu
