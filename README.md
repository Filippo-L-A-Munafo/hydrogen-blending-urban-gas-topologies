# Numerical Study of Hydrogen Blending in Real Urban Gas Distribution Networks

[![License: MIT](https://img.shields.io/badge/Code%20License-MIT-blue.svg)](LICENSE)
[![Data License: CC BY 4.0](https://img.shields.io/badge/Data%20License-CC%20BY%204.0-lightgrey.svg)](LICENSE)

Reproducibility package (sanitized network datasets, ARERA seasonal load profiles, thermodynamic scripts, quasi-dynamic `GasNetSim` simulations, and `Pandapipes` ASME V&V 20 cross-validation) accompanying the manuscript:

> **Numerical Study of Hydrogen Blending in Real Urban Gas Distribution Networks: Effects of Topology, Elevation, and Seasonal Demand**  
> **Authors:** Filippo Luca Alberto Munafò\*, Ben Alex Baby, Marco Beccali, Marco Ferraro  
> **Target Journal:** *International Journal of Hydrogen Energy* (Elsevier)  
> **Corresponding Author:** F.L.A. Munafò (`filippolucaalberto.munafo@unipa.it`)

---

## 1. Overview

This repository provides all sanitized topological graphs, pipeline physical attributes, anonymized local spatial layouts, seasonal 24-hour ARERA demand profiles (96 hours total across Winter, Spring, Summer, and Autumn), and executable Python scripts required to reproduce the thermodynamic, hydraulic, and multi-solver verification results reported in the manuscript across two contrasting real-world medium-pressure (300 mbarg) urban distribution sub-networks in Palermo, Italy:

- **Region 1 (Radial Tree):** 19 nodes, 17 steel L245 pipelines (0.74 km), 59 consumers, steep hilly terrain (`+40.59 m` elevation rise from `140.96 m` to `181.55 m` a.s.l.).
- **Region 2 (Meshed Superblock Ring):** 50 nodes, 49 steel/ductile iron pipelines (1.77 km), 136 consumers, flat coastal terrain (`8.64 m` elevation span from `10.07 m` to `18.71 m` a.s.l.).

### Key Findings Reproduced
- **Statutory Blending Limit (Table 1):** GERG-2008 EOS confirms that relative gas density ($d \ge 0.555$, MISE 18/05/2018 & UNI EN ISO 13686) caps blending at **13.92% vol. $\text{H}_2$** ($d = 0.5639$, $\text{HHV} = 38.07\text{ MJ/Sm}^3$, $WI = 50.70\text{ MJ/Sm}^3$).
- **Quasi-Dynamic Seasonal Hydraulics (Table 2):** 96-hour ARERA simulations across 4 seasons at 0% NG vs. 13.92% $\text{H}_2$ reproduce volumetric flow expansion (~7.7%), velocity safety margins ($<1.73\text{ m/s}$), altitudinal hydrostatic chimney relief (up to $38.5\text{ Pa}$), seasonal hydrogen demand skewness ($9.4:1$), and $\text{CO}_2$ abatement ($1.48$ and $3.82\text{ t/year}$).
- **Multi-Solver Cross-Validation (Table 3):** ASME V&V 20 benchmarking between `GasNetSim` and `Pandapipes` (v0.14.0) confirms mean absolute relative pressure errors strictly below **0.07%**.

---

## 2. Repository Structure

```text
hydrogen-blending-urban-gas-topologies/
├── data/
│   ├── dataset_manifest.json          # SHA-256 checksums and global reference metadata
│   ├── region_1/
│   │   ├── nodes.csv                  # 19 nodes: ID, elevation (m a.s.l.), reference gas composition
│   │   ├── pipelines.csv              # 17 pipes: connectivity, length (m), diameter (m), friction model
│   │   ├── demand_winter_mw.csv       # 24-hour ARERA thermal demand matrix (MW) - Winter
│   │   ├── demand_spring_mw.csv       # 24-hour ARERA thermal demand matrix (MW) - Spring
│   │   ├── demand_summer_mw.csv       # 24-hour ARERA thermal demand matrix (MW) - Summer
│   │   └── demand_autumn_mw.csv       # 24-hour ARERA thermal demand matrix (MW) - Autumn
│   └── region_2/
│       ├── nodes.csv                  # 50 nodes: ID, elevation (m a.s.l.), anonymized local metric coords (x_rel_m, y_rel_m)
│       ├── pipelines.csv              # 49 pipes: connectivity, length (m), diameter (m), friction model
│       ├── demand_winter_mw.csv       # 24-hour ARERA thermal demand matrix (MW) - Winter
│       ├── demand_spring_mw.csv       # 24-hour ARERA thermal demand matrix (MW) - Spring
│       ├── demand_summer_mw.csv       # 24-hour ARERA thermal demand matrix (MW) - Summer
│       └── demand_autumn_mw.csv       # 24-hour ARERA thermal demand matrix (MW) - Autumn
├── scripts/
│   ├── common.py                      # GERG-2008 helpers, constants, and RobustNewtonSolver
│   ├── 01_thermodynamics_gerg2008.py  # Reproduces Table 1 (GERG-2008 blend properties)
│   ├── 02_run_seasonal_gasnetsim.py   # Runs full 96-hour quasi-dynamic campaign (Table 2 & hourly CSVs)
│   ├── 03_benchmark_pandapipes.py     # Runs GasNetSim vs. Pandapipes ASME V&V 20 verification (Table 3)
│   └── 04_plot_manuscript_figures.py  # Generates high-resolution (300 DPI) manuscript plots from results
├── results/                           # Pre-computed & reproducible CSV outputs (Tables 1–3 + hourly profiles)
├── requirements.txt                   # Python dependencies
└── LICENSE                            # MIT (code) + CC-BY-4.0 (sanitized datasets)
```

> **Data Anonymization Note:** Customer-level utility identifiers and absolute WGS84 GPS coordinates from AMG Energia S.p.A. have been removed. Region 2 geometry is provided in anonymized local metric coordinates (`x_rel_m`, `y_rel_m`) centered on the district centroid, preserving exact hydraulic lengths and topology while safeguarding infrastructure confidentiality.

---

## 3. Quick Start & Reproduction

### Prerequisites
- Python **3.10+**
- Open-source hydraulic solver [`GasNetSim`](https://github.com/Filippo-L-A-Munafo/GasNetSim-Enhanced)
- Open-source benchmark solver [`Pandapipes`](https://www.pandapipes.org/) (`v0.14.0+`)

### Installation
```bash
git clone https://github.com/Filippo-L-A-Munafo/hydrogen-blending-urban-gas-topologies.git
cd hydrogen-blending-urban-gas-topologies
python -m venv .venv
# Linux/macOS: source .venv/bin/activate
# Windows:     .venv\Scripts\activate
pip install -r requirements.txt
pip install git+https://github.com/Filippo-L-A-Munafo/GasNetSim-Enhanced.git
```

*(If you use a local clone of `GasNetSim`, you can alternatively set `GASNETSIM_PATH=/path/to/GasNetSim`.)*

### Running the Full Reproducibility Pipeline
```bash
# 1. Reproduce Table 1 (GERG-2008 thermodynamic properties for 0%–20% vol. H2)
python scripts/01_thermodynamics_gerg2008.py

# 2. Run 96-hour seasonal quasi-dynamic GasNetSim simulations (Table 2 + hourly nodal pressures)
python scripts/02_run_seasonal_gasnetsim.py

# 3. Run ASME V&V 20 cross-validation against Pandapipes (Table 3)
python scripts/03_benchmark_pandapipes.py

# 4. Regenerate high-resolution 300 DPI figures from simulation outputs
python scripts/04_plot_manuscript_figures.py
```

All generated CSV tables are written to `results/` and figures to `figures/`.

---

## 4. Citation

If you use these datasets or scripts in your research, please cite:

```bibtex
@article{Munafo2026HydrogenTopologies,
  author  = {Munaf{\`o}, Filippo Luca Alberto and Baby, Ben Alex and Beccali, Marco and Ferraro, Marco},
  title   = {Numerical Study of Hydrogen Blending in Real Urban Gas Distribution Networks: Effects of Topology, Elevation, and Seasonal Demand},
  journal = {International Journal of Hydrogen Energy},
  year    = {2026},
  note    = {Submitted manuscript}
}
```

## 5. Acknowledgements

This work was partially supported by the Italian Ministry of the Environment and Energy Security (MASE) – Research on System 2022–2024 – Topic 1.3 Integrated Project *"Hydrogen Technologies and End-Uses"* (CUP B73C22001930005). The authors gratefully acknowledge **AMG Energia S.p.A.** (Palermo, Italy) for technical collaboration and network engineering data.
