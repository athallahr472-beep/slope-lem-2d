# slope-lem-2d

[![CI](https://github.com/athallahr472-beep/slope-lem-2d/actions/workflows/ci.yml/badge.svg)](https://github.com/athallahr472-beep/slope-lem-2d/actions/workflows/ci.yml)
[![Python](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

2D **Slope Stability Limit Equilibrium Method (LEM)** in Python — implementing **Fellenius (OMS)** and **Bishop's Simplified Method** with automatic **critical slip circle grid search**, phreatic water table pore pressures, **Latin Modern Math** figures, and a **live 2D search GIF preview**.

[Bahasa Indonesia di bawah](#bahasa-indonesia)

---

## Features

- **Methods of Slices:**
  - **Ordinary Method of Slices (Fellenius, 1936)**
  - **Bishop's Simplified Method (1955)** with iterative convergence (`tol = 1e-5`)
- **Phreatic Water Table:** automatic slice pore-water pressure $u = \gamma_w h_w$ along circular slip surfaces.
- **Critical Slip Circle Grid Search:** searches $(x_c, y_c, R)$ and plots the full **FoS contour map**.
- **Exports:** CSV (`critical_slices.csv`), JSON (`summary.json`), **Latin Modern Math** PNG plots, and **live 2D GIF/MP4 animation**.

---

## Gallery

### Critical Slip Circle & Vertical Slices
![Critical Slip Circle](assets/slope_critical_circle.png)

### Factor of Safety Contour Map (Grid Search)
![FoS Contour Map](assets/slope_fos_contour.png)

### Slice Driving vs Resisting Force Distribution
![Slice Forces](assets/slope_slice_forces.png)

### 2D Slip Circle Search Animation Preview (Live GIF)
![2D Slope Search Preview](assets/slope_search_preview.gif)

---

## Quick Start

```bash
git clone https://github.com/athallahr472-beep/slope-lem-2d.git
cd slope-lem-2d
pip install -r requirements.txt
python -m slope_lem --height 10 --ratio 1.5 --c 15 --phi 24 --gamma 18.5 --out output
```

### Python API

```python
from slope_lem import SoilParams, SlopeGeometry, search_critical_circle

geom = SlopeGeometry.simple_slope(height=10.0, slope_ratio=1.5, with_water_table=True)
soil = SoilParams(c=15.0, phi_deg=24.0, gamma=18.5)
search = search_critical_circle(geom, soil)

print(f"Bishop FoS = {search.critical.fos_bishop:.3f}")
print(f"Fellenius FoS = {search.critical.fos_fellenius:.3f}")
```

---

## Verification

```bash
python -m unittest discover -s tests -v
```

Tests verify:
- Exact equivalence between Bishop and Fellenius for undrained clay ($\phi = 0^\circ$)
- $FoS_{\text{Bishop}} \ge FoS_{\text{Fellenius}}$ for frictional-cohesive soil
- Pore water pressure (water table) lowers Factor of Safety
- Higher cohesion/friction monotonically increases Factor of Safety

---

## Bahasa Indonesia

Analisis **stabilitas lereng 2D metode kesetimbangan batas (LEM)** dalam Python:

- Metode irisan **Fellenius (OMS)** & **Bishop Simplified** (iteratif)
- Mendukung **muka air tanah (*water table*)** untuk tekanan air pori $u = \gamma_w h_w$
- Pencarian otomatis ***critical slip circle*** + **peta kontur FoS**
- Dilengkapi **animasi 2D GIF** pencarian bidang gelincir, grafik berfont **Latin Modern Math**, dan ekspor **CSV/JSON**
