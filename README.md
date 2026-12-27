# ASME Pipe Sizing & Darcy-Weisbach Hydraulic Benchmark Suite

Open continuum-mechanics validation dataset for testing single-phase liquid pressure-drop spreadsheets, P&ID line-sizing scripts, and centrifugal or rotary pump shaft-power estimators against **ASME B36.10M**, **ASME B36.19M**, and **Crane Technical Paper No. 410 (TP-410)**.

## 1. Governing Continuum Equations

All benchmark cases in [`benchmarks.csv`](benchmarks.csv) apply SI internal conversions ($1\text{ US GPM} = 6.30901964 \times 10^{-5}\text{ m}^3/\text{s}$) and exact internal hydraulic bore diameters ($D = \text{OD} - 2t$).

**Mean Flow Velocity & Dimensionless Reynolds Number:**

$$A = \frac{\pi D^2}{4}, \qquad v = \frac{Q}{A}, \qquad \text{Re} = \frac{v \cdot D}{\nu}$$

**Darcy Friction Factor ($f$) — Laminar ($\text{Re} < 2,300$) vs. Turbulent ($\text{Re} \ge 2,300$):**

$$f_{\text{laminar}} = \frac{64}{\text{Re}}, \qquad f_{\text{turbulent}} = \frac{0.25}{\left[\log_{10}\left(\frac{\varepsilon}{3.7 D} + \frac{5.74}{\text{Re}^{0.9}}\right)\right]^2}$$

**Darcy-Weisbach Frictional Pressure Drop & Pump Shaft Power ($\eta = 75\%$):**

$$\Delta P = f \cdot \frac{L}{D} \cdot \frac{\rho v^2}{2}, \qquad P_{\text{shaft, kW}} = \frac{Q \cdot \Delta P}{1000 \cdot \eta}$$

Full mathematical derivations, minor fitting $L/D$ vs. Darby 3-K boundaries, and ASME B31.3 Barlow MAWP equations are documented in the [AxuA.com Hydraulic Calculation Methodology](https://www.axua.com/methodology) and the [Darcy-Weisbach vs. Hazen-Williams Pipe Friction Guide](https://www.axua.com/darcy-weisbach-guide).

---

## 2. Multi-Fluid Verification Benchmarks (100 ft / 30.48 m Straight Pipe)

Every row below matches the default design benchmark on its paired interactive reference datasheet (and can be verified locally via `verify_benchmarks.py`):

| ID | Fluid Medium & Pipe Schedule | Flow (US GPM) | Bore ID (mm) | Roughness ε (mm) | Density ρ (kg/m³) | Viscosity ν (cSt) | Velocity (ft/s) | Reynolds (Re) | Darcy f | ΔP (PSI / 100ft) | ΔP (bar / 100m) | Pump Power (BHP / 100ft) |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `BM-01` | [Water 20°C — 2" Steel Sch 40](https://www.axua.com/flow-dynamics/water-20c/2-inch-schedule-40) | 50 | 52.48 | 0.0450 | 998.2 | 1.004 | 4.78 | 76,228 | 0.0225 | **2.01** | 0.455 | 0.08 |
| `BM-02` | [Water 20°C — 4" Steel Sch 40](https://www.axua.com/flow-dynamics/water-20c/4-inch-schedule-40) | 185 | 102.26 | 0.0450 | 998.2 | 1.004 | 4.66 | 144,745 | 0.0193 | **0.84** | 0.190 | 0.12 |
| `BM-03` | [Water 20°C — 4" 316L SS Sch 10S](https://www.axua.com/flow-dynamics/water-20c/4-inch-ss-schedule-10s) | 215 | 108.20 | 0.0150 | 998.2 | 1.004 | 4.84 | 158,983 | 0.0173 | **0.77** | 0.173 | 0.13 |
| `BM-04` | [50% Propylene Glycol — 3" Sch 40](https://www.axua.com/flow-dynamics/propylene-glycol-50) | 116 | 77.92 | 0.0450 | 1,036.0 | 5.200 | 5.04 | 22,997 | 0.0264 | **1.83** | 0.413 | 0.16 |
| `BM-05` | [PAO Dielectric Coolant — 3" 316L 10S](https://www.axua.com/flow-dynamics/dielectric-coolant-pao) | 125 | 82.80 | 0.0150 | 798.0 | 5.100 | 4.81 | 23,778 | 0.0252 | **1.15** | 0.261 | 0.11 |
| `BM-06` | [No. 2 ULSD Diesel — 3" Sch 40](https://www.axua.com/flow-dynamics/diesel-fuel-no2-25c) | 116 | 77.92 | 0.0450 | 832.0 | 3.420 | 5.04 | 34,967 | 0.0243 | **1.35** | 0.306 | 0.12 |
| `BM-07` | [ISO VG 46 Hydraulic Oil — 3" Sch 80](https://www.axua.com/flow-dynamics/hydraulic-oil-iso-vg46) | 66 | 73.66 | 0.0450 | 875.0 | 46.000 | 3.21 | 1,565 *(Lam)* | 0.0409 | **1.03** | 0.232 | 0.05 |
| `BM-08` | [98% Sulfuric Acid — 3" 316L Sch 40S](https://www.axua.com/flow-dynamics/sulfuric-acid-98pct) | 56 | 77.92 | 0.0150 | 1,836.0 | 13.300 | 2.43 | 4,341 | 0.0398 | **1.14** | 0.257 | 0.05 |
| `BM-09` | [90°C Boiler Feedwater — 3" Sch 40](https://www.axua.com/flow-dynamics/water-boiler-feed-90c) | 116 | 77.92 | 0.0450 | 965.3 | 0.3255 | 5.04 | 367,392 | 0.0185 | **1.20** | 0.270 | 0.11 |

---

## 3. ASME B36.19M 316L Stainless Schedule 10S vs. 40S Bore & Alloy Mass Comparison

Because Nominal Pipe Size (NPS) fixes the outside diameter (OD), specifying Schedule 40S instead of thin-wall Schedule 10S grows the pipe wall inward ($\Delta P \propto 1 / \text{ID}^5$). For TIG backing-gas purge rules, stub-end lap-joint flanging, and full-vacuum collapse limits, see the [Schedule 10S vs. Schedule 40S Stainless Steel Pipe Chart & Guide](https://www.axua.com/stainless-steel-schedule-10s-vs-40s-piping-guide).

| Nominal Size (NPS / DN) | Fixed OD (mm) | Sch 10S Wall / Bore ID (mm) | Sch 40S Wall / Bore ID (mm) | 316L Alloy Mass Saved | Water ΔP: 10S vs. 40S (PSI / 100ft) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **1 Inch (DN25)** | 33.40 | 2.77 / **27.86** (1.43 lb/ft) | 3.38 / **26.64** (1.71 lb/ft) | -16.4% | **11.41 vs. 14.24** (-19.9% at 25 GPM) |
| **2 Inch (DN50)** | 60.33 | 2.77 / **54.79** (2.69 lb/ft) | 3.91 / **52.51** (3.72 lb/ft) | -27.7% | **2.05 vs. 2.53** (-18.8% at 60 GPM) |
| **3 Inch (DN80)** | 88.90 | 3.05 / **82.80** (4.41 lb/ft) | 5.49 / **77.92** (7.71 lb/ft) | -42.8% | **1.47 vs. 1.98** (-25.8% at 150 GPM) |
| **4 Inch (DN100)** | 114.30 | 3.05 / **108.20** (5.72 lb/ft) | 6.02 / **102.26** (10.98 lb/ft) | -47.9% | **1.01 vs. 1.34** (-24.2% at 250 GPM) |
| **6 Inch (DN150)** | 168.28 | 3.40 / **161.48** (9.44 lb/ft) | 7.11 / **154.06** (19.30 lb/ft) | -51.1% | **0.72 vs. 0.91** (-20.7% at 600 GPM) |

---

## 4. Running the Zero-Dependency Python Verification Script

Clone the repository and execute `verify_benchmarks.py` (uses only Python's standard library `csv`, `math`, and `pathlib` modules) to validate every row in `benchmarks.csv`:

```bash
python3 verify_benchmarks.py
```

---

## 5. License & Engineering Reference

Released under the [MIT License](LICENSE). Cross-reference interactive sizing matrices, thermophysical fluid tables, and 32 technical piping handbooks at the [AxuA.com Engineering Reference Library](https://www.axua.com/guides).
