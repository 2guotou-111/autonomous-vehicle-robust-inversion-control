# Autonomous Vehicle Lateral Control via Robust Asymptotic Inversion

[![MATLAB/Simulink](https://img.shields.io/badge/MATLAB%2FSimulink-R2024b-0076A8?logo=mathworks)](matlab_simulink/)
[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python)](python_benchmark/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

> **基于鲁棒求逆理论的自动驾驶汽车横向轨迹跟踪控制（MATLAB/Simulink + Python 双实现）**
>
> Research & engineering implementation from the Faculty of Computational Mathematics and Cybernetics (CMC), Lomonosov Moscow State University (ВМК МГУ, Dept. of Nonlinear Dynamical Systems and Control Processes).

---

## Overview / 项目简介

This repository implements and benchmarks a **Nonlinear Robust Asymptotic Inverter** (based on the *Robust Inversion Theory* of A. V. Ilyin, S. K. Korovin, and V. V. Fomichev) for **autonomous vehicle lateral trajectory tracking** under severe external and parametric uncertainties:

- **Critical Scenario**: ISO-style Double Lane Change (DLC, $\Delta Y = 3.5\text{ m}$) at $v_x = 60\text{ km/h}$ ($16.67\text{ m/s}$).
- **Severe Disturbances**: Non-stationary crosswind gusts up to $15\text{ m/s}$ ($d_y$ up to $643\text{ N}$, yaw moment $d_r = 0.3\, d_y$) + dynamic $-32\%$ tire cornering stiffness / wet-road friction drop.
- **Dual Verification**:
  1. **MATLAB / Simulink (`matlab_simulink/`)**: 2-DOF Dynamic Bicycle Model with time-varying tire stiffness comparing **Classical LQR**, **Robust Inverter (`sgn`)**, and **Chattering-Free Robust Inverter (`sat(s/ε)`)**.
  2. **Python Benchmark (`python_benchmark/`)**: Extended verification on **Nonlinear Pacejka Magic Formula Tires** comparing **LQR**, **Receding-Horizon Linear MPC ($N_p = 15, N_c = 5$)**, and **Robust Inverter (`sat(s/ε)`)**.

---

## System Architecture / Simulink 模型架构

![Simulink Model Architecture](assets/simulink_model_diagram.png)

---

## Mathematical Formulation / 核心控制律

For the 2-DOF lateral tracking error model with output $y = e_y$, the relative degree is $r = 2$, the decoupling coefficient $\mathcal{A}(x) = C_f/m > 0$ is globally non-singular, and the zero dynamics ($e_\psi$) are asymptotically stable (minimum-phase) for $v_x > 0$.

Defining the Hurwitz sliding surface $s(t) = \dot{e}_y(t) + \alpha e_y(t)$ ($\alpha = 3.0\text{ s}^{-1}$), the robust inverting steering law is:

$$\delta(t) = \left(\frac{C_{f0}}{m_0}\right)^{-1} \left[ -\alpha \dot{e}_y + \frac{C_{f0} + C_{r0}}{m_0 v_x} v_y + \frac{a C_{f0} - b C_{r0}}{m_0 v_x} r + v_x r_d - K \cdot \operatorname{sat}\!\left(\frac{s(t)}{\varepsilon}\right) \right]$$

where $K = 5.5\text{ m/s}^2 > \sup|D(t)|$ and boundary layer $\varepsilon = 0.08$ eliminates steering chattering while guaranteeing ultimate boundedness.

---

## Benchmark Results / 实验对比结果

### 1. MATLAB / Simulink (Time-Varying Tire Stiffness $-32\%$ + $15\text{ m/s}$ Crosswind)

| Controller | $\max\|e_y\|$ [m] | $\text{RMSE}(e_y)$ [m] | $\max\|e_\psi\|$ [deg] | $\max\|\delta\|$ [deg] | Steering TV [deg] |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Classical LQR** | `0.2492` | `0.0959` | `4.81°` | `7.74°` | `55.4°` |
| **Robust Inverter (`sat(s/ε)`)** | **`0.0067` (−97.3%)** | **`0.0025`** | `4.87°` | **`8.40°`** | **`67.8°` (−99.76% vs `sgn`)** |
| **Robust Inverter (`sgn(s)`)** | `0.0002` (−99.9%) | `0.0001` | `4.86°` | `17.16°` | `28 403.1°` (chattering) |

![Double Lane Change Trajectory](assets/fig1_trajectory_dlc.png)
![Steering Angle and Sliding Variable](assets/fig3_steering_sliding.png)

### 2. Python Benchmark (Nonlinear Pacejka Magic Formula Tires + Wet Road + $15\text{ m/s}$ Crosswind)

| Controller | $\max\|e_y\|$ [m] | $\text{RMSE}(e_y)$ [m] | $\max\|e_\psi\|$ [deg] | $\max\|\delta\|$ [deg] | Steering TV [deg] |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Classical LQR** | `0.3200` | `0.1192` | `7.06°` | `8.67°` | `71.4°` |
| **Linear MPC ($N_p = 15$)** | `0.2388` | `0.0847` | `7.83°` | `9.68°` | `84.3°` |
| **Robust Inverter (`sat(s/ε)`)** | **`0.0105` (−96.7% vs LQR / −95.6% vs MPC)** | **`0.0036`** | `7.28°` | **`10.45°`** | `103.9°` |

![Python Pacejka + MPC Benchmark](assets/fig5_python_pacejka_mpc_benchmark.png)

---

## Quick Start / 快速运行

### Option A: MATLAB / Simulink (R2024b or newer)
```matlab
cd matlab_simulink
run_simulation_and_plots
```

### Option B: Python (Pacejka Nonlinear Tire + MPC Benchmark)
```bash
cd python_benchmark
pip install -r requirements.txt
python benchmark_dlc_controllers.py
```

---

## Repository Structure / 目录结构

```text
autonomous-vehicle-robust-inversion-control/
├── matlab_simulink/
│   ├── vehicle_robust_inversion.slx      # Simulink 2-DOF parallel comparison model
│   ├── build_simulink_model.m            # Programmatic Simulink model generator
│   └── run_simulation_and_plots.m        # Simulation runner & 300-DPI figure exporter
├── python_benchmark/
│   ├── benchmark_dlc_controllers.py      # Pacejka tire + LQR vs MPC vs Robust Inverter
│   └── requirements.txt
├── assets/                               # Exported diagrams & benchmark figures
├── LICENSE
└── README.md
```

## References / 参考文献
1. A. V. Ilyin, S. K. Korovin, V. V. Fomichev, *Methods of Robust Inversion of Dynamical Systems*, Fizmatlit, Moscow, 2009.
2. X. Dai, S. Wang, *Practice of Multirotor Aircraft Design and Control*, PHEI, Beijing, 2020.
3. H. S. Tsien, *Engineering Cybernetics*, McGraw-Hill, 1954.
