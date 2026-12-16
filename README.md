# Battery State Estimation: Kalman Filters from Simulation to Real Cell Data

SoC, capacity (SoH) and core-temperature estimation for lithium-ion cells in MATLAB.
The project builds up in stages. It starts with a linear Kalman filter on a simulated cell
and ends with an EKF running on measured drive cycles from the CALCE battery dataset.

Main result: on real **Samsung INR18650-20R** data the EKF starts **30 % off**, finds
the true SoC within a few minutes, and keeps it within **0.9–2.5 % RMSE** on drive
cycles it was not tuned on (DST, FUDS, US06; 0 / 25 / 45 °C).

![EKF on real DST data](figures/r03_ekf_dst_temperatures.png)

---

## Contents

| Stage | Script | What it shows |
|---|---|---|
| **Simulation** | | |
| 1 | `sim/s01_linear_kf_sensor_bias.m` | Linear KF vs. coulomb counting with a biased current sensor, plus a KF that estimates the bias |
| 2 | `sim/s02_ekf_nonlinear_ocv.m` | EKF with a nonlinear (NMC) OCV curve; the filter uses a simpler 1RC model than the 2RC "cell" |
| 3 | `sim/s03_joint_ekf_soc_capacity_thermal.m` | Joint EKF for SoC, capacity and core temperature, using only voltage, current and surface temperature |
| **Real data** (CALCE INR18650-20R) | | |
| R1 | `real/r01_ocv_curves.m` | OCV(SoC) at 0 / 25 / 45 °C from C/20 charge/discharge tests |
| R2 | `real/r02_fit_ecm.m` | 2RC parameter identification per temperature, validated on a separate run |
| R3 | `real/r03_ekf_drive_cycles.m` | EKF on DST / FUDS / US06 drive cycles, plus what happens if temperature is ignored |

The filters are written out in full (prediction, Jacobians, Joseph-form covariance update).
No toolbox estimators are used, and **no toolboxes are needed** apart from base MATLAB (R2020a or newer).

## Quick start

```matlab
% simulation stages: run directly
run sim/s01_linear_kf_sensor_bias.m
run sim/s02_ekf_nonlinear_ocv.m
run sim/s03_joint_ekf_soc_capacity_thermal.m

% real-data stages: download the data first (see below), then in this order
run real/r01_ocv_curves.m
run real/r02_fit_ecm.m
run real/r03_ekf_drive_cycles.m
```

Each script prints its metrics and saves its figure to `figures/`.

---

## Simulation stages

All three use the same synthetic load profile (pulses up to 2C, regen, rests, 1 s steps).
They use the same index convention throughout: `I(k)` is the current applied during
`(k-1, k]`, in the "true" cell as well as in the filter. Measurements are generated once,
before the filter runs, and the random seed is fixed.

### Stage 1: Linear KF and sensor bias
A 1RC cell with a linear OCV, so the plain Kalman filter is exact. The current sensor has
a 50 mA offset and the initial SoC guess is 10 % low.

| Estimator | SoC RMSE (after 5 min) | Final error |
|---|---|---|
| Coulomb counting | 11.57 % | −12.90 % (initial error + bias drift) |
| KF `[SoC, V_RC]` | 0.71 % | −1.17 % (bias not modelled; only 16 % of samples inside ±3σ) |
| KF `[SoC, V_RC, bias]` | **0.04 %** | −0.03 %; bias estimated as 50.0 mA (true 50 mA), 100 % inside ±3σ |

![Stage 1](figures/s01_linear_kf.png)

### Stage 2: EKF with a nonlinear OCV and model mismatch
The "cell" is a 2RC model (τ = 10 s and 200 s). The EKF only knows a simpler 1RC model
with lumped, slightly wrong parameters, which is how it is in practice. The OCV value and its slope
dOCV/dSoC come from the **same** pchip polynomial (`common/make_ocv.m`), so `h(x)` and its
Jacobian `H` describe the same curve.

SoC RMSE **0.08 %** (max 0.53 %) after starting 10 % off; the error stays inside ±3σ 99.8 % of the time.
Coulomb counting from the same wrong start ends 9.98 % off. Voltage residual: 11.1 mV RMS.

![Stage 2](figures/s02_ekf_nonlinear_ocv.png)

### Stage 3: Joint SoC / capacity / core-temperature EKF
- State `x = [SoC, V_RC, Q, T_core, T_surf]`, measurements `y = [V, T_surf]`
- The cell is aged to **91 %** capacity; the filter starts at nominal capacity and 10 % SoC error
- Two-node thermal model with the parameters identified for a 26650 cell by
  Lin et al. (2013): `Cc = 62.7 J/K, Cs = 4.5 J/K, Rc = 1.94 K/W, Ru = 3.19 K/W`
- Heat is the irreversible loss `I·(R0·I + V_RC)`, with R0 depending on T_core.
  The Jacobian includes ∂Q/∂V_RC and ∂Q/∂T_core.
- All filter parameters are 5–10 % off the plant

| Quantity | Result |
|---|---|
| SoC RMSE | 0.58 % (96.2 % of samples inside ±3σ) |
| Capacity | starts at 2.300 Ah, ends at 2.087 Ah vs. true 2.093 Ah (**−0.27 %**) |
| Core temperature (not measured) | RMSE **0.12 K**, vs 1.18 K when the surface sensor is used as the core temperature (max core–surface gradient 1.89 K) |

Capacity only becomes observable once the SoC has moved a lot, which is why the profile
discharges ~85 % of the cell.

![Stage 3](figures/s03_joint_ekf.png)

---

## Real-data stages (CALCE INR18650-20R)

### Data
CALCE Battery Research Group, University of Maryland:
<https://calce.umd.edu/battery-data> → *INR 18650-20R*. Download:

- Low-current OCV, sample 1: `SP1_0C_LC_OCV_02_24_2016.zip`, `SP1_25C_LC_OCV_11_5_2015.zip`, `SP1_45C_LC_OCV_11_21_2015.zip`
- Dynamic profiles: `SP2_0C_DST.zip`, `SP2_25C_DST.zip`, `SP2_45C_DST.zip`, `SP2_25C_FUDS.zip`, `SP2_25C_US06.zip`

Unzip them into one folder and convert them to small CSV files:

```bash
python tools/convert_calce.py <folder with the unzipped files> data/calce
```

(The CALCE `.xls` files are really `.xlsx`; the converter needs `numpy` and `openpyxl`.)
The data is not redistributed in this repo. Please cite CALCE if you use it.

**Reference SoC.** Every dynamic test starts with a CC-CV charge to 4.2 V. The reference SoC
is coulomb counting from that full charge (SoC = 1) to the 2.5 V cut-off at the end of the
drive cycle (SoC = 0). The net charge in between is the usable capacity at that temperature.

### R1: OCV curves
OCV = mean of the C/20 discharge and C/20 charge curves, each on its own SoC axis.
This cancels the IR drop and most of the hysteresis (≈ 55–75 mV gap at 50 % SoC).

![OCV](figures/r01_ocv_curves.png)

### R2: Equivalent-circuit parameters
2RC model fitted with `fminsearch` (log-parameters, three starting points) on the DST run
that starts at 50 % SoC. It is **validated on the DST run from 80 % SoC**, which the fit
never sees. The fit uses SoC > 10 %; below that the OCV is very steep.

| T | R0 [mΩ] | R1 [mΩ] | τ1 [s] | R2 [mΩ] | τ2 [s] | Usable capacity [Ah] | Fit / validation RMS [mV] |
|---|---|---|---|---|---|---|---|
| 0 °C | 102.2 | 10.6 | 1.1 | 27.1 | 19 | 1.793 | 16.6 / 21.5 |
| 25 °C | 68.1 | 3.5 | 1.1 | 11.5 | 14 | 2.007 | 10.9 / 10.8 |
| 45 °C | 89.6 | 5.9 | 7.6 | 10.5 | 65 | 2.063 | 10.4 / 18.0 |

Observations:
- Usable capacity drops by **11 %** at 0 °C.
- R0 at 45 °C is *higher* than at 25 °C. A model-free check (ΔV/ΔI at current steps)
  confirms this is in the data and not a fitting artefact. The 45 °C tests were run last, so
  the cell may have aged in between. The per-temperature model absorbs this.
- τ1 ≈ 1 s is at the sampling period, so at 0 / 25 °C the first RC branch effectively adds to R0.

![ECM validation](figures/r02_ecm_validation.png)

### R3: EKF on measured drive cycles
State `[SoC, V_RC1, V_RC2]`. It handles the non-uniform logging interval of the cycler
(exact ZOH with the actual Δt). The filter starts **30 % below** the true SoC.
`σ_V = 20 mV` represents the model error.

| Run | Start SoC | SoC RMSE (after 10 min) | Max error |
|---|---|---|---|
| DST 0 °C | 80 % | 1.77 % | 3.45 % |
| DST 25 °C | 80 % | **0.86 %** | 2.28 % |
| DST 45 °C | 81 % | 1.86 % | 3.20 % |
| FUDS 25 °C | 80 % | 1.05 % | 2.48 % |
| US06 25 °C | 81 % | 1.43 % | 3.00 % |
| FUDS 25 °C | 50 % | 1.23 % | 2.71 % |
| US06 25 °C | 51 % | 2.47 % | 3.97 % |

![FUDS and US06](figures/r03_ekf_fuds_us06.png)

**Ignoring temperature at 0 °C:**
- EKF with the 25 °C capacity (2.01 Ah) instead of the 0 °C one (1.79 Ah): RMSE rises from 1.77 % to **3.05 %**.
- Coulomb counting with the 25 °C capacity, even from a *perfect* initial SoC, ends **8.7 %** off.

### Honest limitations
- **The ±3σ band is not trustworthy on real data.** In simulation the error stays inside
  it. On real data the error is mostly a slow *bias* (OCV and hysteresis mismatch), not white
  noise, so the covariance is over-confident. This is visible in the error plots.
- The 0 °C model is the weakest (16.6 mV fit, 21.5 mV validation error). A one-state hysteresis model
  (Plett) is the obvious next step.
- The CALCE files only log the chamber temperature, so the core-temperature estimate
  (stage 3) can only be tested in simulation.
- The OCV tests use cell SP20-1 and the dynamic tests use cell SP20-2 (same model, different samples).

---

## Repository layout

```
common/   shared model code: OCV model (value + slope), plant simulation, profile, helpers
sim/      stages 1-3 (synthetic data)
real/     R1-R3 (CALCE data) and their helper functions
tools/    convert_calce.py: raw CALCE Excel -> CSV
data/     converted CSVs go to data/calce/ (not committed)
results/  OCV tables and fitted parameters written by R1/R2
figures/  plots saved by every script
```

## References
- G. L. Plett, *Battery Management Systems, Vol. 2: Equivalent-Circuit Methods*, Artech House, 2015.
- X. Lin et al., "A lumped-parameter electro-thermal model for cylindrical batteries,"
  *J. Power Sources* 257 (2014) 1–11.
- CALCE Battery Research Group, University of Maryland, battery data: <https://calce.umd.edu/battery-data>.
- F. Zheng et al., "Influence of different open circuit voltage tests on state of charge online
  estimation for lithium-ion batteries," *Applied Energy* 183 (2016), which describes the
  INR18650-20R OCV and dynamic tests.

---

Developed by Kanishk Kothiwal (M.Sc. student, FAU Erlangen-Nürnberg).
