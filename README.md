# CSTR Temperature Control System

PID temperature control of a nonlinear jacketed continuous stirred-tank reactor (CSTR), originally modeled in MATLAB and extended here as a C++17 project with a tuning comparison, robustness and threshold sweeps, and a separate simplified nuclear thermal model.

**Try it online:** [OnlineGDB demo](https://onlinegdb.com/_z7goCAOA) — note this share link expires about one month after 2026-12-20; `main.cpp` in this repository is the permanent copy.

## What this project does

The reactor has an exothermic first-order reaction with Arrhenius kinetics, so its temperature dynamics are nonlinear and can run away if cooling is lost. A sampled PID controller manipulates coolant (jacket) temperature, limited to 280–320 K, to hold the reactor at a setpoint through setpoint steps and a feed-temperature disturbance.

`main.cpp` is organized in five parts:

1. **Baseline (MATLAB-matched)** — nonlinear jacketed CSTR, PID (Kp = 10, Ki = 10, Kd = 0.5, derivative filter tau = 0.05 min), filtered derivative, conditional-integration anti-windup, coolant limits, setpoint 350 → 355 K at 5 min → 350 K at 15 min, feed temperature 350 → 345 K at 25 min, open-loop comparison, and performance metrics. MATLAB integrated each 0.01 min sample with `ode45`; the C++ version uses RK4 with 10 substeps per sample.
2. **Tuning comparison** — P, PI, PID, plus conservative and aggressive PID tunings, showing what each term contributes.
3. **Robustness and threshold sweeps** — sensor noise (sigma = 0.2 K, seed 42), cooling degradation, and sensor delay, swept to find where the loop goes thermally unstable instead of only testing one extreme case.
4. **Simplified nuclear thermal model** — a separate lumped-capacitance model with normalized cooling, a heat step (400 → 450 kW), and a cooling-capacity reduction, comparing four tunings (A–D). Educational model only; not a validated nuclear reactor simulation.
5. **Self-validation** — 13 built-in checks (baseline vs MATLAB reference values, CSV row counts, actuator limits, energy-balance sanity) printed at the end of every run.

## Key results

Baseline PID, verified against the MATLAB model:

| Metric | Value |
|---|---|
| Max temperature after setpoint step | 355.813 K |
| Overshoot | 16.25 % |
| 2% settling time | 0.86 min |
| IAE / ISE | 1.783 K·min / 2.541 K²·min |
| Max disturbance deviation | 0.221 K |
| Final error | ~0 K |
| Self-validation | 13/13 checks passed |

Findings from the extensions:

- P-only control leaves a steady-state offset; PI performs close to PID.
- Sensor noise drives coolant saturation and large actuator travel.
- Cooling degradation: UA = 4.5e4 and 4.0e4 cal/(min·K) remain stable; thermal runaway begins at UA ≤ 3.5e4.
- Sensor delay: 0.02–0.08 min stays below 400 K (0.08 min already oscillates badly); runaway begins at 0.1 min delay.
- Nuclear thermal tunings A–D settle above the 100 °C target (about 103.3–105.5 °C) after the heat step and cooling-capacity cut, showing the degraded cooling capacity is insufficient at that operating point.

See [`run_output.txt`](run_output.txt) for the verified key output.

## How to run

Locally (any C++17 compiler):

```bash
g++ -std=c++17 -O2 main.cpp -o suli && ./suli
```

Or paste `main.cpp` into [OnlineGDB](https://www.onlinegdb.com/online_c++_compiler), select C++17, and press Run. In OnlineGDB, delete the generated `.csv` tabs before re-running.

The original MATLAB scripts are in [`matlab/`](matlab/): run `PidTempController.m` in MATLAB (no toolboxes needed, R2016b or newer), or `PidTempControllerSimulink.m` to build and run the Simulink model (MATLAB + Simulink, R2017a or newer).

Outputs written by the C++ program:

- `reactor_results.csv` — baseline time series (4001 data rows)
- `experiment_summary.csv` — one row per tuning/robustness experiment (17 rows)
- `nuclear_thermal_results.csv` — nuclear thermal model time series (10001 data rows)

Generated CSVs and the compiled binary are covered by `.gitignore`.

## Repository layout

- `main.cpp` — the complete extended C++17 project (546 lines)
- `matlab/PidTempController.m` — original MATLAB CSTR PID model (203 lines)
- `matlab/PidTempControllerSimulink.m` — Simulink model builder script
- `matlab/README.md` — notes on the MATLAB scripts
- `run_output.txt` — verified key results from a run on 2026-12-20
- `.gitignore` — compiled binary and generated CSV outputs

## Assumptions and limitations

- The CSTR is a simulated, lumped-parameter model with the parameters documented in `main.cpp`; it is not fitted to experimental data.
- The nuclear thermal model is a simplified educational model. Its controller uses a nominal cooling bias `uBias = 0.5238` (the cooling fraction that exactly removes 400 kW at 100 °C with 40 °C coolant) plus conditional-integration anti-windup. This assumption is documented in the code header and was approved on 2026-12-20.
- Sensor noise is Gaussian with a fixed seed (42) for reproducibility; real sensor behavior will differ.

## Future work

- Add plots of the main MATLAB and C++ responses.
- Compare PID against cascade or model-predictive control.
- Add parameter sensitivity analysis and a small plotting script for the CSV outputs.
