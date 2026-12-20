# MATLAB model

Original MATLAB scripts for the CSTR PID temperature controller. The C++17 extension in [`../main.cpp`](../main.cpp) reproduces this baseline and adds tuning, robustness, and nuclear thermal experiments.

- `PidTempController.m` — nonlinear jacketed CSTR model with sampled PID control, filtered derivative, conditional-integration anti-windup, setpoint changes, feed-temperature disturbance, performance metrics, and open-loop comparison. No toolboxes needed; tested on MATLAB R2016b and newer.
- `PidTempControllerSimulink.m` — builds the equivalent Simulink model from code, runs it, and plots the results. Requires MATLAB + Simulink, R2017a or newer.
