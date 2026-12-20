// ============================================================================
// SULI Project: PID Temperature Control -- CSTR + Nuclear Thermal Model
// Author: Rija (C++17 recreation of her MATLAB project, PidTempController.m)
// ----------------------------------------------------------------------------
// WHAT THIS PROGRAM DOES
//   Part 1  BASELINE (MATLAB-matched): nonlinear jacketed CSTR with Arrhenius
//           kinetics, sampled PID control of coolant temperature, filtered
//           derivative on error, conditional-integration anti-windup, coolant
//           limits 280-320 K, setpoint steps 350->355 K (5 min) ->350 K
//           (15 min), feed-temperature disturbance 350->345 K (25 min),
//           open-loop comparison, and performance metrics. MATLAB integrated
//           each 0.01 min sample with ode45; here classical RK4 with 10
//           substeps per sample replaces ode45 (inputs held per sample).
//           MATLAB wrote results/reactor_results.csv; OnlineGDB has no
//           results/ folder, so reactor_results.csv is written locally.
//   Part 2  TUNING COMPARISON (extension): P, PI, PID, plus conservative and
//           aggressive PID tunings -- shows what each PID term buys you.
//   Part 3  ROBUSTNESS (extension): sensor noise (sigma=0.2 K, seed 42),
//           cooling degradation and sensor-delay sweeps that locate the
//           thresholds where the loop goes thermally unstable (runaway),
//           instead of only testing one extreme case.
//   Part 4  NUCLEAR THERMAL MODEL (separate, simplified): lumped thermal
//           capacitance, normalized cooling u in [0,1], heat step
//           400->450 kW at 500 s, maximum cooling capacity cut at 700 s,
//           tuning configurations A-D. Educational model only -- not a
//           validated nuclear reactor simulation.
//           ASSUMPTION FLAGGED FOR RIJA'S APPROVAL: nominal cooling bias
//           uBias = 0.5238 (cooling fraction that exactly removes 400 kW at
//           100 C with 40 C coolant, UAmax=10000 W/K: UAeff needed =
//           400000/60 = 6666.7 W/K, uBias=(6666.7-3000)/7000=0.5238), plus
//           conditional-integration anti-windup. Not yet approved by Rija.
//   Part 5  SELF-VALIDATION: built-in checks (baseline vs MATLAB reference
//           values, CSV row counts, actuator limits, energy-balance sanity)
//           so a reviewer can see the program verifies itself.
//
// HOW TO RUN
//   OnlineGDB: language C++17, press Run. Locally: g++ -std=c++17 -O2
//   main.cpp -o suli && ./suli . Outputs: reactor_results.csv (4001 rows),
//   experiment_summary.csv (one row per experiment), and
//   nuclear_thermal_results.csv (10001 rows). In OnlineGDB, delete the
//   generated .csv tabs before re-running or the run may fail to overwrite.
// ============================================================================

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <random>
#include <string>
#include <utility>
#include <vector>

namespace {

// ---------------------------------------------------------------------------
// Plant parameters: exactly the MATLAB baseline (PidTempController.m)
// ---------------------------------------------------------------------------
struct ReactorParams {
    double q = 100.0;      // volumetric flow rate [L/min]
    double V = 100.0;      // reactor volume [L]
    double rho = 1000.0;   // density [g/L]
    double Cp = 0.239;     // heat capacity [cal/(g K)]
    double dH = -5.0e4;    // heat of reaction [cal/mol] (exothermic)
    double ER = 8750.0;    // E/R [K]
    double k0 = 7.2e10;    // pre-exponential factor [1/min]
    double UA = 5.0e4;     // jacket UA [cal/(min K)]
    double CAf = 1.0;      // feed concentration [mol/L]
};

constexpr double kKp = 10.0;        // baseline proportional gain
constexpr double kKi = 10.0;        // baseline integral gain [1/min]
constexpr double kKd = 0.5;         // baseline derivative gain [min]
constexpr double kTauD = 0.05;      // derivative filter time constant [min] (N=20)
constexpr double kTcNom = 300.0;    // nominal coolant temp / bias u_bias [K]
constexpr double kUMin = 280.0;     // coolant lower limit [K]
constexpr double kUMax = 320.0;     // coolant upper limit [K]
constexpr double kCA0 = 0.5;        // initial concentration [mol/L]
constexpr double kT0 = 350.0;       // initial temperature [K]
constexpr double kDt = 0.01;        // controller sample time [min]
constexpr int kSubsteps = 10;       // RK4 substeps per sample (replaces ode45)
constexpr int kSamples = 4001;      // t = 0, 0.01, ..., 40 min

double setpointAt(double t) { return (t >= 5.0 && t < 15.0) ? 355.0 : 350.0; }
double feedTempAt(double t) { return (t >= 25.0) ? 345.0 : 350.0; }

// CSTR derivatives, state [CA (mol/L), T (K)]:
//   k(T)=k0*exp(-ER/T);  dCA=q/V*(CAf-CA)-k*CA;
//   dT=q/V*(Tf-T) + (-dH)/(rho*Cp)*k*CA + UA/(V*rho*Cp)*(Tc-T)
std::pair<double, double> cstrDerivatives(double CA, double T, double Tc,
                                          double Tf, double UA,
                                          const ReactorParams& p) {
    const double Tsafe = std::clamp(T, 50.0, 2000.0);  // guard exp() in runaway
    const double k = p.k0 * std::exp(-p.ER / Tsafe);   // Arrhenius rate [1/min]
    const double dCA = p.q / p.V * (p.CAf - CA) - k * CA;
    const double dT = p.q / p.V * (Tf - T)
                    + (-p.dH) / (p.rho * p.Cp) * k * CA
                    + UA / (p.V * p.rho * p.Cp) * (Tc - T);
    return {dCA, dT};
}

void rk4Sample(double& CA, double& T, double Tc, double Tf, double UA,
               const ReactorParams& p) {
    const double h = kDt / kSubsteps;
    for (int s = 0; s < kSubsteps; ++s) {
        auto [a1, b1] = cstrDerivatives(CA, T, Tc, Tf, UA, p);
        auto [a2, b2] = cstrDerivatives(CA + 0.5 * h * a1, T + 0.5 * h * b1, Tc, Tf, UA, p);
        auto [a3, b3] = cstrDerivatives(CA + 0.5 * h * a2, T + 0.5 * h * b2, Tc, Tf, UA, p);
        auto [a4, b4] = cstrDerivatives(CA + h * a3, T + h * b3, Tc, Tf, UA, p);
        CA += h / 6.0 * (a1 + 2.0 * a2 + 2.0 * a3 + a4);
        T  += h / 6.0 * (b1 + 2.0 * b2 + 2.0 * b3 + b4);
    }
}

struct Sample {
    double t = 0.0, sp = 0.0, T = 0.0, CA = 0.0, u = 0.0, Tf = 0.0;
    double measured = 0.0, pTerm = 0.0, iTerm = 0.0, dTerm = 0.0;
};

// Performance metrics: MATLAB definitions first, portfolio extras after.
struct Metrics {
    double maxTemp = 0.0;          // max T after 5 min step [K] (MATLAB)
    double overshootPct = 0.0;     // (maxTemp-355)/5*100 [%] (MATLAB)
    double settlingMin = 0.0;      // 2%-of-step settling after 5 min [min]
    double iae = 0.0;              // integral |error| [K min] (MATLAB trapz)
    double ise = 0.0;              // integral error^2 [K^2 min] (MATLAB trapz)
    double disturbanceDev = 0.0;   // max |T-350| at/after 25 min [K] (MATLAB)
    double finalError = 0.0;       // SP(end)-T(end) [K] (MATLAB)
    double finalTemp = 0.0;
    double coolantMin = 0.0, coolantMax = 0.0;   // coolant range used [K]
    double saturationPct = 0.0;    // % samples coolant at a limit
    bool runaway = false;          // T exceeded 400 K (runaway excursion)
    // --- extras ---
    double minTempOverall = 0.0, maxTempOverall = 0.0;
    double steadyStateError = 0.0; // mean error over final 2 min [K]
    double recoveryMin = -1.0;     // time after 25 min to stay within 0.1 K
                                   // of 350 K; -1 = never recovered
    double coolantMean = 0.0;      // mean coolant temperature [K]
    double coolantTravel = 0.0;    // sum |du|: actuator effort / wear proxy [K]
    double saturationMin = 0.0;    // total time saturated [min]
};

struct Scenario {
    std::string category;          // tuning / robustness / sweep
    std::string name;
    double kp, ki, kd;
    double noiseSigma = 0.0;       // sensor noise std. dev. [K]
    double delayMin = 0.0;         // sensor delay [min]
    double uaAfter25 = 5.0e4;      // UA from 25 min on (degradation tests)
};

struct RunResult { std::vector<Sample> samples; Metrics metrics; };

Metrics computeMetrics(const std::vector<Sample>& s, bool runaway) {
    Metrics m;
    m.runaway = runaway;
    m.finalTemp = s.back().T;
    m.finalError = s.back().sp - s.back().T;
    m.coolantMin = m.coolantMax = s.front().u;
    m.minTempOverall = m.maxTempOverall = s.front().T;
    double lastViolation = -1.0, lastDistViolation = -1.0;
    double steadySum = 0.0;
    int saturated = 0, steadyCount = 0;
    for (std::size_t i = 0; i < s.size(); ++i) {
        const double e = s[i].sp - s[i].T;
        if (i > 0) {
            const double ePrev = s[i - 1].sp - s[i - 1].T;
            m.iae += 0.5 * kDt * (std::abs(e) + std::abs(ePrev));
            m.ise += 0.5 * kDt * (e * e + ePrev * ePrev);
            m.coolantTravel += std::abs(s[i].u - s[i - 1].u);
        }
        if (s[i].t >= 5.0) m.maxTemp = std::max(m.maxTemp, s[i].T);
        if (s[i].t >= 5.0 && s[i].t < 15.0 && std::abs(s[i].T - 355.0) > 0.1)
            lastViolation = s[i].t;
        if (s[i].t >= 25.0) {
            m.disturbanceDev = std::max(m.disturbanceDev, std::abs(s[i].T - 350.0));
            if (std::abs(s[i].T - 350.0) > 0.1) lastDistViolation = s[i].t;
        }
        if (s[i].t >= 38.0) { steadySum += e; ++steadyCount; }
        m.minTempOverall = std::min(m.minTempOverall, s[i].T);
        m.maxTempOverall = std::max(m.maxTempOverall, s[i].T);
        m.coolantMin = std::min(m.coolantMin, s[i].u);
        m.coolantMax = std::max(m.coolantMax, s[i].u);
        m.coolantMean += s[i].u;
        if (s[i].u <= kUMin + 1e-9 || s[i].u >= kUMax - 1e-9) ++saturated;
    }
    m.overshootPct = (m.maxTemp - 355.0) / 5.0 * 100.0;
    m.settlingMin = (lastViolation < 0.0) ? 0.0 : (lastViolation - 5.0 + kDt);
    m.recoveryMin = (std::abs(s.back().T - 350.0) > 0.1) ? -1.0
                    : (lastDistViolation < 0.0 ? 0.0 : lastDistViolation - 25.0 + kDt);
    m.steadyStateError = steadyCount ? steadySum / steadyCount : 0.0;
    m.coolantMean /= static_cast<double>(s.size());
    m.saturationPct = 100.0 * saturated / static_cast<double>(s.size());
    m.saturationMin = saturated * kDt;
    m.runaway = runaway || m.maxTempOverall > 400.0;  // >400 K = runaway excursion
    return m;
}

// Closed-loop simulation in the exact MATLAB loop order:
//   e=SP-T_measured; filtered derivative on error;
//   u_unsat=u_bias+Kp*e+integral+Kd*d_filt (integral includes Ki and is
//   updated after u); u=clamp(u_unsat,280,320); conditional integration:
//   integrate only if unsaturated, or error drives u off the active limit.
RunResult simulate(const Scenario& sc, const ReactorParams& p) {
    RunResult result;
    result.samples.reserve(kSamples);
    double CA = kCA0, T = kT0, integral = 0.0, dFilt = 0.0, ePrev = 0.0;
    bool first = true, runaway = false;
    const int delaySteps = static_cast<int>(std::round(sc.delayMin / kDt));
    std::mt19937 rng(42);  // fixed seed: reproducible sensor noise
    std::normal_distribution<double> noise(0.0, sc.noiseSigma > 0.0 ? sc.noiseSigma : 1.0);
    for (int i = 0; i < kSamples; ++i) {
        const double t = i * kDt, sp = setpointAt(t), Tf = feedTempAt(t);
        double measured = (delaySteps > 0 && i >= delaySteps)
                              ? result.samples[i - delaySteps].T : T;
        if (sc.noiseSigma > 0.0) measured += noise(rng);
        const double e = sp - measured;
        if (first) { ePrev = e; first = false; }
        dFilt += kDt * ((e - ePrev) / kDt - dFilt) / kTauD;
        const double pTerm = sc.kp * e, dTerm = sc.kd * dFilt;
        const double uUnsat = kTcNom + pTerm + integral + dTerm;
        const double u = std::clamp(uUnsat, kUMin, kUMax);
        if (u == uUnsat || (u == kUMax && e < 0.0) || (u == kUMin && e > 0.0))
            integral += sc.ki * e * kDt;  // conditional-integration anti-windup
        ePrev = e;
        result.samples.push_back({t, sp, T, CA, u, Tf, measured, pTerm, integral, dTerm});
        if (i == kSamples - 1) break;
        rk4Sample(CA, T, u, Tf, (t >= 25.0 ? sc.uaAfter25 : p.UA), p);
        if (!std::isfinite(T) || T > 600.0) {
            runaway = true;  // stop before overflow; flag and fill remainder
            T = std::min(T, 600.0);
            for (int j = i + 1; j < kSamples; ++j) {
                const double tj = j * kDt;
                result.samples.push_back({tj, setpointAt(tj), T, CA, u,
                                          feedTempAt(tj), T, pTerm, integral, dTerm});
            }
            break;
        }
    }
    result.metrics = computeMetrics(result.samples, runaway);
    return result;
}

// Open-loop comparison: coolant fixed at 300 K, same disturbance.
std::vector<std::pair<double, double>> simulateOpenLoop(const ReactorParams& p) {
    std::vector<std::pair<double, double>> out;
    out.reserve(kSamples);
    double CA = kCA0, T = kT0;
    for (int i = 0; i < kSamples; ++i) {
        out.emplace_back(CA, T);
        if (i < kSamples - 1) rk4Sample(CA, T, kTcNom, feedTempAt(i * kDt), p.UA, p);
    }
    return out;
}

void printMetrics(const std::string& label, const Metrics& m) {
    std::cout << label << "\n"
        << "  Max temperature after step : " << m.maxTemp << " K\n"
        << "  Overshoot                  : " << m.overshootPct << " %\n"
        << "  2% settling time           : " << m.settlingMin << " min\n"
        << "  IAE / ISE                  : " << m.iae << " K*min / " << m.ise << " K^2*min\n"
        << "  Max disturbance deviation  : " << m.disturbanceDev << " K"
        << " (recovery to 0.1 K band: " << m.recoveryMin << " min)\n"
        << "  Final / steady-state error : " << m.finalError << " K / "
        << m.steadyStateError << " K\n"
        << "  Temperature range overall  : " << m.minTempOverall << " to "
        << m.maxTempOverall << " K\n"
        << "  Coolant range / mean       : " << m.coolantMin << " to " << m.coolantMax
        << " K / " << m.coolantMean << " K, saturated " << m.saturationPct
        << " % (" << m.saturationMin << " min), travel " << m.coolantTravel << " K\n"
        << "  Thermal runaway            : " << (m.runaway ? "YES" : "no") << "\n";
}

void printScenarioLine(const Scenario& sc, const Metrics& m) {
    std::cout << std::left << std::setw(24) << sc.name << std::right
        << " maxT=" << std::setw(8) << m.maxTemp << " K, ov=" << std::setw(7)
        << m.overshootPct << "%, settle=" << m.settlingMin << " min, IAE=" << m.iae
        << ", ISE=" << m.ise << ", distDev=" << m.disturbanceDev
        << " K, recover=" << m.recoveryMin << " min, finalT=" << m.finalTemp
        << " K, ssErr=" << m.steadyStateError << " K, coolant=[" << m.coolantMin
        << "," << m.coolantMax << "] sat=" << m.saturationPct << "% travel="
        << m.coolantTravel << " K" << (m.runaway ? "  *** THERMAL RUNAWAY ***" : "") << "\n";
}

// ---------------------------------------------------------------------------
// Part 4: simplified nuclear thermal model
//   Cth*dT/dt = Qgen - UAeff*(T-Tcoolant), UAeff=UAmin+u*(UAmax-UAmin)
// ---------------------------------------------------------------------------
struct NuclearConfig { char id; double kp, ki, kd; };
struct NuclearSample { double t, T, u, qGen, uaMax; };
struct NuclearResult {
    NuclearConfig cfg;
    std::vector<NuclearSample> samples;
    double maxTemp = 0.0, finalTemp = 0.0, finalCooling = 0.0;
    double iae = 0.0, reachTime = -1.0, saturationPct = 0.0;
};

NuclearResult simulateNuclear(const NuclearConfig& cfg) {
    constexpr double Cth = 2.0e6, T0 = 90.0, target = 100.0, Tcool = 40.0;
    constexpr double UAmin = 3000.0, dt = 0.1;
    constexpr int N = 10001;  // t = 0, 0.1, ..., 1000 s
    constexpr double uBias = 0.5238;  // ASSUMPTION: see header, awaiting approval
    NuclearResult r;
    r.cfg = cfg;
    r.samples.reserve(N);
    double T = T0, integral = 0.0, ePrev = T0 - target;
    int saturated = 0;
    for (int i = 0; i < N; ++i) {
        const double t = i * dt;
        const double qGen = (t >= 500.0) ? 450000.0 : 400000.0;  // heat step [W]
        const double uaMax = (t >= 700.0) ? 7000.0 : 10000.0;    // capacity cut [W/K]
        const double e = T - target;  // hot -> more cooling
        const double uUnsat = uBias + cfg.kp * e + integral + cfg.kd * (e - ePrev) / dt;
        const double u = std::clamp(uUnsat, 0.0, 1.0);
        if (u == uUnsat || (u == 1.0 && e < 0.0) || (u == 0.0 && e > 0.0))
            integral += cfg.ki * e * dt;  // conditional-integration anti-windup
        ePrev = e;
        if (u <= 0.0 || u >= 1.0) ++saturated;
        r.samples.push_back({t, T, u, qGen, uaMax});
        r.maxTemp = std::max(r.maxTemp, T);
        if (r.reachTime < 0.0 && T >= 99.0) r.reachTime = t;
        if (i > 0) r.iae += 0.5 * dt * (std::abs(e) + std::abs(r.samples[i - 1].T - target));
        if (i == N - 1) break;
        auto dTdt = [&](double temp) {  // RK4, inputs held over the sample
            return (qGen - (UAmin + u * (uaMax - UAmin)) * (temp - Tcool)) / Cth;
        };
        const double k1 = dTdt(T), k2 = dTdt(T + 0.5 * dt * k1);
        const double k3 = dTdt(T + 0.5 * dt * k2), k4 = dTdt(T + dt * k3);
        T += dt / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
    }
    r.finalTemp = r.samples.back().T;
    r.finalCooling = r.samples.back().u;
    r.saturationPct = 100.0 * saturated / N;
    return r;
}

int gChecksPassed = 0, gChecksTotal = 0;
void check(const std::string& name, bool ok) {
    ++gChecksTotal;
    if (ok) ++gChecksPassed;
    std::cout << "  [" << (ok ? "PASS" : "FAIL") << "] " << name << "\n";
}

}  // namespace

int main() {
    std::cout << std::fixed << std::setprecision(3);
    const ReactorParams params;

    std::cout << "============================================================\n"
              << "PART 1: BASELINE -- jacketed CSTR PID (MATLAB-matched)\n"
              << "============================================================\n";
    const RunResult base = simulate({"baseline", "Baseline_PID", kKp, kKi, kKd}, params);
    const auto openLoop = simulateOpenLoop(params);
    printMetrics("Baseline PID (Kp=10, Ki=10, Kd=0.5, tauD=0.05):", base.metrics);
    double olMax = 0.0;
    for (const auto& s : openLoop) olMax = std::max(olMax, s.second);
    std::cout << "Open loop (coolant fixed at 300 K): max T = " << olMax
              << " K, final T = " << openLoop.back().second << " K\n";
    {
        std::ofstream csv("reactor_results.csv");
        if (!csv) { std::cerr << "Could not open reactor_results.csv\n"; return 1; }
        csv << "time_min,setpoint_K,temperature_K,concentration_mol_L,coolant_K,"
               "feed_temp_K,measured_K,p_term_K,i_term_K,d_term_K,"
               "open_loop_temperature_K,open_loop_concentration_mol_L,error_K\n";
        csv << std::fixed << std::setprecision(6);
        for (int i = 0; i < kSamples; ++i) {
            const Sample& s = base.samples[i];
            csv << s.t << ',' << s.sp << ',' << s.T << ',' << s.CA << ',' << s.u
                << ',' << s.Tf << ',' << s.measured << ',' << s.pTerm << ','
                << s.iTerm << ',' << s.dTerm << ',' << openLoop[i].second << ','
                << openLoop[i].first << ',' << (s.sp - s.T) << "\n";
        }
        std::cout << "Wrote reactor_results.csv with " << kSamples << " data rows.\n";
    }

    // ---- Parts 2-3: tuning comparison + robustness / threshold sweeps ----
    const std::vector<Scenario> scenarios = {
        // category, name, Kp, Ki, Kd, noiseSigma, delayMin, UA after 25 min
        {"tuning",     "P_only",               10.0, 0.0,  0.0},
        {"tuning",     "PI",                   10.0, 10.0, 0.0},
        {"tuning",     "PID_baseline",         10.0, 10.0, 0.5},
        {"tuning",     "PID_conservative",      5.0, 5.0,  0.25},
        {"tuning",     "PID_aggressive",       20.0, 20.0, 1.0},
        {"robustness", "PID_sensor_noise",     10.0, 10.0, 0.5, 0.2, 0.0, 5.0e4},
        {"robustness", "PID_UA_30000",         10.0, 10.0, 0.5, 0.0, 0.0, 3.0e4},
        {"robustness", "PID_delay_0min",       10.0, 10.0, 0.5, 0.0, 0.0, 5.0e4},
        {"robustness", "PID_delay_0.1min",     10.0, 10.0, 0.5, 0.0, 0.1, 5.0e4},
        {"robustness", "PID_delay_0.5min",     10.0, 10.0, 0.5, 0.0, 0.5, 5.0e4},
        {"sweep_UA",   "PID_UA_45000",         10.0, 10.0, 0.5, 0.0, 0.0, 4.5e4},
        {"sweep_UA",   "PID_UA_40000",         10.0, 10.0, 0.5, 0.0, 0.0, 4.0e4},
        {"sweep_UA",   "PID_UA_35000",         10.0, 10.0, 0.5, 0.0, 0.0, 3.5e4},
        {"sweep_delay","PID_delay_0.02min",    10.0, 10.0, 0.5, 0.0, 0.02, 5.0e4},
        {"sweep_delay","PID_delay_0.04min",    10.0, 10.0, 0.5, 0.0, 0.04, 5.0e4},
        {"sweep_delay","PID_delay_0.06min",    10.0, 10.0, 0.5, 0.0, 0.06, 5.0e4},
        {"sweep_delay","PID_delay_0.08min",    10.0, 10.0, 0.5, 0.0, 0.08, 5.0e4},
    };
    std::map<std::string, Metrics> byName;
    std::ofstream summary("experiment_summary.csv");
    if (!summary) { std::cerr << "Could not open experiment_summary.csv\n"; return 1; }
    summary << "category,scenario,Kp,Ki,Kd,noise_sigma_K,delay_min,UA_after_25min,"
               "max_temp_K,min_temp_K,overshoot_pct,settling_min,IAE_Kmin,ISE_K2min,"
               "disturbance_dev_K,recovery_min,final_temp_K,final_error_K,"
               "steady_state_error_K,coolant_min_K,coolant_max_K,coolant_mean_K,"
               "coolant_travel_K,saturation_pct,saturation_min,thermal_runaway\n";
    summary << std::fixed << std::setprecision(6);
    std::string currentCategory;
    for (const Scenario& sc : scenarios) {
        if (sc.category != currentCategory) {
            currentCategory = sc.category;
            std::cout << "\n============================================================\n";
            if (currentCategory == "tuning")
                std::cout << "PART 2: TUNING COMPARISON (extension)\n";
            else if (currentCategory == "robustness")
                std::cout << "PART 3: ROBUSTNESS -- noise / degradation / delay (extension)\n";
            else if (currentCategory == "sweep_UA")
                std::cout << "PART 3b: COOLING-DEGRADATION SWEEP, UA after 25 min (extension)\n";
            else
                std::cout << "PART 3c: SENSOR-DELAY SWEEP (extension)\n";
            std::cout << "============================================================\n";
        }
        const Metrics m = simulate(sc, params).metrics;
        byName[sc.name] = m;
        printScenarioLine(sc, m);
        summary << sc.category << ',' << sc.name << ',' << sc.kp << ',' << sc.ki << ','
                << sc.kd << ',' << sc.noiseSigma << ',' << sc.delayMin << ','
                << sc.uaAfter25 << ',' << m.maxTemp << ',' << m.minTempOverall << ','
                << m.overshootPct << ',' << m.settlingMin << ',' << m.iae << ',' << m.ise
                << ',' << m.disturbanceDev << ',' << m.recoveryMin << ',' << m.finalTemp
                << ',' << m.finalError << ',' << m.steadyStateError << ',' << m.coolantMin
                << ',' << m.coolantMax << ',' << m.coolantMean << ',' << m.coolantTravel
                << ',' << m.saturationPct << ',' << m.saturationMin << ','
                << (m.runaway ? 1 : 0) << "\n";
    }
    summary.close();
    std::cout << "Wrote experiment_summary.csv with " << scenarios.size() << " data rows.\n";
    // Threshold read-out from the sweeps.
    std::cout << "Thresholds: ";
    bool printed = false;
    for (double ua : {45000.0, 40000.0, 35000.0, 30000.0}) {
        const std::string key = "PID_UA_" + std::to_string(static_cast<int>(ua));
        if (byName.count(key) && byName[key].runaway) {
            std::cout << "cooling runaway begins at UA <= " << ua << " cal/(min K)";
            printed = true;
            break;
        }
    }
    if (!printed) std::cout << "no cooling runaway down to UA = 30000";
    std::cout << "; ";
    printed = false;
    for (const char* key : {"PID_delay_0.02min", "PID_delay_0.04min",
                            "PID_delay_0.06min", "PID_delay_0.08min", "PID_delay_0.1min"}) {
        if (byName.count(key) && byName[key].runaway) {
            std::cout << "delay runaway begins at " << key << " (see table above)";
            printed = true;
            break;
        }
    }
    if (!printed) std::cout << "no delay runaway up to 0.1 min";
    std::cout << ".\n";

    // ---- Part 4: nuclear thermal model ----
    std::cout << "\n============================================================\n"
              << "PART 4: SIMPLIFIED NUCLEAR THERMAL MODEL (separate model)\n"
              << "============================================================\n"
              << "Note: nominal cooling bias uBias=0.5238 + conditional anti-windup\n"
              << "is an assumption flagged for Rija's approval (see header).\n";
    const std::vector<NuclearConfig> configs = {
        {'A', 0.08, 0.0,   0.0},   // P only
        {'B', 0.08, 0.001, 0.0},   // PI (starting gains)
        {'C', 0.15, 0.001, 0.0},   // PI, stronger proportional
        {'D', 0.08, 0.001, 0.5},   // PID
    };
    std::vector<NuclearResult> nuclear;
    for (const NuclearConfig& cfg : configs) {
        nuclear.push_back(simulateNuclear(cfg));
        const NuclearResult& r = nuclear.back();
        std::cout << "Config " << cfg.id << " (Kp=" << cfg.kp << ", Ki=" << cfg.ki
                  << ", Kd=" << cfg.kd << "): maxT=" << r.maxTemp << " C, finalT="
                  << r.finalTemp << " C, finalCooling=" << r.finalCooling
                  << ", IAE=" << r.iae << " C*s, time to 99 C=" << r.reachTime
                  << " s, cooling saturated=" << r.saturationPct << " %\n";
    }
    std::size_t nuclearRows = 0;
    {
        std::ofstream csv("nuclear_thermal_results.csv");
        if (!csv) { std::cerr << "Could not open nuclear_thermal_results.csv\n"; return 1; }
        csv << "time_s,heat_generation_W,UA_max_W_per_K";
        for (const NuclearResult& r : nuclear)
            csv << ",temp_" << r.cfg.id << "_C,cooling_" << r.cfg.id;
        csv << "\n" << std::fixed << std::setprecision(6);
        nuclearRows = nuclear.front().samples.size();
        for (std::size_t i = 0; i < nuclearRows; ++i) {
            csv << nuclear[0].samples[i].t << ',' << nuclear[0].samples[i].qGen
                << ',' << nuclear[0].samples[i].uaMax;
            for (const NuclearResult& r : nuclear)
                csv << ',' << r.samples[i].T << ',' << r.samples[i].u;
            csv << "\n";
        }
        std::cout << "Wrote nuclear_thermal_results.csv with " << nuclearRows << " data rows.\n";
    }

    // ---- Part 5: self-validation ----
    std::cout << "\n============================================================\n"
              << "PART 5: SELF-VALIDATION CHECKS\n"
              << "============================================================\n";
    const Metrics& bm = base.metrics;
    check("Baseline max temp 355.813 K (MATLAB reference)", std::abs(bm.maxTemp - 355.813) < 0.01);
    check("Baseline overshoot 16.25 %", std::abs(bm.overshootPct - 16.25) < 0.05);
    check("Baseline settling 0.86 min", std::abs(bm.settlingMin - 0.86) < 0.011);
    check("Baseline IAE 1.783 / ISE 2.541", std::abs(bm.iae - 1.783) < 0.005 && std::abs(bm.ise - 2.541) < 0.005);
    check("Baseline disturbance deviation 0.221 K", std::abs(bm.disturbanceDev - 0.221) < 0.005);
    check("Baseline final error ~ 0", std::abs(bm.finalError) < 0.01);
    check("reactor_results.csv rows = 4001", base.samples.size() == 4001);
    check("nuclear_thermal_results.csv rows = 10001", nuclearRows == 10001);
    check("Coolant always within [280, 320] K",
          bm.coolantMin >= kUMin && bm.coolantMax <= kUMax);
    const Sample& last = base.samples.back();
    check("Final concentration in (0, 1) mol/L", last.CA > 0.0 && last.CA < 1.0);
    check("P-only offset larger than PID offset (integral action works)",
          std::abs(byName["P_only"].steadyStateError) >
          std::abs(byName["PID_baseline"].steadyStateError) + 0.1);
    bool nuclearBounded = true;
    for (const NuclearResult& r : nuclear)
        // 104.286 C = 40 + 450000/7000: equilibrium at max degraded cooling.
        nuclearBounded = nuclearBounded && r.finalTemp > 100.0 && r.finalTemp < 110.0;
    check("Nuclear finals above 100 C target (degraded capacity insufficient)",
          nuclearBounded);
    // Energy-balance sanity at the final (near-steady) baseline sample:
    // flow + reaction + jacket heat rates [cal/min] should sum to ~0.
    const double kFinal = params.k0 * std::exp(-params.ER / last.T);
    const double qFlow = params.rho * params.Cp * params.q * (last.Tf - last.T);
    const double qReaction = (-params.dH) * kFinal * last.CA * params.V;
    const double qJacket = params.UA * (last.u - last.T);
    const double residual = qFlow + qReaction + qJacket;
    std::cout << "  Energy balance at final sample [cal/min]: flow=" << qFlow
              << ", reaction=" << qReaction << ", jacket=" << qJacket
              << ", residual=" << residual << "\n";
    check("Energy-balance residual < 1% of reaction heat",
          std::abs(residual) < 0.01 * qReaction);
    std::cout << "Validation: " << gChecksPassed << "/" << gChecksTotal << " checks passed.\n";
    std::cout << "\nDone. In OnlineGDB, delete the generated .csv tabs before "
                 "re-running, or the next run may fail to overwrite them.\n";
    return (gChecksPassed == gChecksTotal) ? 0 : 1;
}
