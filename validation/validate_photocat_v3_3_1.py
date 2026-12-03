#!/usr/bin/env python3
"""
PhotoCat Studio v3.3.1 — Independent SciPy Numerical Validation Benchmark
=======================================================================
Benchmarks PhotoCat Studio v3.3.1's client-side JavaScript kinetic engine
(Gauss-Newton nonlinear PFO solver, 95% confidence intervals, RMSE in Ct/C0
space, origin-constrained PFO-Lin/PZO/PSO fits, k_BET, and Bolton E_EO)
against SciPy (`scipy.optimize.curve_fit` and `scipy.stats.t.ppf`).

Usage:
    python validate_photocat_v3_3_1.py
    python validate_photocat_v3_3_1.py --csv sample_MB_UVVis_matrix.csv
    python validate_photocat_v3_3_1.py --csv sample_MB_UVVis_matrix.csv --out benchmark_report.csv
"""

from __future__ import annotations

import argparse
import math
import os
import re
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
from scipy.stats import t as student_t


# =============================================================================
# 1. EXACT 1:1 PORT OF PHOTOCAT STUDIO v3.3.1 JAVASCRIPT ENGINE
# =============================================================================

# Embedded two-tailed 95% Student-t table from PhotoCat_Studio_v3_3_1.html
PHOTOCAT_STUDENT_T_95: Dict[int, float] = {
    1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571,
    6: 2.447,  7: 2.365, 8: 2.306, 9: 2.262, 10: 2.228,
    11: 2.201, 12: 2.179, 13: 2.160, 14: 2.145, 15: 2.131,
    16: 2.120, 17: 2.110, 18: 2.101, 19: 2.093, 20: 2.086,
    21: 2.080, 22: 2.074, 23: 2.069, 24: 2.064, 25: 2.060,
    26: 2.056, 27: 2.052, 28: 2.048, 29: 2.045, 30: 2.042,
}


def photocat_student_t95(df: int) -> float:
    if df <= 0:
        return float("nan")
    if df <= 30:
        return PHOTOCAT_STUDENT_T_95[df]
    z = 1.959963984540054
    v = float(df)
    z2 = z * z
    z3 = z2 * z
    z5 = z3 * z2
    z7 = z5 * z2
    return (
        z
        + (z3 + z) / (4.0 * v)
        + (5.0 * z5 + 16.0 * z3 + 3.0 * z) / (96.0 * v * v)
        + (3.0 * z7 + 19.0 * z5 + 17.0 * z3 - 15.0 * z) / (384.0 * v * v * v)
    )


def photocat_baseline_offset(wl: np.ndarray, abs_vals: np.ndarray, mode: str = "range_750_800", ref_wl: float = 780.0) -> float:
    if len(wl) == 0 or mode == "none":
        return 0.0
    if mode == "min_scan":
        return float(np.min(abs_vals))
    if mode == "range_750_800":
        mask = (wl >= 750.0) & (wl <= 800.0)
        if np.any(mask):
            return float(np.mean(abs_vals[mask]))
        return float(np.mean(abs_vals[-5:]))
    idx = int(np.argmin(np.abs(wl - ref_wl)))
    return float(abs_vals[idx])


def photocat_interpolate_abs(wl: np.ndarray, abs_vals: np.ndarray, target_wl: float) -> float:
    return float(np.interp(target_wl, wl, abs_vals))


def photocat_detect_peak(wl: np.ndarray, abs_vals: np.ndarray, win_min: float, win_max: float) -> Tuple[float, float]:
    mask = (wl >= win_min) & (wl <= win_max)
    sub_wl = wl[mask] if np.any(mask) else wl
    sub_abs = abs_vals[mask] if np.any(mask) else abs_vals
    idx = int(np.argmax(sub_abs))
    return float(sub_wl[idx]), float(sub_abs[idx])


def photocat_regression_through_origin(xs: np.ndarray, ys: np.ndarray) -> Tuple[float, float]:
    if len(xs) < 2:
        return 0.0, 0.0
    sum_xx = float(np.sum(xs * xs))
    sum_xy = float(np.sum(xs * ys))
    slope = sum_xy / sum_xx if sum_xx > 1e-14 else 0.0
    mean_y = float(np.mean(ys))
    ss_res = float(np.sum((ys - slope * xs) ** 2))
    ss_tot = float(np.sum((ys - mean_y) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 1e-14 else 0.0
    return slope, r2


def photocat_fit_nonlinear_pfo(ts: np.ndarray, ys: np.ndarray, k_init: float) -> Dict[str, Optional[float]]:
    """Direct 1:1 port of fitNonlinearPFO() from PhotoCat_Studio_v3_3_1.html."""
    n = len(ts)
    if n < 2:
        return {"k": 0.0, "se": 0.0, "ci95": 0.0, "r2": 0.0, "rmse": 0.0, "half_life": None}

    k = float(k_init) if (np.isfinite(k_init) and k_init > 0) else 0.01
    for _ in range(50):
        pred = np.exp(-k * ts)
        resid = ys - pred
        jac = -ts * pred
        jtj = float(np.sum(jac * jac))
        jtr = float(np.sum(jac * resid))
        if jtj < 1e-18:
            break
        delta = jtr / jtj
        k = max(0.0, k + delta)
        if abs(delta) < 1e-10:
            break

    pred = np.exp(-k * ts)
    resid = ys - pred
    sse = float(np.sum(resid ** 2))
    sst = float(np.sum((ys - np.mean(ys)) ** 2))
    jac = -ts * pred
    jtj_final = float(np.sum(jac * jac))

    df = max(1, n - 1)
    rmse = math.sqrt(sse / n)
    r2 = (1.0 - sse / sst) if sst > 1e-14 else 0.0
    s2 = sse / df
    se_k = math.sqrt(s2 / jtj_final) if jtj_final > 1e-18 else 0.0
    ci95 = photocat_student_t95(df) * se_k
    half_life = math.log(2.0) / k if k > 1e-6 else None

    return {"k": k, "se": se_k, "ci95": ci95, "r2": r2, "rmse": rmse, "half_life": half_life}


# =============================================================================
# 2. INDEPENDENT SCIPY REFERENCE SOLVER (GOLD STANDARD)
# =============================================================================

def _pfo_model(t: np.ndarray, k: float) -> np.ndarray:
    return np.exp(-k * t)


def _pfo_jacobian(t: np.ndarray, k: float) -> np.ndarray:
    return (-t * np.exp(-k * t))[:, np.newaxis]


def scipy_fit_nonlinear_pfo(ts: np.ndarray, ys: np.ndarray, k_init: float = 0.01) -> Dict[str, Optional[float]]:
    """Independent nonlinear least-squares benchmark using scipy.optimize.curve_fit."""
    n = len(ts)
    if n < 2:
        return {"k": 0.0, "se": 0.0, "ci95": 0.0, "r2": 0.0, "rmse": 0.0, "half_life": None}

    p0 = [float(k_init) if (np.isfinite(k_init) and k_init > 0) else 0.01]
    popt, pcov = curve_fit(
        _pfo_model,
        ts.astype(np.float64),
        ys.astype(np.float64),
        p0=p0,
        jac=_pfo_jacobian,
        bounds=(0.0, np.inf),
        method="trf",
        absolute_sigma=False,
        ftol=1e-14,
        xtol=1e-14,
        gtol=1e-14,
    )
    k = float(popt[0])
    se_k = float(np.sqrt(pcov[0, 0])) if np.isfinite(pcov[0, 0]) and pcov[0, 0] >= 0 else 0.0

    pred = _pfo_model(ts, k)
    resid = ys - pred
    sse = float(np.sum(resid ** 2))
    sst = float(np.sum((ys - np.mean(ys)) ** 2))

    df = max(1, n - 1)
    rmse = float(np.sqrt(np.mean(resid ** 2)))
    r2 = float(1.0 - sse / sst) if sst > 1e-14 else 0.0
    t_crit = float(student_t.ppf(0.975, df))
    ci95 = t_crit * se_k
    half_life = math.log(2.0) / k if k > 1e-6 else None

    return {"k": k, "se": se_k, "ci95": ci95, "r2": r2, "rmse": rmse, "half_life": half_life, "t_crit": t_crit}


# =============================================================================
# 3. DATASET LOADERS & SYNTHETIC PHOTOCAT DEMO GENERATORS
# =============================================================================

@dataclass
class ValidationCase:
    name: str
    times: np.ndarray          # Light-phase relative time tau (min)
    ct_c0: np.ndarray          # Normalized Ct / C0 (light phase)
    abs_light: np.ndarray      # Baseline-corrected peak absorbance (AU)
    lambda_max: float
    dark_ads_pct: float
    power_w: float
    volume_ml: float
    mass_mg: float
    bet_m2_g: float
    c0_mg_l: float
    exclude_low_abs_lin: bool = True


def parse_time_from_header(header: str) -> Tuple[float, str]:
    s = str(header).strip().lower()
    is_dark = bool(re.search(r"\b(dark|ads|adsorption|init|initial|blank|eq|equil)\b", s))
    hr = re.search(r"(-?\d+(?:\.\d+)?)\s*(?:h|hr|hrs|hour|hours)\b", s)
    if hr:
        t_val = float(hr.group(1)) * 60.0
        return t_val, ("dark" if t_val < 0 or is_dark else "light")
    mn = re.search(r"(-?\d+(?:\.\d+)?)\s*(?:min|mins|minute|minutes|m)\b", s)
    if mn:
        t_val = float(mn.group(1))
        if is_dark and t_val > 0:
            t_val = -t_val
        return t_val, ("dark" if t_val < 0 or is_dark else "light")
    num = re.search(r"(-?\d+(?:\.\d+)?)", s)
    if num:
        t_val = float(num.group(1))
        if is_dark and t_val > 0:
            t_val = -t_val
        return t_val, ("dark" if t_val < 0 or is_dark else "light")
    return 0.0, ("dark" if is_dark else "light")


def load_uvvis_matrix_csv(
    filepath: str,
    case_name: str,
    win_min: float = 580.0,
    win_max: float = 720.0,
    baseline_mode: str = "range_750_800",
    drop_first_light: bool = False,
    power_w: float = 150.0,
    volume_ml: float = 100.0,
    mass_mg: float = 50.0,
    bet_m2_g: float = 45.0,
    c0_mg_l: float = 10.0,
) -> ValidationCase:
    df = pd.read_csv(filepath)
    wl = df.iloc[:, 0].to_numpy(dtype=np.float64)
    order = np.argsort(wl)
    wl = wl[order]

    records = []
    for col in df.columns[1:]:
        t_min, phase = parse_time_from_header(col)
        raw_abs = df[col].to_numpy(dtype=np.float64)[order]
        offset = photocat_baseline_offset(wl, raw_abs, mode=baseline_mode)
        corr_abs = np.maximum(0.0, raw_abs - offset)
        pk_wl, _ = photocat_detect_peak(wl, corr_abs, win_min, win_max)
        records.append({"label": col, "t": t_min, "phase": phase, "corr": corr_abs, "pk_wl": pk_wl})

    records.sort(key=lambda r: r["t"])
    light_recs = [r for r in records if r["phase"] == "light" and r["t"] >= 0]
    if drop_first_light and len(light_recs) > 2:
        light_recs = light_recs[1:]

    dark_recs = [r for r in records if r["phase"] == "dark" or r["t"] < 0]
    ref_rec = light_recs[0] if light_recs else records[0]
    target_lambda = ref_rec["pk_wl"]

    a_init = max(1e-5, photocat_interpolate_abs(wl, dark_recs[0]["corr"], target_lambda)) if dark_recs else max(
        1e-5, photocat_interpolate_abs(wl, light_recs[0]["corr"], target_lambda)
    )
    a0 = max(1e-5, photocat_interpolate_abs(wl, light_recs[0]["corr"], target_lambda))
    dark_ads_pct = max(0.0, ((a_init - a0) / a_init) * 100.0) if dark_recs else 0.0

    t_start = light_recs[0]["t"]
    tau = np.array([max(0.0, r["t"] - t_start) for r in light_recs], dtype=np.float64)
    abs_light = np.array(
        [max(1e-5, photocat_interpolate_abs(wl, r["corr"], target_lambda)) for r in light_recs],
        dtype=np.float64,
    )
    ct_c0 = abs_light / a0

    return ValidationCase(
        name=case_name,
        times=tau,
        ct_c0=ct_c0,
        abs_light=abs_light,
        lambda_max=target_lambda,
        dark_ads_pct=dark_ads_pct,
        power_w=power_w,
        volume_ml=volume_ml,
        mass_mg=mass_mg,
        bet_m2_g=bet_m2_g,
        c0_mg_l=c0_mg_l,
    )


def synthesize_mb_spectrum(decay: float, shift_nm: float, inter_boost: float, drift: float) -> Tuple[np.ndarray, np.ndarray]:
    wl = np.arange(245, 801, 3, dtype=np.float64)
    main_c = 664.0 - shift_nm
    sh_c = 614.0 - shift_nm * 0.7
    main_pk = 1.46 * np.exp(-0.5 * ((wl - main_c) / 21.0) ** 2)
    shoulder = 0.64 * np.exp(-0.5 * ((wl - sh_c) / 26.0) ** 2)
    arom = 0.68 * np.exp(-0.5 * ((wl - 292.0) / 14.0) ** 2) * (0.28 + 0.72 * decay)
    interm = inter_boost * np.exp(-0.5 * ((wl - 288.0) / 15.0) ** 2)
    tail = 0.26 * np.exp(-(wl - 245.0) / 24.0) * (0.45 + 0.55 * decay)
    noise = np.sin(wl * 0.31 + decay * 19.0) * 0.0014
    abs_v = np.round(np.maximum(0.0, (main_pk + shoulder) * decay + arom + interm + tail + drift + noise), 4)
    return wl, abs_v


def synthesize_tc_spectrum(decay: float, drift: float) -> Tuple[np.ndarray, np.ndarray]:
    wl = np.arange(240, 551, 2, dtype=np.float64)
    main_pk = 2.08 * np.exp(-0.5 * ((wl - 357.0) / 24.0) ** 2)
    uv_pk = 1.75 * np.exp(-0.5 * ((wl - 275.0) / 18.0) ** 2)
    noise = np.sin(wl * 0.27 + decay * 13.0) * 0.0018
    abs_v = np.round(np.maximum(0.0, (main_pk + uv_pk * (0.35 + 0.65 * decay)) * decay + drift + noise), 4)
    return wl, abs_v


def build_builtin_demo_cases() -> List[ValidationCase]:
    """Reproduces PhotoCat Studio v3.3.1's exact Demo 1 & Demo 2 datasets plus an ultra-fast edge case."""
    cases: List[ValidationCase] = []

    # Demo 1: Bare ZnO & 5% CuO/ZnO Heterojunction
    times_d1 = [-30, 0, 15, 30, 45, 60, 75, 90, 105, 120]
    for label, k_true, dark_f, shift_max, inter_max, bet, drift_step in [
        ("Demo 1: Bare ZnO (MB)", 0.0074, 0.91, 1.4, 0.0, 32.0, 0.0),
        ("Demo 1: 5% CuO/ZnO (MB)", 0.0268, 0.88, 6.2, 0.19, 48.5, 0.0007),
    ]:
        recs = []
        for i, t in enumerate(times_d1):
            if t < 0:
                decay = 1.0
            elif t == 0:
                decay = dark_f
            else:
                decay = max(
                    0.012 if "CuO" in label else 0.02,
                    dark_f * math.exp(-k_true * t) + math.sin(i * (2.1 if "CuO" in label else 1.9)) * (0.003 if "CuO" in label else 0.005),
                )
            shift = (t / 120.0) * shift_max if t > 0 else 0.0
            inter = inter_max * math.sin((t / 120.0) * math.pi * 0.85) if t > 0 else 0.0
            drift = (0.015 if "CuO" in label else 0.014) + i * drift_step
            wl, raw = synthesize_mb_spectrum(decay, shift, inter, drift)
            corr = np.maximum(0.0, raw - photocat_baseline_offset(wl, raw, "range_750_800"))
            pk_wl, _ = photocat_detect_peak(wl, corr, 580.0, 720.0)
            recs.append((t, wl, corr, pk_wl))

        light = [r for r in recs if r[0] >= 0]
        dark = [r for r in recs if r[0] < 0]
        lam = light[0][3]
        a_init = max(1e-5, photocat_interpolate_abs(dark[0][1], dark[0][2], lam))
        a0 = max(1e-5, photocat_interpolate_abs(light[0][1], light[0][2], lam))
        tau = np.array([float(r[0]) for r in light])
        abs_l = np.array([max(1e-5, photocat_interpolate_abs(r[1], r[2], lam)) for r in light])
        cases.append(
            ValidationCase(
                name=label, times=tau, ct_c0=abs_l / a0, abs_light=abs_l,
                lambda_max=lam, dark_ads_pct=((a_init - a0) / a_init) * 100.0,
                power_w=300.0, volume_ml=100.0, mass_mg=50.0, bet_m2_g=bet, c0_mg_l=10.0,
            )
        )

    # Demo 2: Tetracycline (Pseudo-Zero-Order regime, A0 > 1.8 AU)
    times_d2 = [-30, 0, 15, 30, 45, 60, 75, 90]
    recs2 = []
    for i, t in enumerate(times_d2):
        dark_f = 0.94
        decay = 1.0 if t < 0 else (dark_f if t == 0 else max(0.15, dark_f * (1.0 - 0.0084 * t) + math.sin(i * 1.7) * 0.006))
        wl, raw = synthesize_tc_spectrum(decay, 0.012)
        corr = np.maximum(0.0, raw - photocat_baseline_offset(wl, raw, "min_scan"))
        pk_wl, _ = photocat_detect_peak(wl, corr, 315.0, 405.0)
        recs2.append((t, wl, corr, pk_wl))
    light2 = [r for r in recs2 if r[0] >= 0]
    dark2 = [r for r in recs2 if r[0] < 0]
    lam2 = light2[0][3]
    a_init2 = max(1e-5, photocat_interpolate_abs(dark2[0][1], dark2[0][2], lam2))
    a02 = max(1e-5, photocat_interpolate_abs(light2[0][1], light2[0][2], lam2))
    tau2 = np.array([float(r[0]) for r in light2])
    abs_l2 = np.array([max(1e-5, photocat_interpolate_abs(r[1], r[2], lam2)) for r in light2])
    cases.append(
        ValidationCase(
            name="Demo 2: BiVO4/g-C3N4 (TC, PZO)", times=tau2, ct_c0=abs_l2 / a02, abs_light=abs_l2,
            lambda_max=lam2, dark_ads_pct=((a_init2 - a02) / a_init2) * 100.0,
            power_w=150.0, volume_ml=100.0, mass_mg=40.0, bet_m2_g=62.0, c0_mg_l=25.0,
        )
    )

    # Edge Case: Fast decay with low-absorbance tail (< 0.03 AU)
    tau_fast = np.array([0, 5, 10, 15, 20, 30, 45, 60], dtype=np.float64)
    rng = np.random.default_rng(7)
    abs_fast = np.maximum(0.006, 1.30 * np.exp(-0.085 * tau_fast) + rng.normal(0.0, 0.004, size=len(tau_fast)))
    abs_fast[0] = 1.30
    cases.append(
        ValidationCase(
            name="Edge Case: Fast Decay (A_t < 0.03 AU tail)",
            times=tau_fast, ct_c0=abs_fast / abs_fast[0], abs_light=abs_fast,
            lambda_max=664.0, dark_ads_pct=0.0,
            power_w=100.0, volume_ml=100.0, mass_mg=25.0, bet_m2_g=80.0, c0_mg_l=10.0,
        )
    )
    # Edge Case 2: High-frequency sampling (n = 36, df = 35 > 30) to verify Cornish-Fisher t-quantile
    tau_hf = np.linspace(0.0, 105.0, 36, dtype=np.float64)
    rng_hf = np.random.default_rng(19)
    abs_hf = np.maximum(0.04, 1.40 * np.exp(-0.022 * tau_hf) + rng_hf.normal(0.0, 0.005, size=len(tau_hf)))
    abs_hf[0] = 1.40
    cases.append(
        ValidationCase(
            name="High-Freq Sampling (n=36, df=35)",
            times=tau_hf, ct_c0=abs_hf / abs_hf[0], abs_light=abs_hf,
            lambda_max=664.0, dark_ads_pct=0.0,
            power_w=150.0, volume_ml=100.0, mass_mg=50.0, bet_m2_g=45.0, c0_mg_l=10.0,
        )
    )
    return cases


# =============================================================================
# 4. BENCHMARK RUNNER
# =============================================================================

def run_benchmark(cases: List[ValidationCase], k_rtol: float = 1e-6, ci_rtol: float = 5e-4) -> pd.DataFrame:
    rows = []
    bolton_exact_const = 1000.0 * math.log(10.0) / 60.0  # 38.376418211645755
    bolton_photocat_const = 38.3764

    for c in cases:
        # Linearized PFO initial guess (matching PhotoCat v3.3.1 Beer-Lambert guard)
        mask_lin = (c.abs_light >= 0.03) if c.exclude_low_abs_lin else np.ones(len(c.times), dtype=bool)
        if np.sum(mask_lin) < 2:
            mask_lin = np.ones(len(c.times), dtype=bool)
        ln_y = np.log(1.0 / np.maximum(1e-5, c.ct_c0))
        k1_lin, _ = photocat_regression_through_origin(c.times[mask_lin], ln_y[mask_lin])
        k1_lin = max(0.0, k1_lin)

        # PhotoCat v3.3.1 solver vs SciPy curve_fit
        pc = photocat_fit_nonlinear_pfo(c.times, c.ct_c0, k_init=k1_lin if k1_lin > 0 else 0.01)
        sp = scipy_fit_nonlinear_pfo(c.times, c.ct_c0, k_init=k1_lin if k1_lin > 0 else 0.01)

        # Bolton E_EO comparison
        eeo_pc = (bolton_photocat_const * c.power_w) / (c.volume_ml * pc["k"]) if pc["k"] > 1e-5 else np.nan
        eeo_sp = (bolton_exact_const * c.power_w) / (c.volume_ml * sp["k"]) if sp["k"] > 1e-5 else np.nan

        # 4-model RMSE check (PFO-NL, PFO-Lin, PZO, PSO)
        rmse_pfo_lin = float(np.sqrt(np.mean((c.ct_c0 - np.exp(-k1_lin * c.times)) ** 2)))
        k0_norm, _ = photocat_regression_through_origin(c.times, c.ct_c0 - 1.0)
        k0_norm = max(0.0, -k0_norm)
        rmse_pzo = float(np.sqrt(np.mean((c.ct_c0 - np.maximum(0.0, 1.0 - k0_norm * c.times)) ** 2)))
        k2_norm, _ = photocat_regression_through_origin(c.times, (1.0 / np.maximum(1e-5, c.ct_c0)) - 1.0)
        k2_norm = max(0.0, k2_norm)
        rmse_pso = float(np.sqrt(np.mean((c.ct_c0 - 1.0 / (1.0 + k2_norm * c.times)) ** 2)))
        best_model = min(
            [("PFO-NL", pc["rmse"]), ("PFO-Lin", rmse_pfo_lin), ("PZO", rmse_pzo), ("PSO", rmse_pso)],
            key=lambda x: x[1],
        )[0]

        dk_abs = abs(pc["k"] - sp["k"])
        dk_rel = dk_abs / sp["k"] if sp["k"] > 0 else 0.0
        dse_rel = abs(pc["se"] - sp["se"]) / sp["se"] if sp["se"] > 0 else 0.0
        dci_abs = abs(pc["ci95"] - sp["ci95"])
        dci_rel = dci_abs / sp["ci95"] if sp["ci95"] > 0 else 0.0
        drmse_abs = abs(pc["rmse"] - sp["rmse"])
        deeo_rel = abs(eeo_pc - eeo_sp) / eeo_sp if np.isfinite(eeo_sp) and eeo_sp > 0 else 0.0

        passed = (dk_rel <= k_rtol) and (dse_rel <= 1e-5) and (dci_rel <= ci_rtol) and (drmse_abs <= 1e-9)

        rows.append({
            "Dataset": c.name,
            "n_light": len(c.times),
            "Lambda_nm": round(c.lambda_max, 1),
            "k1_PhotoCat": pc["k"],
            "k1_SciPy": sp["k"],
            "RelDiff_k1": dk_rel,
            "SE_PhotoCat": pc["se"],
            "SE_SciPy": sp["se"],
            "CI95_PhotoCat": pc["ci95"],
            "CI95_SciPy": sp["ci95"],
            "RelDiff_CI95": dci_rel,
            "RMSE_PhotoCat": pc["rmse"],
            "RMSE_SciPy": sp["rmse"],
            "AbsDiff_RMSE": drmse_abs,
            "R2_NL": pc["r2"],
            "LinBias_Pct": ((k1_lin - pc["k"]) / pc["k"] * 100.0) if pc["k"] > 1e-6 else 0.0,
            "Best_Model": best_model,
            "EEO_PhotoCat": eeo_pc,
            "EEO_SciPy": eeo_sp,
            "RelDiff_EEO": deeo_rel,
            "Status": "PASS" if passed else "FAIL",
        })

    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description="Benchmark PhotoCat Studio v3.3.1 against SciPy curve_fit.")
    parser.add_argument("--csv", type=str, default="sample_MB_UVVis_matrix.csv", help="Path to a multi-column UV-Vis CSV matrix.")
    parser.add_argument("--out", type=str, default="photocat_v3_3_1_validation_results.csv", help="Output CSV path for the benchmark report.")
    args = parser.parse_args()

    cases: List[ValidationCase] = []
    if args.csv and os.path.exists(args.csv):
        cases.append(load_uvvis_matrix_csv(args.csv, case_name=f"CSV: {os.path.basename(args.csv)} (full)"))
        cases.append(
            load_uvvis_matrix_csv(
                args.csv,
                case_name=f"CSV: {os.path.basename(args.csv)} (tStart=15m)",
                drop_first_light=True,
            )
        )
    cases.extend(build_builtin_demo_cases())

    df = run_benchmark(cases)
    df.to_csv(args.out, index=False)

    pd.set_option("display.max_columns", None)
    pd.set_option("display.width", 160)
    summary_cols = [
        "Dataset", "n_light", "k1_PhotoCat", "k1_SciPy", "RelDiff_k1",
        "CI95_PhotoCat", "CI95_SciPy", "RelDiff_CI95", "RMSE_PhotoCat",
        "AbsDiff_RMSE", "LinBias_Pct", "Best_Model", "Status",
    ]
    print("\n=== PhotoCat Studio v3.3.1 vs. SciPy curve_fit Validation Benchmark ===")
    print(df[summary_cols].to_string(index=False))
    print(f"\nSaved full benchmark table to: {args.out}")

    failed = df[df["Status"] != "PASS"]
    if len(failed) > 0:
        raise SystemExit(f"Validation FAILED on {len(failed)} dataset(s).")
    print(f"ALL {len(df)} VALIDATION CASES PASSED.")


if __name__ == "__main__":
    main()
