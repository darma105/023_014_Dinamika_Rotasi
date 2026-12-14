"""Simulator Dinamika Rotasi Bilah Kipas Berbasis Python (Model Motor DC Ideal).

Model fisika murni tanpa derau listrik, tanpa getaran unbalance, dan tanpa
gesekan bantalan (tau_gesek = 0):
- Rotor komposit: hub silinder pejal + N bilah pelat persegi (Teorema Steiner).
- Torsi hambat aerodinamika kuadratik pada rentang fisik [r_hub, R_tip].
- Motor DC ideal terkopel (Kt = Ke): input Tegangan V, Kecepatan Tanpa Beban
  n_nl (RPM), Arus Stall I_stall, dan Torsi Stall tau_stall yang konsisten
  secara elektromekanika (V = Ia*Ra + Ke*omega, tau = Kt*Ia).
- Solusi analitik eksak Riccati & solver RK4 terkopel 5-keadaan
  (theta, omega, E_elec, E_cu, E_drag).
- Dua eksperimen terkontrol: variasi panjang bilah L_b dan variasi tegangan V.
- 5 uji konsistensi internal termasuk studi konvergensi RK4 orde O(dt^4).
- Antarmuka GUI Tkinter (4 tab) + CLI 1 perintah + ekspor Gnuplot 6.0 (5 PDF).
"""

from __future__ import annotations

import argparse
import math
import os
import shutil
import subprocess
import sys
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np


# =============================================================================
# 1. PARAMETER & STRUKTUR DATA
# =============================================================================

@dataclass
class IdealFanParams:
    """Parameter geometri kipas, fluida udara, dan motor DC ideal terkopel."""
    # Geometri rotor (acuan modul Fisika Terapan Part 1)
    n_blades: int = 3
    m_hub: float = 0.020        # kg (20 g)
    r_hub: float = 0.015        # m  (1.5 cm)
    blade_width: float = 0.025  # m  (2.5 cm)
    pitch_deg: float = 30.0     # derajat

    # Sifat fluida udara ideal (kuasi-stasioner)
    rho_air: float = 1.20       # kg/m^3
    cd_aero: float = 1.10       # koefisien seret efektif

    # Spesifikasi Motor DC Ideal Terkopel (Kt = Ke)
    v_nom: float = 12.0         # Tegangan nominal motor (V)
    v_supply: float = 12.0      # Tegangan suplai aktual yang disetel (V)
    rpm_no_load_nom: float = 3000.0  # Kecepatan tanpa beban pada V_nom (RPM)
    i_stall_nom: float = 1.20   # Arus stall pada V_nom (A)

    # Pengaturan integrasi numerik
    n_rk4_steps: int = 1200

    @property
    def omega_nl_nom(self) -> float:
        return 2.0 * math.pi * self.rpm_no_load_nom / 60.0

    @property
    def ke(self) -> float:
        """Konstanta GGL balik Ke (V.s/rad), sama dengan Kt pada motor ideal."""
        return self.v_nom / self.omega_nl_nom

    @property
    def kt(self) -> float:
        """Konstanta torsi Kt (N.m/A) = Ke pada motor DC ideal."""
        return self.ke

    @property
    def ra(self) -> float:
        """Resistansi jangkar efektif Ra (Ohm)."""
        return self.v_nom / self.i_stall_nom

    @property
    def i_stall(self) -> float:
        """Arus stall pada tegangan suplai V_supply (A)."""
        return self.v_supply / self.ra

    @property
    def tau_stall(self) -> float:
        """Torsi stall pada tegangan suplai V_supply (N.m)."""
        return self.kt * self.i_stall

    @property
    def omega_no_load(self) -> float:
        """Kecepatan sudut tanpa beban pada V_supply (rad/s)."""
        return self.v_supply / self.ke

    @property
    def rpm_no_load(self) -> float:
        return self.omega_no_load * 60.0 / (2.0 * math.pi)

    @property
    def b_emf(self) -> float:
        """Koefisien redaman elektromekanik b = Kt*Ke/Ra (N.m.s/rad)."""
        return (self.kt * self.ke) / self.ra


DEFAULT_BLADE_VARIATIONS: List[Tuple[float, float]] = [
    # (L_b [cm], m_b [g]) — kerapatan linear konstan 1.2 g/cm
    (6.0, 7.2),
    (8.0, 9.6),
    (10.0, 12.0),
    (12.0, 14.4),
]

DEFAULT_VOLTAGE_LEVELS: List[float] = [6.0, 9.0, 12.0, 15.0]
DEFAULT_CONVERGENCE_STEPS: List[int] = [25, 50, 100, 200, 400, 800, 1200]


# =============================================================================
# 2. MESIN FISIKA MURNI (STEINER, AERODINAMIKA, SIMPSON, RICCATI, RK4)
# =============================================================================

def simpson_integral(func, a: float, b: float, n: int = 2000) -> float:
    """Integrasi numerik kaidah Simpson 1/3 (Modul §1.9.3, Kode K-2, hlm. 34)."""
    if n % 2 != 0:
        n += 1
    x = np.linspace(a, b, n + 1)
    y = func(x)
    h = (b - a) / n
    return float((h / 3.0) * (y[0] + y[-1] + 4.0 * np.sum(y[1:-1:2]) + 2.0 * np.sum(y[2:-1:2])))


def compute_rotor_geometry(params: IdealFanParams, lb_m: float, mb_kg: float) -> Dict[str, float]:
    """Menghitung momen inersia komposit (Steiner), k, beta, dan koefisien drag."""
    r_hub = params.r_hub
    r_tip = r_hub + lb_m
    w = params.blade_width

    i_hub = 0.5 * params.m_hub * (r_hub ** 2)
    d_b = r_hub + 0.5 * lb_m
    i_blade_cm = (1.0 / 12.0) * mb_kg * (lb_m ** 2 + w ** 2)
    i_blade = i_blade_cm + mb_kg * (d_b ** 2)
    i_total = i_hub + params.n_blades * i_blade

    # Verifikasi integral kontinu satu bilah pada [r_hub, r_tip]
    i_blade_simpson = (mb_kg / lb_m) * simpson_integral(
        lambda x: x ** 2 + (w ** 2) / 12.0, r_hub, r_tip, n=2000
    )

    m_total = params.m_hub + params.n_blades * mb_kg
    k_gyr = math.sqrt(i_total / m_total)
    beta = i_total / (m_total * (r_tip ** 2))

    # Aerodinamika hambat kuadratik pada [r_hub, R_tip]
    sin_p = math.sin(math.radians(params.pitch_deg))
    k_aero = 0.125 * params.n_blades * params.rho_air * params.cd_aero * w * sin_p
    g4 = (r_tip ** 4) - (r_hub ** 4)
    c_d = k_aero * g4

    # Verifikasi Simpson untuk koefisien torsi hambat c_d
    c_d_simpson = params.n_blades * 0.5 * params.rho_air * params.cd_aero * w * sin_p * simpson_integral(
        lambda r: r ** 3, r_hub, r_tip, n=2000
    )

    return {
        "L_b": lb_m,
        "m_b": mb_kg,
        "R_tip": r_tip,
        "d_b": d_b,
        "I_hub": i_hub,
        "I_blade": i_blade,
        "I_blade_simpson": i_blade_simpson,
        "I_total": i_total,
        "M_total": m_total,
        "k_gyr": k_gyr,
        "beta": beta,
        "k_aero": k_aero,
        "G4": g4,
        "c_d": c_d,
        "c_d_simpson": c_d_simpson,
    }


def analytic_steady_and_transient(
    i_total: float, c_d: float, tau_stall: float, b_emf: float
) -> Dict[str, float]:
    """Solusi analitik eksak Riccati untuk I d(omega)/dt = tau_stall - b*omega - c_d*omega^2."""
    disc = math.sqrt(b_emf ** 2 + 4.0 * c_d * tau_stall)
    omega_plus = (-b_emf + disc) / (2.0 * c_d)
    omega_minus = (-b_emf - disc) / (2.0 * c_d)
    ratio = omega_plus / omega_minus  # bernilai negatif
    t95 = (i_total / disc) * math.log(20.0 * (1.0 - 0.95 * ratio))
    return {
        "disc": disc,
        "omega_ss": omega_plus,
        "omega_minus": omega_minus,
        "ratio": ratio,
        "t95_anal": t95,
    }


def evaluate_analytic_omega(t_arr: np.ndarray, i_total: float, anal: Dict[str, float]) -> np.ndarray:
    """Evaluasi kurva analitik eksak omega(t) pada array waktu t_arr."""
    exp_term = np.exp(-anal["disc"] * t_arr / i_total)
    return anal["omega_ss"] * (1.0 - exp_term) / (1.0 - anal["ratio"] * exp_term)


def solve_rk4_ideal_motor(
    params: IdealFanParams,
    i_total: float,
    c_d: float,
    t_max: float,
    n_steps: int,
) -> Dict[str, np.ndarray]:
    """Solver RK4 terkopel 5-keadaan: y = [theta, omega, E_elec, E_cu, E_drag]."""
    t = np.linspace(0.0, t_max, n_steps + 1)
    dt = t_max / n_steps

    v_s = params.v_supply
    ke = params.ke
    kt = params.kt
    ra = params.ra

    def deriv(y: np.ndarray) -> np.ndarray:
        w = y[1]
        ia = (v_s - ke * w) / ra
        tau_m = kt * ia
        tau_d = c_d * (w ** 2)
        alpha = (tau_m - tau_d) / i_total
        p_elec = v_s * ia
        p_cu = (ia ** 2) * ra
        p_drag = tau_d * w
        return np.array([w, alpha, p_elec, p_cu, p_drag], dtype=float)

    states = np.zeros((n_steps + 1, 5), dtype=float)
    y = np.zeros(5, dtype=float)
    for k in range(n_steps):
        k1 = deriv(y)
        k2 = deriv(y + 0.5 * dt * k1)
        k3 = deriv(y + 0.5 * dt * k2)
        k4 = deriv(y + dt * k3)
        y = y + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        states[k + 1] = y

    theta = states[:, 0]
    omega = states[:, 1]
    e_elec = states[:, 2]
    e_cu = states[:, 3]
    e_drag = states[:, 4]

    i_a = (v_s - ke * omega) / ra
    tau_motor = kt * i_a
    tau_drag = c_d * (omega ** 2)
    k_rot = 0.5 * i_total * (omega ** 2)
    p_elec = v_s * i_a
    p_mech = tau_motor * omega
    p_cu = (i_a ** 2) * ra
    p_drag = tau_drag * omega

    return {
        "t": t,
        "theta": theta,
        "omega": omega,
        "i_a": i_a,
        "tau_motor": tau_motor,
        "tau_drag": tau_drag,
        "k_rot": k_rot,
        "p_elec": p_elec,
        "p_mech": p_mech,
        "p_cu": p_cu,
        "p_drag": p_drag,
        "e_elec": e_elec,
        "e_cu": e_cu,
        "e_drag": e_drag,
    }


def interpolate_crossing_time(t: np.ndarray, y: np.ndarray, target: float) -> float:
    """Interpolasi linear waktu saat kurva y(t) pertama kali mencapai target."""
    idx = np.where(y >= target)[0]
    if len(idx) == 0:
        return float(t[-1])
    i = int(idx[0])
    if i == 0:
        return float(t[0])
    y0, y1 = float(y[i - 1]), float(y[i])
    t0, t1 = float(t[i - 1]), float(t[i])
    if abs(y1 - y0) < 1e-15:
        return t1
    return t0 + (target - y0) * (t1 - t0) / (y1 - y0)


# =============================================================================
# 3. STUDI TERKONTROL & VERIFIKASI KONVERGENSI
# =============================================================================

def run_voltage_variation_study(
    params: IdealFanParams,
    ref_lb_cm: float = 10.0,
    ref_mb_g: float = 12.0,
    voltages: Optional[List[float]] = None,
) -> Dict[str, object]:
    """Eksperimen 2 terkontrol: variasi tegangan suplai V pada L_b tetap (I_total tetap)."""
    if voltages is None:
        voltages = list(DEFAULT_VOLTAGE_LEVELS)

    geom = compute_rotor_geometry(params, ref_lb_cm / 100.0, ref_mb_g / 1000.0)
    rows: List[Dict[str, float]] = []

    for v in voltages:
        p_v = IdealFanParams(
            n_blades=params.n_blades,
            m_hub=params.m_hub,
            r_hub=params.r_hub,
            blade_width=params.blade_width,
            pitch_deg=params.pitch_deg,
            rho_air=params.rho_air,
            cd_aero=params.cd_aero,
            v_nom=params.v_nom,
            v_supply=v,
            rpm_no_load_nom=params.rpm_no_load_nom,
            i_stall_nom=params.i_stall_nom,
            n_rk4_steps=params.n_rk4_steps,
        )
        anal = analytic_steady_and_transient(geom["I_total"], geom["c_d"], p_v.tau_stall, p_v.b_emf)
        w_ss = anal["omega_ss"]
        ia_ss = (v - p_v.ke * w_ss) / p_v.ra
        tau_ss = p_v.kt * ia_ss
        p_elec_ss = v * ia_ss
        p_mech_ss = tau_ss * w_ss
        eff_pct = 100.0 * p_mech_ss / p_elec_ss if p_elec_ss > 0 else 0.0
        k_rot_ss = 0.5 * geom["I_total"] * (w_ss ** 2)

        rows.append({
            "V": v,
            "i_stall": p_v.i_stall,
            "tau_stall": p_v.tau_stall,
            "omega_nl": p_v.omega_no_load,
            "omega_ss": w_ss,
            "rpm_ss": w_ss * 60.0 / (2.0 * math.pi),
            "ia_ss": ia_ss,
            "tau_ss": tau_ss,
            "t95": anal["t95_anal"],
            "k_rot_ss": k_rot_ss,
            "p_elec_ss": p_elec_ss,
            "p_mech_ss": p_mech_ss,
            "eff_pct": eff_pct,
        })

    # Kurva kontinu omega_ss(L_b) dan ia_ss(L_b) untuk tiap tegangan
    lb_grid_cm = np.linspace(5.5, 13.0, 150)
    curves: Dict[float, Dict[str, np.ndarray]] = {}
    for v in voltages:
        p_v = IdealFanParams(
            n_blades=params.n_blades,
            m_hub=params.m_hub,
            r_hub=params.r_hub,
            blade_width=params.blade_width,
            pitch_deg=params.pitch_deg,
            rho_air=params.rho_air,
            cd_aero=params.cd_aero,
            v_nom=params.v_nom,
            v_supply=v,
            rpm_no_load_nom=params.rpm_no_load_nom,
            i_stall_nom=params.i_stall_nom,
            n_rk4_steps=params.n_rk4_steps,
        )
        w_list, ia_list = [], []
        for lb_cm in lb_grid_cm:
            mb_kg = (1.2 * lb_cm) / 1000.0
            g = compute_rotor_geometry(p_v, lb_cm / 100.0, mb_kg)
            a = analytic_steady_and_transient(g["I_total"], g["c_d"], p_v.tau_stall, p_v.b_emf)
            w = a["omega_ss"]
            w_list.append(w)
            ia_list.append((v - p_v.ke * w) / p_v.ra)
        curves[v] = {"omega": np.array(w_list), "ia": np.array(ia_list)}

    return {
        "ref_lb_cm": ref_lb_cm,
        "I_total": geom["I_total"],
        "c_d": geom["c_d"],
        "rows": rows,
        "lb_grid_cm": lb_grid_cm,
        "curves": curves,
    }


def run_rk4_convergence_study(
    params: IdealFanParams,
    i_total: float,
    c_d: float,
    t_max: float,
    step_list: Optional[List[int]] = None,
) -> Dict[str, object]:
    """Studi konvergensi langkah waktu RK4 pada 7 grid untuk memverifikasi orde O(dt^4)."""
    if step_list is None:
        step_list = list(DEFAULT_CONVERGENCE_STEPS)

    anal = analytic_steady_and_transient(i_total, c_d, params.tau_stall, params.b_emf)
    rows: List[Dict[str, float]] = []
    prev_dt: Optional[float] = None
    prev_err: Optional[float] = None

    for n_st in step_list:
        dt = t_max / n_st
        sol = solve_rk4_ideal_motor(params, i_total, c_d, t_max, n_st)
        w_anal = evaluate_analytic_omega(sol["t"], i_total, anal)
        err_inf = float(np.max(np.abs(sol["omega"] - w_anal)))
        e_res = abs(sol["e_elec"][-1] - (sol["k_rot"][-1] + sol["e_cu"][-1] + sol["e_drag"][-1]))
        e_rel = float(e_res / max(sol["e_elec"][-1], 1e-15))

        order_p = float("nan")
        if prev_dt is not None and prev_err is not None and err_inf > 0.0:
            order_p = math.log(prev_err / err_inf) / math.log(prev_dt / dt)

        rows.append({
            "n_steps": float(n_st),
            "dt": dt,
            "err_inf": err_inf,
            "energy_rel": e_rel,
            "order_p": order_p,
        })
        prev_dt = dt
        prev_err = err_inf

    final_order = rows[-1]["order_p"]
    return {"t_max": t_max, "rows": rows, "final_order": final_order}


def run_full_simulation(
    params: Optional[IdealFanParams] = None,
    blade_variations: Optional[List[Tuple[float, float]]] = None,
    voltages: Optional[List[float]] = None,
) -> Dict[str, object]:
    """Menjalankan seluruh simulasi ideal, 2 studi terkontrol, dan 5 uji konsistensi."""
    if params is None:
        params = IdealFanParams()
    if blade_variations is None:
        blade_variations = list(DEFAULT_BLADE_VARIATIONS)
    if voltages is None:
        voltages = list(DEFAULT_VOLTAGE_LEVELS)

    # Hitung solusi analitik semua variasi terlebih dahulu agar t_max seragam
    geoms = [compute_rotor_geometry(params, lb / 100.0, mb / 1000.0) for lb, mb in blade_variations]
    anals = [
        analytic_steady_and_transient(g["I_total"], g["c_d"], params.tau_stall, params.b_emf)
        for g in geoms
    ]
    t_max = 1.8 * max(a["t95_anal"] for a in anals)

    blade_results: List[Dict[str, object]] = []
    max_steiner_diff = 0.0
    max_drag_diff = 0.0
    max_rk4_err = 0.0
    max_energy_rel = 0.0

    for (lb_cm, mb_g), g, a in zip(blade_variations, geoms, anals):
        sol = solve_rk4_ideal_motor(params, g["I_total"], g["c_d"], t_max, params.n_rk4_steps)
        w_anal = evaluate_analytic_omega(sol["t"], g["I_total"], a)
        rk4_err = float(np.max(np.abs(sol["omega"] - w_anal)))
        t95_num = interpolate_crossing_time(sol["t"], sol["omega"], 0.95 * a["omega_ss"])

        w_ss = a["omega_ss"]
        ia_ss = (params.v_supply - params.ke * w_ss) / params.ra
        tau_ss = params.kt * ia_ss
        k_rot_ss = 0.5 * g["I_total"] * (w_ss ** 2)
        p_elec_ss = params.v_supply * ia_ss
        p_mech_ss = tau_ss * w_ss
        p_cu_ss = (ia_ss ** 2) * params.ra
        eff_ss = 100.0 * p_mech_ss / p_elec_ss if p_elec_ss > 0 else 0.0

        e_bal_abs = float(
            np.max(np.abs(sol["e_elec"] - (sol["k_rot"] + sol["e_cu"] + sol["e_drag"])))
        )
        e_bal_rel = e_bal_abs / max(float(sol["e_elec"][-1]), 1e-15)

        steiner_diff = abs(g["I_blade"] - g["I_blade_simpson"])
        drag_diff = abs(g["c_d"] - g["c_d_simpson"])

        max_steiner_diff = max(max_steiner_diff, steiner_diff)
        max_drag_diff = max(max_drag_diff, drag_diff)
        max_rk4_err = max(max_rk4_err, rk4_err)
        max_energy_rel = max(max_energy_rel, e_bal_rel)

        blade_results.append({
            "lb_cm": lb_cm,
            "mb_g": mb_g,
            "geom": g,
            "anal": a,
            "sol": sol,
            "w_anal_curve": w_anal,
            "rk4_err": rk4_err,
            "t95_num": t95_num,
            "omega_ss": w_ss,
            "rpm_ss": w_ss * 60.0 / (2.0 * math.pi),
            "ia_ss": ia_ss,
            "tau_ss": tau_ss,
            "k_rot_ss": k_rot_ss,
            "p_elec_ss": p_elec_ss,
            "p_mech_ss": p_mech_ss,
            "p_cu_ss": p_cu_ss,
            "eff_ss": eff_ss,
            "e_bal_rel": e_bal_rel,
        })

    # Eksperimen 2 terkontrol: variasi tegangan pada variasi #3 (L_b = 10.0 cm jika ada)
    ref_idx = 2 if len(blade_variations) >= 3 else 0
    ref_lb_cm, ref_mb_g = blade_variations[ref_idx]
    voltage_study = run_voltage_variation_study(params, ref_lb_cm, ref_mb_g, voltages)

    # Studi konvergensi RK4 pada variasi acuan
    ref_g = geoms[ref_idx]
    conv_study = run_rk4_convergence_study(params, ref_g["I_total"], ref_g["c_d"], t_max)

    checks = [
        {
            "id": "steiner_vs_simpson",
            "label": "1. Steiner vs Integrasi Simpson (kg.m^2)",
            "value": max_steiner_diff,
            "tol": 1e-12,
            "passed": max_steiner_diff < 1e-12,
        },
        {
            "id": "drag_vs_simpson",
            "label": "2. Drag Analitik vs Simpson (N.m.s^2)",
            "value": max_drag_diff,
            "tol": 1e-12,
            "passed": max_drag_diff < 1e-12,
        },
        {
            "id": "rk4_vs_analytic",
            "label": "3. RK4 vs Solusi Analitik Riccati (rad/s)",
            "value": max_rk4_err,
            "tol": 1e-6,
            "passed": max_rk4_err < 1e-6,
        },
        {
            "id": "energy_balance",
            "label": "4. Neraca Energi Elektromekanik (relatif)",
            "value": max_energy_rel,
            "tol": 1e-8,
            "passed": max_energy_rel < 1e-8,
        },
        {
            "id": "rk4_order",
            "label": "5. Orde Konvergensi Empiris RK4 (p ~ 4.00)",
            "value": conv_study["final_order"],
            "tol": 0.05,
            "passed": abs(conv_study["final_order"] - 4.0) < 0.05,
        },
    ]

    return {
        "params": params,
        "t_max": t_max,
        "blade_results": blade_results,
        "voltage_study": voltage_study,
        "conv_study": conv_study,
        "checks": checks,
        "all_passed": all(c["passed"] for c in checks),
    }


# =============================================================================
# 4. LAPORAN TEKS & EKSPOR GNUPLOT (5 GRAFIK VEKTOR PDF)
# =============================================================================

def format_simulation_report(res: Dict[str, object]) -> str:
    """Menyusun laporan numerik lengkap siap kutip untuk paper & verifikasi."""
    p: IdealFanParams = res["params"]
    lines: List[str] = []
    lines.append("=" * 86)
    lines.append("LAPORAN SIMULASI DINAMIKA ROTASI BILAH KIPAS (MODEL MOTOR DC IDEAL TERKOPEL)")
    lines.append("=" * 86)
    lines.append("[1] PARAMETER MOTOR DC IDEAL (Kt = Ke, tau_gesek = 0, TANPA DERAU & GETARAN)")
    lines.append(
        f"  Tegangan suplai V        = {p.v_supply:.2f} V  (nominal V_nom = {p.v_nom:.2f} V)"
    )
    lines.append(
        f"  Kecepatan tanpa beban    = {p.rpm_no_load:.1f} RPM ({p.omega_no_load:.4f} rad/s)"
    )
    lines.append(
        f"  Arus stall I_stall       = {p.i_stall:.4f} A  | Resistansi Ra = {p.ra:.4f} Ohm"
    )
    lines.append(
        f"  Torsi stall tau_stall    = {p.tau_stall:.6f} N.m | Kt = Ke = {p.ke:.6f} N.m/A"
    )
    lines.append(
        f"  Redaman GGL balik b      = {p.b_emf:.6e} N.m.s/rad"
    )
    lines.append(
        f"  Geometri hub & bilah     = N={p.n_blades}, r_hub={p.r_hub*100:.2f} cm, "
        f"m_hub={p.m_hub*1000:.1f} g, w={p.blade_width*100:.2f} cm, pitch={p.pitch_deg:.1f} deg"
    )
    lines.append("")

    lines.append("[2] EKSPERIMEN 1: VARIASI PANJANG BILAH L_b (V = %.2f V TETAP)" % p.v_supply)
    lines.append(
        f"{'Lb(cm)':>7} {'Rtip':>6} {'I_tot(kg.m2)':>14} {'beta':>6} {'k(cm)':>6} "
        f"{'w_ss(rad/s)':>12} {'RPM':>8} {'Ia_ss(A)':>9} {'tau_ss(mNm)':>12} {'t95(s)':>7}"
    )
    for r in res["blade_results"]:
        g = r["geom"]
        lines.append(
            f"{r['lb_cm']:7.1f} {g['R_tip']*100:6.1f} {g['I_total']:14.6e} "
            f"{g['beta']:6.3f} {g['k_gyr']*100:6.2f} {r['omega_ss']:12.3f} "
            f"{r['rpm_ss']:8.1f} {r['ia_ss']:9.4f} {r['tau_ss']*1000:12.4f} {r['t95_num']:7.3f}"
        )
    lines.append("")

    lines.append("[3] NERACA ENERGI & DAYA TUNAK (MODEL MOTOR DC IDEAL)")
    lines.append(
        f"{'Lb(cm)':>7} {'K_rot,ss(J)':>12} {'P_elec(W)':>10} {'P_mech(W)':>10} "
        f"{'P_cu(W)':>10} {'Efisiensi(%)':>13} {'Residu_Energi':>14}"
    )
    for r in res["blade_results"]:
        lines.append(
            f"{r['lb_cm']:7.1f} {r['k_rot_ss']:12.4f} {r['p_elec_ss']:10.4f} "
            f"{r['p_mech_ss']:10.4f} {r['p_cu_ss']:10.4f} {r['eff_ss']:13.2f} "
            f"{r['e_bal_rel']:14.3e}"
        )
    lines.append("")

    vs = res["voltage_study"]
    lines.append(
        f"[4] EKSPERIMEN 2 TERKONTROL: VARIASI TEGANGAN V (Lb = {vs['ref_lb_cm']:.1f} cm, "
        f"I_total = {vs['I_total']:.6e} kg.m^2 TETAP)"
    )
    lines.append(
        f"{'V(V)':>6} {'I_stall(A)':>10} {'tau_st(mNm)':>12} {'w_ss(rad/s)':>12} "
        f"{'RPM':>8} {'Ia_ss(A)':>9} {'t95(s)':>7} {'K_rot(J)':>9} {'P_elec(W)':>10} {'Eff(%)':>7}"
    )
    for row in vs["rows"]:
        lines.append(
            f"{row['V']:6.1f} {row['i_stall']:10.3f} {row['tau_stall']*1000:12.3f} "
            f"{row['omega_ss']:12.3f} {row['rpm_ss']:8.1f} {row['ia_ss']:9.4f} "
            f"{row['t95']:7.3f} {row['k_rot_ss']:9.4f} {row['p_elec_ss']:10.4f} {row['eff_pct']:7.2f}"
        )
    lines.append("")

    cs = res["conv_study"]
    lines.append(f"[5] STUDI KONVERGENSI LANGKAH WAKTU RK4 (t_maks = {cs['t_max']:.3f} s)")
    lines.append(f"{'N_step':>8} {'dt(s)':>10} {'E_inf(rad/s)':>14} {'Residu_Energi':>14} {'Orde_p':>8}")
    for row in cs["rows"]:
        p_str = "---" if math.isnan(row["order_p"]) else f"{row['order_p']:8.3f}"
        lines.append(
            f"{int(row['n_steps']):8d} {row['dt']:10.5f} {row['err_inf']:14.4e} "
            f"{row['energy_rel']:14.4e} {p_str:>8}"
        )
    lines.append("")

    lines.append("[6] LIMA UJI KONSISTENSI INTERNAL")
    for c in res["checks"]:
        status = "PASS" if c["passed"] else "FAIL"
        val_str = f"{c['value']:.4f}" if c["id"] == "rk4_order" else f"{c['value']:.3e}"
        lines.append(f"  [{status}] {c['label']:<46} = {val_str}")
    lines.append("=" * 86)
    return "\n".join(lines)


def find_gnuplot_executable() -> Optional[str]:
    """Mencari executable gnuplot di PATH maupun lokasi standar Windows."""
    found = shutil.which("gnuplot")
    if found:
        return found
    candidates = [
        r"C:\Program Files\gnuplot\bin\gnuplot.exe",
        r"C:\Program Files (x86)\gnuplot\bin\gnuplot.exe",
    ]
    for path in candidates:
        if os.path.exists(path):
            return path
    return None


def export_results_to_dir(
    res: Dict[str, object],
    export_dir: str,
    copy_pdfs_to: Optional[str] = None,
) -> Dict[str, object]:
    """Mengekspor 4 berkas .dat, ringkasan .txt, skrip Gnuplot .gp, dan 5 PDF vektor."""
    os.makedirs(export_dir, exist_ok=True)
    blade_results = res["blade_results"]
    vs = res["voltage_study"]
    cs = res["conv_study"]

    # 1) simulasi_transien.dat: t, omega(4), ia(4), tau_m(4), k_rot(4)
    t_arr = blade_results[0]["sol"]["t"]
    trans_path = os.path.join(export_dir, "simulasi_transien.dat")
    with open(trans_path, "w", encoding="utf-8") as f:
        f.write(
            "# t(s)\t"
            + "\t".join(f"w_Lb{r['lb_cm']:.0f}" for r in blade_results) + "\t"
            + "\t".join(f"Ia_Lb{r['lb_cm']:.0f}" for r in blade_results) + "\t"
            + "\t".join(f"tau_mNm_Lb{r['lb_cm']:.0f}" for r in blade_results) + "\t"
            + "\t".join(f"Krot_Lb{r['lb_cm']:.0f}" for r in blade_results) + "\n"
        )
        for i in range(len(t_arr)):
            cols = [f"{t_arr[i]:.6f}"]
            cols += [f"{r['sol']['omega'][i]:.6f}" for r in blade_results]
            cols += [f"{r['sol']['i_a'][i]:.6f}" for r in blade_results]
            cols += [f"{r['sol']['tau_motor'][i]*1000.0:.6f}" for r in blade_results]
            cols += [f"{r['sol']['k_rot'][i]:.6f}" for r in blade_results]
            f.write("\t".join(cols) + "\n")

    # 2) perbandingan_bilah.dat
    comp_path = os.path.join(export_dir, "perbandingan_bilah.dat")
    with open(comp_path, "w", encoding="utf-8") as f:
        f.write("# Lb(cm)\tI_tot(kg.m2)\tomega_ss(rad/s)\tRPM\tIa_ss(A)\ttau_ss(mNm)\tt95(s)\tK_rot(J)\tP_elec(W)\tP_mech(W)\tEff(%)\n")
        for r in blade_results:
            g = r["geom"]
            f.write(
                f"{r['lb_cm']:.2f}\t{g['I_total']:.8e}\t{r['omega_ss']:.6f}\t{r['rpm_ss']:.3f}\t"
                f"{r['ia_ss']:.6f}\t{r['tau_ss']*1000.0:.6f}\t{r['t95_num']:.6f}\t"
                f"{r['k_rot_ss']:.6f}\t{r['p_elec_ss']:.6f}\t{r['p_mech_ss']:.6f}\t{r['eff_ss']:.3f}\n"
            )

    # 3) variasi_tegangan.dat (kurva kontinu omega_ss & Ia_ss vs L_b untuk 4 tegangan)
    v_levels = [row["V"] for row in vs["rows"]]
    v_path = os.path.join(export_dir, "variasi_tegangan.dat")
    with open(v_path, "w", encoding="utf-8") as f:
        f.write(
            "# Lb(cm)\t"
            + "\t".join(f"w_V{v:.0f}" for v in v_levels) + "\t"
            + "\t".join(f"Ia_V{v:.0f}" for v in v_levels) + "\n"
        )
        lb_grid = vs["lb_grid_cm"]
        for i in range(len(lb_grid)):
            cols = [f"{lb_grid[i]:.4f}"]
            cols += [f"{vs['curves'][v]['omega'][i]:.6f}" for v in v_levels]
            cols += [f"{vs['curves'][v]['ia'][i]:.6f}" for v in v_levels]
            f.write("\t".join(cols) + "\n")

    # 4) konvergensi_rk4.dat
    conv_path = os.path.join(export_dir, "konvergensi_rk4.dat")
    with open(conv_path, "w", encoding="utf-8") as f:
        f.write("# N_step\tdt(s)\tE_inf(rad/s)\tResidu_Energi\tOrde_p\n")
        for row in cs["rows"]:
            p_val = 0.0 if math.isnan(row["order_p"]) else row["order_p"]
            f.write(
                f"{int(row['n_steps'])}\t{row['dt']:.8f}\t{row['err_inf']:.8e}\t"
                f"{row['energy_rel']:.8e}\t{p_val:.6f}\n"
            )

    # 5) ringkasan_data_simulasi.txt
    report_txt = format_simulation_report(res)
    summary_path = os.path.join(export_dir, "ringkasan_data_simulasi.txt")
    with open(summary_path, "w", encoding="utf-8") as f:
        f.write(report_txt + "\n")

    # 6) plot_dinamika_kipas.gp (5 grafik vektor PDF)
    gp_path = os.path.join(export_dir, "plot_dinamika_kipas.gp")
    p_obj: IdealFanParams = res["params"]
    gp_script = f"""# Skrip Gnuplot Otomatis - Simulasi Dinamika Rotasi Bilah Kipas (Motor DC Ideal)
set encoding utf8
set grid lc rgb '#d0d0d0' lt 1 lw 0.8
set border lw 1.2

# --- Grafik 1: Respons Transien Kecepatan Sudut omega(t) ---
set terminal pdfcairo enhanced font 'Arial,10' size 6.2,3.9
set output 'grafik_1_transien_omega.pdf'
set title 'Respons Transien Kecepatan Sudut Bilah Kipas (V = {p_obj.v_supply:.1f} V, Motor DC Ideal)'
set xlabel 'Waktu t (s)'
set ylabel 'Kecepatan Sudut {{/Symbol w}} (rad/s)'
set key bottom right box opaque
plot 'simulasi_transien.dat' u 1:2 w l lw 2.2 lc rgb '#1f77b4' t 'L_b = 6,0 cm', \\
     '' u 1:3 w l lw 2.2 lc rgb '#ff7f0e' t 'L_b = 8,0 cm', \\
     '' u 1:4 w l lw 2.2 lc rgb '#2ca02c' t 'L_b = 10,0 cm', \\
     '' u 1:5 w l lw 2.2 lc rgb '#d62728' t 'L_b = 12,0 cm'
unset output

# --- Grafik 2: Respons Transien Arus Motor Ia(t) dan Torsi Motor tau(t) ---
set terminal pdfcairo enhanced font 'Arial,10' size 6.4,5.6
set output 'grafik_2_arus_torsi_motor.pdf'
set multiplot layout 2,1 title 'Respons Transien Arus dan Torsi Motor DC Ideal (V = {p_obj.v_supply:.1f} V)'
set key top right box opaque
set title '(a) Arus Jangkar Motor I_a(t)'
set xlabel ''
set ylabel 'Arus Motor I_a (A)'
plot 'simulasi_transien.dat' u 1:6 w l lw 2.0 lc rgb '#1f77b4' t 'L_b = 6,0 cm', \\
     '' u 1:7 w l lw 2.0 lc rgb '#ff7f0e' t 'L_b = 8,0 cm', \\
     '' u 1:8 w l lw 2.0 lc rgb '#2ca02c' t 'L_b = 10,0 cm', \\
     '' u 1:9 w l lw 2.0 lc rgb '#d62728' t 'L_b = 12,0 cm'
set title '(b) Torsi Motor {{/Symbol t}}_{{motor}}(t)'
set xlabel 'Waktu t (s)'
set ylabel 'Torsi Motor {{/Symbol t}}_{{motor}} (mN.m)'
plot 'simulasi_transien.dat' u 1:10 w l lw 2.0 lc rgb '#1f77b4' t 'L_b = 6,0 cm', \\
     '' u 1:11 w l lw 2.0 lc rgb '#ff7f0e' t 'L_b = 8,0 cm', \\
     '' u 1:12 w l lw 2.0 lc rgb '#2ca02c' t 'L_b = 10,0 cm', \\
     '' u 1:13 w l lw 2.0 lc rgb '#d62728' t 'L_b = 12,0 cm'
unset multiplot
unset output

# --- Grafik 3: Evolusi Energi Kinetik Rotasi K_rot(t) ---
set terminal pdfcairo enhanced font 'Arial,10' size 6.2,3.9
set output 'grafik_3_energi_rotasi.pdf'
set title 'Evolusi Energi Kinetik Rotasi K_{{rot}}(t) = 0,5 I_{{total}} {{/Symbol w}}^2(t)'
set xlabel 'Waktu t (s)'
set ylabel 'Energi Kinetik Rotasi K_{{rot}} (J)'
set key bottom right box opaque
plot 'simulasi_transien.dat' u 1:14 w l lw 2.2 lc rgb '#1f77b4' t 'L_b = 6,0 cm', \\
     '' u 1:15 w l lw 2.2 lc rgb '#ff7f0e' t 'L_b = 8,0 cm', \\
     '' u 1:16 w l lw 2.2 lc rgb '#2ca02c' t 'L_b = 10,0 cm', \\
     '' u 1:17 w l lw 2.2 lc rgb '#d62728' t 'L_b = 12,0 cm'
unset output

# --- Grafik 4: Eksperimen Terkontrol Variasi Tegangan Suplai Motor V ---
set terminal pdfcairo enhanced font 'Arial,10' size 6.4,5.6
set output 'grafik_4_variasi_tegangan.pdf'
set multiplot layout 2,1 title 'Eksperimen Terkontrol: Pengaruh Tegangan Suplai Motor V dan Panjang Bilah L_b'
set key top right box opaque
set title '(a) Kecepatan Sudut Tunak {{/Symbol w}}_{{ss}} terhadap L_b'
set xlabel ''
set ylabel 'Kecepatan Tunak {{/Symbol w}}_{{ss}} (rad/s)'
plot 'variasi_tegangan.dat' u 1:2 w l lw 2.0 lc rgb '#1f77b4' t 'V = 6 V', \\
     '' u 1:3 w l lw 2.0 lc rgb '#ff7f0e' t 'V = 9 V', \\
     '' u 1:4 w l lw 2.0 lc rgb '#2ca02c' t 'V = 12 V', \\
     '' u 1:5 w l lw 2.0 lc rgb '#d62728' t 'V = 15 V'
set key bottom right box opaque
set title '(b) Arus Jangkar Tunak I_{{a,ss}} terhadap L_b'
set xlabel 'Panjang Bilah L_b (cm)'
set ylabel 'Arus Tunak I_{{a,ss}} (A)'
plot 'variasi_tegangan.dat' u 1:6 w l lw 2.0 lc rgb '#1f77b4' t 'V = 6 V', \\
     '' u 1:7 w l lw 2.0 lc rgb '#ff7f0e' t 'V = 9 V', \\
     '' u 1:8 w l lw 2.0 lc rgb '#2ca02c' t 'V = 12 V', \\
     '' u 1:9 w l lw 2.0 lc rgb '#d62728' t 'V = 15 V'
unset multiplot
unset output

# --- Grafik 5: Studi Konvergensi Langkah Waktu RK4 (Skala Log-Log) ---
set terminal pdfcairo enhanced font 'Arial,10' size 6.2,3.9
set output 'grafik_5_konvergensi_rk4.pdf'
set title 'Konvergensi Galat Maksimum Integrator RK4 (Orde Empiris p = {cs['final_order']:.3f})'
set xlabel 'Langkah Waktu {{/Symbol D}}t (s)'
set ylabel 'Galat Maksimum E_{{/Symbol \\245}} (rad/s)'
set logscale xy
set format x '10^{{%T}}'
set format y '10^{{%T}}'
set key bottom right box opaque
ref_c = {cs['rows'][0]['err_inf'] / (cs['rows'][0]['dt'] ** 4):.6e}
plot 'konvergensi_rk4.dat' u 2:3 w lp pt 7 ps 1.2 lw 2.2 lc rgb '#1f77b4' t 'Galat RK4 Empiris', \\
     ref_c * (x**4) w l dt 2 lw 1.8 lc rgb '#d62728' t 'Kemiringan Teoretis O({{/Symbol D}}t^4)'
unset logscale xy
unset output
"""
    with open(gp_path, "w", encoding="utf-8") as f:
        f.write(gp_script)

    pdf_names = [
        "grafik_1_transien_omega.pdf",
        "grafik_2_arus_torsi_motor.pdf",
        "grafik_3_energi_rotasi.pdf",
        "grafik_4_variasi_tegangan.pdf",
        "grafik_5_konvergensi_rk4.pdf",
    ]

    gnuplot_exe = find_gnuplot_executable()
    rendered_pdfs: List[str] = []
    if gnuplot_exe:
        proc = subprocess.run(
            [gnuplot_exe, "plot_dinamika_kipas.gp"],
            cwd=export_dir,
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode != 0:
            raise RuntimeError(f"Gnuplot gagal ({proc.returncode}): {proc.stderr}")
        for name in pdf_names:
            full_pdf = os.path.join(export_dir, name)
            if os.path.exists(full_pdf):
                rendered_pdfs.append(full_pdf)
                if copy_pdfs_to:
                    os.makedirs(copy_pdfs_to, exist_ok=True)
                    shutil.copy2(full_pdf, os.path.join(copy_pdfs_to, name))

    return {
        "export_dir": export_dir,
        "summary_path": summary_path,
        "gp_path": gp_path,
        "gnuplot_exe": gnuplot_exe,
        "rendered_pdfs": rendered_pdfs,
    }


# =============================================================================
# 5. ANTARMUKA GUI TKINTER (4 TAB INTERAKTIF)
# =============================================================================

class IdealFanSimulatorApp:
    """GUI Tkinter interaktif dengan setting Tegangan, Kecepatan, Arus, dan Torsi Motor."""

    def __init__(self, root):
        import tkinter as tk
        from tkinter import filedialog, messagebox, ttk
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        from matplotlib.figure import Figure

        self.tk = tk
        self.ttk = ttk
        self.messagebox = messagebox
        self.filedialog = filedialog
        self.Figure = Figure
        self.FigureCanvasTkAgg = FigureCanvasTkAgg

        self.root = root
        self.root.title("Simulasi Dinamika Rotasi Bilah Kipas — Motor DC Ideal")
        self.root.geometry("1260x780")

        self.last_res: Optional[Dict[str, object]] = None
        self._build_ui()
        self.run_and_plot()

    def _build_ui(self):
        tk, ttk = self.tk, self.ttk

        main_frame = ttk.Frame(self.root, padding=8)
        main_frame.pack(fill=tk.BOTH, expand=True)

        # Panel kiri: input parameter motor & geometri
        left = ttk.Frame(main_frame, width=320)
        left.pack(side=tk.LEFT, fill=tk.Y, padx=(0, 8))

        motor_box = ttk.LabelFrame(left, text="Setting Motor DC Ideal (Kt = Ke)", padding=8)
        motor_box.pack(fill=tk.X, pady=(0, 6))

        self.vars: Dict[str, tk.StringVar] = {}
        motor_fields = [
            ("v_supply", "Tegangan Suplai V (V)", "12.0"),
            ("rpm_nl", "Kecepatan Tanpa Beban (RPM)", "3000.0"),
            ("i_stall", "Arus Stall I_stall (A)", "1.20"),
            ("tau_stall", "Torsi Stall tau_stall (mN.m)", "45.837"),
        ]
        for idx, (key, label, default) in enumerate(motor_fields):
            ttk.Label(motor_box, text=label).grid(row=idx, column=0, sticky=tk.W, pady=2)
            v = tk.StringVar(value=default)
            self.vars[key] = v
            ent = ttk.Entry(motor_box, textvariable=v, width=12)
            ent.grid(row=idx, column=1, sticky=tk.E, pady=2)
            if key == "tau_stall":
                ent.bind("<FocusOut>", lambda _e: self._sync_from_torque())
            else:
                ent.bind("<FocusOut>", lambda _e: self._sync_from_electrical())

        self.lbl_derived = ttk.Label(
            motor_box, text="Kt = Ke = 0.0382 N.m/A | Ra = 10.00 Ohm", foreground="#1f4e79"
        )
        self.lbl_derived.grid(row=len(motor_fields), column=0, columnspan=2, sticky=tk.W, pady=(4, 0))

        geom_box = ttk.LabelFrame(left, text="Geometri Bilah & Udara (Ideal)", padding=8)
        geom_box.pack(fill=tk.X, pady=(0, 6))
        geom_fields = [
            ("n_blades", "Jumlah Bilah N", "3"),
            ("r_hub_cm", "Jari-jari Hub r_hub (cm)", "1.5"),
            ("m_hub_g", "Massa Hub m_hub (g)", "20.0"),
            ("w_cm", "Lebar Bilah w (cm)", "2.5"),
            ("pitch_deg", "Sudut Pitch (deg)", "30.0"),
            ("cd_aero", "Koefisien Seret Cd", "1.10"),
        ]
        for idx, (key, label, default) in enumerate(geom_fields):
            ttk.Label(geom_box, text=label).grid(row=idx, column=0, sticky=tk.W, pady=2)
            v = tk.StringVar(value=default)
            self.vars[key] = v
            ttk.Entry(geom_box, textvariable=v, width=12).grid(row=idx, column=1, sticky=tk.E, pady=2)

        btn_frame = ttk.Frame(left)
        btn_frame.pack(fill=tk.X, pady=6)
        ttk.Button(btn_frame, text="Simulasikan", command=self.run_and_plot).pack(fill=tk.X, pady=2)
        ttk.Button(btn_frame, text="Ekspor Data & 5 PDF Gnuplot", command=self.export_gui).pack(fill=tk.X, pady=2)

        report_box = ttk.LabelFrame(left, text="Ringkasan Numerik & 5 Uji", padding=4)
        report_box.pack(fill=tk.BOTH, expand=True)
        self.txt_report = tk.Text(report_box, width=42, font=("Consolas", 8), wrap=tk.NONE)
        self.txt_report.pack(fill=tk.BOTH, expand=True)

        # Panel kanan: 4 tab grafik
        self.notebook = ttk.Notebook(main_frame)
        self.notebook.pack(side=tk.RIGHT, fill=tk.BOTH, expand=True)

        self.canvases: List[Tuple[object, object]] = []
        tab_names = [
            "1. Transien Kecepatan",
            "2. Arus & Torsi Motor",
            "3. Energi & Variasi Tegangan",
            "4. Konvergensi RK4",
        ]
        for name in tab_names:
            tab = ttk.Frame(self.notebook)
            self.notebook.add(tab, text=name)
            fig = self.Figure(figsize=(7.5, 5.5), dpi=100)
            canvas = self.FigureCanvasTkAgg(fig, master=tab)
            canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)
            self.canvases.append((fig, canvas))

    def _sync_from_electrical(self):
        try:
            v = float(self.vars["v_supply"].get())
            rpm = float(self.vars["rpm_nl"].get())
            i_st = float(self.vars["i_stall"].get())
            w_nl = 2.0 * math.pi * rpm / 60.0
            kt = v / w_nl
            tau_mnm = kt * i_st * 1000.0
            ra = v / i_st
            self.vars["tau_stall"].set(f"{tau_mnm:.3f}")
            self.lbl_derived.config(text=f"Kt = Ke = {kt:.4f} N.m/A | Ra = {ra:.2f} Ohm")
        except ValueError:
            pass

    def _sync_from_torque(self):
        try:
            v = float(self.vars["v_supply"].get())
            rpm = float(self.vars["rpm_nl"].get())
            tau_mnm = float(self.vars["tau_stall"].get())
            w_nl = 2.0 * math.pi * rpm / 60.0
            kt = v / w_nl
            i_st = (tau_mnm / 1000.0) / kt
            ra = v / i_st
            self.vars["i_stall"].set(f"{i_st:.3f}")
            self.lbl_derived.config(text=f"Kt = Ke = {kt:.4f} N.m/A | Ra = {ra:.2f} Ohm")
        except ValueError:
            pass

    def _read_params(self) -> IdealFanParams:
        v = float(self.vars["v_supply"].get())
        rpm = float(self.vars["rpm_nl"].get())
        i_st = float(self.vars["i_stall"].get())
        return IdealFanParams(
            n_blades=int(float(self.vars["n_blades"].get())),
            m_hub=float(self.vars["m_hub_g"].get()) / 1000.0,
            r_hub=float(self.vars["r_hub_cm"].get()) / 100.0,
            blade_width=float(self.vars["w_cm"].get()) / 100.0,
            pitch_deg=float(self.vars["pitch_deg"].get()),
            cd_aero=float(self.vars["cd_aero"].get()),
            v_nom=v,
            v_supply=v,
            rpm_no_load_nom=rpm,
            i_stall_nom=i_st,
        )

    def run_and_plot(self):
        try:
            self._sync_from_electrical()
            params = self._read_params()
            res = run_full_simulation(params)
            self.last_res = res
        except Exception as exc:
            self.messagebox.showerror("Galat Input", str(exc))
            return

        self.txt_report.delete("1.0", self.tk.END)
        self.txt_report.insert(self.tk.END, format_simulation_report(res))

        # Tab 1: Transien omega(t)
        fig1, c1 = self.canvases[0]
        fig1.clear()
        ax1 = fig1.add_subplot(111)
        for r in res["blade_results"]:
            ax1.plot(r["sol"]["t"], r["sol"]["omega"], lw=2.0, label=f"Lb = {r['lb_cm']:.1f} cm")
        ax1.set_title(f"Respons Transien Kecepatan Sudut (V = {params.v_supply:.1f} V)")
        ax1.set_xlabel("Waktu t (s)")
        ax1.set_ylabel("Kecepatan Sudut omega (rad/s)")
        ax1.grid(True, alpha=0.35)
        ax1.legend()
        fig1.tight_layout()
        c1.draw()

        # Tab 2: Arus & Torsi Motor
        fig2, c2 = self.canvases[1]
        fig2.clear()
        ax2a = fig2.add_subplot(211)
        ax2b = fig2.add_subplot(212)
        for r in res["blade_results"]:
            ax2a.plot(r["sol"]["t"], r["sol"]["i_a"], lw=1.8, label=f"Lb = {r['lb_cm']:.1f} cm")
            ax2b.plot(r["sol"]["t"], r["sol"]["tau_motor"] * 1000.0, lw=1.8, label=f"Lb = {r['lb_cm']:.1f} cm")
        ax2a.set_title("Arus Motor Ia(t) & Torsi Motor tau(t) — Motor DC Ideal")
        ax2a.set_ylabel("Arus Ia (A)")
        ax2a.grid(True, alpha=0.35)
        ax2a.legend()
        ax2b.set_xlabel("Waktu t (s)")
        ax2b.set_ylabel("Torsi Motor (mN.m)")
        ax2b.grid(True, alpha=0.35)
        ax2b.legend()
        fig2.tight_layout()
        c2.draw()

        # Tab 3: Energi & Variasi Tegangan
        fig3, c3 = self.canvases[2]
        fig3.clear()
        ax3a = fig3.add_subplot(211)
        ax3b = fig3.add_subplot(212)
        for r in res["blade_results"]:
            ax3a.plot(r["sol"]["t"], r["sol"]["k_rot"], lw=1.8, label=f"Lb = {r['lb_cm']:.1f} cm")
        ax3a.set_title("Energi Kinetik Rotasi K_rot(t) & Variasi Tegangan V")
        ax3a.set_xlabel("Waktu t (s)")
        ax3a.set_ylabel("K_rot (J)")
        ax3a.grid(True, alpha=0.35)
        ax3a.legend()

        vs = res["voltage_study"]
        for row in vs["rows"]:
            v = row["V"]
            ax3b.plot(vs["lb_grid_cm"], vs["curves"][v]["omega"], lw=1.8, label=f"V = {v:.0f} V")
        ax3b.set_xlabel("Panjang Bilah Lb (cm)")
        ax3b.set_ylabel("omega_ss (rad/s)")
        ax3b.grid(True, alpha=0.35)
        ax3b.legend()
        fig3.tight_layout()
        c3.draw()

        # Tab 4: Konvergensi RK4
        fig4, c4 = self.canvases[3]
        fig4.clear()
        ax4 = fig4.add_subplot(111)
        cs = res["conv_study"]
        dts = [r["dt"] for r in cs["rows"]]
        errs = [r["err_inf"] for r in cs["rows"]]
        ax4.loglog(dts, errs, "o-", lw=2.0, label="Galat RK4 Empiris")
        ref_c = errs[0] / (dts[0] ** 4)
        ax4.loglog(dts, [ref_c * (d ** 4) for d in dts], "--", lw=1.8, label="Teoretis O(dt^4)")
        ax4.set_title(f"Konvergensi RK4 (Orde Empiris p = {cs['final_order']:.3f})")
        ax4.set_xlabel("Langkah Waktu dt (s)")
        ax4.set_ylabel("Galat Maksimum E_inf (rad/s)")
        ax4.grid(True, which="both", alpha=0.35)
        ax4.legend()
        fig4.tight_layout()
        c4.draw()

    def export_gui(self):
        if not self.last_res:
            return
        folder = self.filedialog.askdirectory(title="Pilih Folder Ekspor Grafik & Data")
        if not folder:
            return
        info = export_results_to_dir(self.last_res, folder)
        self.messagebox.showinfo(
            "Ekspor Selesai",
            f"Data & {len(info['rendered_pdfs'])} grafik PDF Gnuplot berhasil diekspor ke:\n{folder}",
        )


# =============================================================================
# 6. ANTARMUKA BARIS PERINTAH (CLI)
# =============================================================================

def main() -> int:
    parser = argparse.ArgumentParser(
        description="Simulasi Dinamika Rotasi Bilah Kipas Berbasis Python (Motor DC Ideal)."
    )
    parser.add_argument("--voltage", type=float, default=12.0, help="Tegangan suplai motor V (V)")
    parser.add_argument("--rpm-nl", type=float, default=3000.0, help="Kecepatan tanpa beban nominal (RPM)")
    parser.add_argument("--i-stall", type=float, default=1.20, help="Arus stall nominal (A)")
    parser.add_argument("--pitch", type=float, default=30.0, help="Sudut pitch bilah (deg)")
    parser.add_argument("--export-dir", type=str, default=None, help="Folder ekspor .dat, .gp, .txt, dan PDF")
    parser.add_argument("--copy-pdfs-to", type=str, default=None, help="Salin seluruh PDF Gnuplot ke folder ini")
    parser.add_argument("--no-gui", action="store_true", help="Jalankan mode CLI tanpa membuka GUI")
    args = parser.parse_args()

    params = IdealFanParams(
        v_nom=args.voltage,
        v_supply=args.voltage,
        rpm_no_load_nom=args.rpm_nl,
        i_stall_nom=args.i_stall,
        pitch_deg=args.pitch,
    )

    if args.export_dir or args.no_gui:
        res = run_full_simulation(params)
        print(format_simulation_report(res))
        if args.export_dir:
            info = export_results_to_dir(res, args.export_dir, copy_pdfs_to=args.copy_pdfs_to)
            print(f"\nEkspor selesai ke: {info['export_dir']}")
            print(f"PDF Gnuplot dirender ({len(info['rendered_pdfs'])} berkas):")
            for p_pdf in info["rendered_pdfs"]:
                print(f"  - {p_pdf}")
        return 0 if res["all_passed"] else 1

    import tkinter as tk
    root = tk.Tk()
    IdealFanSimulatorApp(root)
    root.mainloop()
    return 0


if __name__ == "__main__":
    sys.exit(main())
