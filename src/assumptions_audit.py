"""Quantitative numerical proofs and counterexamples for ASSUMPTIONS.md."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List
import numpy as np

from src.config import (
    ENV_FS,
    STATIONS,
    build_7th_arc_grid,
    compute_tphase_travel_times,
    haversine_km,
    sofar_speed_km_s,
)
from src.detector_a import score_detector_a
from src.detector_b import score_detector_b
from src.detector_c import precompute_station_ncc_bank, score_detector_c
from src.preprocess import bandpass_sos, extract_station_features
from src.swarm import PRIMARY_IDX
from src.synthetic import inject_synthetic_event_into_day


def _great_circle_points(lat1: float, lon1: float, lat2: float, lon2: float, n: int = 100) -> np.ndarray:
    """Return n (lat, lon) points along great circle from (lat1, lon1) to (lat2, lon2)."""
    p1, l1 = np.deg2rad(lat1), np.deg2rad(lon1)
    p2, l2 = np.deg2rad(lat2), np.deg2rad(lon2)
    v1 = np.array([np.cos(p1) * np.cos(l1), np.cos(p1) * np.sin(l1), np.sin(p1)])
    v2 = np.array([np.cos(p2) * np.cos(l2), np.cos(p2) * np.sin(l2), np.sin(p2)])
    omega = np.arccos(np.clip(np.dot(v1, v2), -1.0, 1.0))
    t = np.linspace(0.0, 1.0, n)
    if omega < 1e-9:
        pts = np.repeat(v1[None, :], n, axis=0)
    else:
        pts = (np.sin((1.0 - t) * omega)[:, None] * v1[None, :] + np.sin(t * omega)[:, None] * v2[None, :]) / np.sin(omega)
    lats = np.rad2deg(np.arcsin(np.clip(pts[:, 2], -1.0, 1.0)))
    lons = np.rad2deg(np.arctan2(pts[:, 1], pts[:, 0]))
    return np.column_stack([lats, lons])


def audit_bathymetric_blockage() -> Dict[str, object]:
    """
    Check great-circle SOFAR ray intersections from 7th-arc (42 deg arc, 25S-40S)
    to COCO, DGAR, AIS, NWAO against major shallow Indian Ocean bathymetric barriers
    (crest depths <= 1200 m, intersecting the ~1100-1300 m SOFAR axis):
      - Broken Ridge: lat [-32.0, -30.0], lon [92.0, 102.0] (crest ~600-1000 m)
      - Ninetyeast Ridge (shallow seamounts): lat [-30.0, -10.0], lon [88.5, 91.5] (local crests ~800-1200 m)
      - Naturaliste Plateau: lat [-35.5, -33.0], lon [109.5, 114.5] (crest ~1000-2000 m)
    """
    lats, lons, thetas = build_7th_arc_grid()
    mask42 = np.isclose(thetas, 42.0)
    arc_lats = lats[mask42]
    arc_lons = lons[mask42]

    barriers = {
        "Broken_Ridge": (-32.0, -30.0, 92.0, 102.0),
        "Ninetyeast_Ridge": (-30.0, -10.0, 88.5, 91.5),
        "Naturaliste_Plateau": (-35.5, -33.0, 109.5, 114.5),
    }

    report: Dict[str, Dict[str, List[float]]] = {}
    for si in PRIMARY_IDX:
        sta = STATIONS[si]
        report[sta.code] = {b: [] for b in barriers}
        for lat, lon in zip(arc_lats, arc_lons):
            pts = _great_circle_points(float(lat), float(lon), sta.lat, sta.lon, n=120)
            for bname, (lat_lo, lat_hi, lon_lo, lon_hi) in barriers.items():
                hit = np.any(
                    (pts[:, 0] >= lat_lo) & (pts[:, 0] <= lat_hi)
                    & (pts[:, 1] >= lon_lo) & (pts[:, 1] <= lon_hi)
                )
                if hit:
                    report[sta.code][bname].append(float(lat))

    summary = {}
    for sta_code, bdict in report.items():
        summary[sta_code] = {
            bname: {
                "n_blocked_nodes": len(v),
                "lat_range": [min(v), max(v)] if v else None,
            }
            for bname, v in bdict.items()
        }
    return summary


def audit_coupling_energy_budget() -> Dict[str, object]:
    """
    Analytical acoustic energy budget for Boeing 777 surface water impact vs deep-water implosion
    propagating via Indian Ocean SOFAR channel to island seismic stations (distance D = 1500..3500 km).
    """
    # Boeing 777-200ER kinetic energy at impact (m = 170,000 kg, v = 200 m/s -> 3.4 GJ = 0.81 ton TNT)
    m_kg = 1.7e5
    v_m_s = 200.0
    e_kin_j = 0.5 * m_kg * v_m_s ** 2
    tnt_j = 4.184e9
    e_kin_tnt = e_kin_j / tnt_j

    # Snell's law SOFAR capture solid angle for a surface source vs SOFAR-axis source
    # Typical southern Indian Ocean sound speeds: c_surf ~ 1515 m/s, c_axis ~ 1480 m/s, c_bottom ~ 1535 m/s
    c_surf = 1515.0
    c_axis = 1480.0
    c_bot = 1535.0
    # Rays trapped in SOFAR channel must have turning speed <= c_bottom -> |theta_axis| <= arccos(c_axis / c_bot)
    theta_crit_axis_rad = np.arccos(c_axis / c_bot)
    frac_solid_angle_axis = float(np.sin(theta_crit_axis_rad))  # ~0.265 (26.5% of hemisphere trapped!)
    # For a SURFACE source (z=0), any ray that enters water has c_turn >= c_surf; it only refracts
    # upward before hitting bottom if c_surf < c_bot, giving max launch grazing angle arccos(c_surf/c_bot)
    theta_crit_surf_rad = np.arccos(c_surf / c_bot)
    frac_solid_angle_surf = float(np.sin(theta_crit_surf_rad))  # ~0.161, BUT surface dipole cancellation
    # (Lloyd's mirror at free surface: k*z << 1 for f=4 Hz, lambda=375 m -> (2*pi*z/lambda)^2 ~ 1e-2 to 1e-4!)
    z_impact_m = 5.0
    lam_4hz_m = 1480.0 / 4.0
    lloyd_mirror_factor = float((2.0 * np.pi * z_impact_m / lam_4hz_m) ** 2)

    # Resulting acoustic pressure RMS at D = 2000 km in SOFAR waveguide of thickness H = 1000 m,
    # signal duration T = 20 s, rho*c = 1.5e6 Pa*s/m
    rho_c = 1.5e6
    H_m = 1000.0
    D_m = 2.0e6
    T_s = 20.0
    # Cylindrical spreading intensity I = (eta * E) / (2 * pi * D * H * T) -> p_rms = sqrt(rho_c * I)
    # Island T-phase water-to-ground velocity conversion factor ~ 1e-8 to 5e-8 (m/s)/Pa (typical island BHZ)
    conv_m_s_per_pa = 2.0e-8

    scenarios = {}
    for name, eta in [
        ("surface_impact_pessimistic_eta_1e-5", 1e-5),
        ("surface_impact_nominal_eta_1e-4", 1e-4),
        ("surface_impact_optimistic_eta_1e-3", 1e-3),
        ("deep_implosion_nominal_eta_1e-2", 1e-2),
        ("deep_implosion_strong_eta_5e-2", 5e-2),
    ]:
        e_ac = eta * e_kin_j
        intensity = e_ac / (2.0 * np.pi * D_m * H_m * T_s)
        p_rms_pa = float(np.sqrt(rho_c * intensity))
        v_island_nm_s = float(p_rms_pa * conv_m_s_per_pa * 1e9)
        scenarios[name] = {
            "eta_sofar": eta,
            "acoustic_energy_j": e_ac,
            "p_rms_pa_at_2000km": round(p_rms_pa, 5),
            "island_vel_nm_s_at_2000km": round(v_island_nm_s, 3),
        }

    return {
        "b777_kinetic_energy_j": e_kin_j,
        "b777_kinetic_energy_tnt_tons": round(e_kin_tnt, 3),
        "sofar_axis_trapped_fraction": round(frac_solid_angle_axis, 4),
        "surface_lloyd_mirror_suppression_4hz": round(lloyd_mirror_factor, 5),
        "scenarios_at_2000km": scenarios,
    }


def audit_sound_speed_error_and_teleseismic() -> Dict[str, object]:
    """
    Numerical counterexamples:
      1) Sweep SOFAR speed bias delta_c in [-0.03, +0.03] km/s on an SNR=5 synthetic event;
         measure how Detector A (+/-15 s tol) vs Detector B (6 s envelope) vs Detector C degrade.
      2) Simulate a teleseismic M6.0 P-wave (0.5-1.8 Hz, arriving nearly simultaneously across array
         with apparent velocity ~12 km/s) and measure Detector A/B/C scores.
    """
    rng = np.random.default_rng(777)
    dur_s = 3600.0
    day_raw = {
        s.code: {"vel": (1e-8 * rng.standard_normal(int(round(dur_s * s.fs)))).astype(np.float32), "valid": True, "missing_frac": 0.0, "fs": s.fs}
        for s in STATIONS
    }
    lats, lons, thetas = build_7th_arc_grid()
    tau_nom, dist_km = compute_tphase_travel_times(lats, lons)
    node_i = 46  # -32.5S on 42 deg arc
    t0_true = 400.0

    # 1) Speed bias sweep
    speed_sweep = {}
    inj_raw, _ = inject_synthetic_event_into_day(
        day_raw, float(lats[node_i]), float(lons[node_i]), t0_true, network_snr=5.0, rng=rng, jitter_s=0.0
    )
    n_sta = len(STATIONS)
    n_time = int(round(dur_s * ENV_FS))
    env_t_z = np.zeros((n_sta, n_time), dtype=np.float32)
    det_a_s = np.zeros((n_sta, n_time), dtype=np.float32)
    spec_r = np.zeros((n_sta, n_time), dtype=np.float32)
    valid_mask = np.ones(n_sta, dtype=bool)
    for i, sta in enumerate(STATIONS):
        f = extract_station_features(inj_raw[sta.code]["vel"], sta.fs)
        env_t_z[i] = f["env_t_z"]
        det_a_s[i] = f["det_a_score"]
        spec_r[i] = f["spec_ratio_z"]
    ncc_bank = precompute_station_ncc_bank(env_t_z)
    t0_grid = np.arange(250.0, 550.1, 2.0)

    for dc in (-0.03, -0.02, -0.01, 0.0, 0.01, 0.02, 0.03):
        c_pert = sofar_speed_km_s(lats[:, None], np.array([s.lat for s in STATIONS])[None, :]) + dc
        tau_p = dist_km / c_pert
        ra = score_detector_a(det_a_s, valid_mask, tau_p, t0_grid, lats, lons, thetas, PRIMARY_IDX)
        rb = score_detector_b(env_t_z, valid_mask, tau_p, t0_grid, lats, lons, thetas, PRIMARY_IDX)
        rc = score_detector_c(env_t_z, spec_r, valid_mask, tau_p, dist_km, t0_grid, lats, lons, thetas, PRIMARY_IDX, ncc_bank)
        speed_sweep[f"{dc:+.2f}_km_s"] = {
            "a_score": round(ra["max_score"], 3),
            "b_score": round(rb["max_score"], 3),
            "c_score": round(rc["max_score"], 3),
            "b_t0_err_s": round(abs(rb["best_t0"] - t0_true), 1),
        }

    # 2) Teleseismic M6 P-wave simulation (0.5-1.8 Hz, SNR=10, arriving within 80 s across all 4 stations)
    tele_raw = {k: dict(v, vel=v["vel"].copy()) for k, v in day_raw.items()}
    for i, sta in enumerate(STATIONS):
        fs = sta.fs
        t_arr = 1200.0 + i * 25.0  # fast body-wave apparent velocity ~12 km/s
        n_pkt = int(round(45.0 * fs))
        t_p = np.arange(n_pkt) / fs
        pkt = bandpass_sos(rng.standard_normal(n_pkt), fs, 0.5, 1.8) * np.exp(-t_p / 12.0)
        pkt /= max(np.std(pkt), 1e-12)
        i0 = int(round(t_arr * fs))
        tele_raw[sta.code]["vel"][i0 : i0 + n_pkt] += (10.0 * 1e-8 * pkt).astype(np.float32)

    env_tl = np.zeros((n_sta, n_time), dtype=np.float32)
    det_a_tl = np.zeros((n_sta, n_time), dtype=np.float32)
    spec_tl = np.zeros((n_sta, n_time), dtype=np.float32)
    for i, sta in enumerate(STATIONS):
        f = extract_station_features(tele_raw[sta.code]["vel"], sta.fs)
        env_tl[i] = f["env_t_z"]
        det_a_tl[i] = f["det_a_score"]
        spec_tl[i] = f["spec_ratio_z"]
    ncc_tl = precompute_station_ncc_bank(env_tl)
    t0_tl = np.arange(0.0, 1200.1, 2.0)
    ra_tl = score_detector_a(det_a_tl, valid_mask, tau_nom, t0_tl, lats, lons, thetas, PRIMARY_IDX)
    rb_tl = score_detector_b(env_tl, valid_mask, tau_nom, t0_tl, lats, lons, thetas, PRIMARY_IDX)
    rc_tl = score_detector_c(env_tl, spec_tl, valid_mask, tau_nom, dist_km, t0_tl, lats, lons, thetas, PRIMARY_IDX, ncc_tl)

    return {
        "sound_speed_bias_sweep": speed_sweep,
        "teleseismic_m6_pwave_contamination": {
            "a_score": round(ra_tl["max_score"], 3),
            "b_score": round(rb_tl["max_score"], 3),
            "c_score": round(rc_tl["max_score"], 3),
        },
    }


def main(out_path: Path = Path("results/assumptions_audit.json")) -> None:
    res = {
        "bathymetric_blockage": audit_bathymetric_blockage(),
        "coupling_energy_budget": audit_coupling_energy_budget(),
        "dispersion_and_teleseismic": audit_sound_speed_error_and_teleseismic(),
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(res, indent=2))
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
