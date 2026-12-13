"""Unblinding script for 2014-03-08 00:00-01:30 UTC (guarded by FREEZE.md pre-unblinding pass gates)."""
from __future__ import annotations

import json
from datetime import datetime, timedelta, timezone
from pathlib import Path
from typing import Dict, List, Tuple
import numpy as np
import requests

from src.config import (
    ENV_FS,
    SCAN_DT_S,
    SCAN_DURATION_S,
    STATIONS,
    TARGET_DATE,
    build_7th_arc_grid,
    compute_tphase_travel_times,
    haversine_km,
    pwave_travel_time_iasp91_approx,
    sofar_speed_km_s,
)
from src.data_fetch import load_or_fetch_day
from src.detector_a import score_detector_a
from src.detector_b import score_detector_b
from src.detector_c import score_detector_c
from src.preprocess import bandpass_sos
from src.swarm import ALL_IDX, PRIMARY_IDX, build_day_features


USGS_EVENT_API = "https://earthquake.usgs.gov/fdsnws/event/1/query"


def extract_top_peaks(
    score_grid: np.ndarray,
    t0_grid: np.ndarray,
    grid_lats: np.ndarray,
    grid_lons: np.ndarray,
    grid_thetas: np.ndarray,
    k: int = 5,
    min_sep_s: float = 120.0,
) -> List[Dict[str, float]]:
    """Extract top-k temporally separated peaks from (N_grid, N_t0) score matrix."""
    max_per_t = np.max(score_grid, axis=0)
    node_per_t = np.argmax(score_grid, axis=0)
    work = max_per_t.copy()
    sep_idx = int(round(min_sep_s / SCAN_DT_S))
    peaks = []
    for _ in range(k):
        ti = int(np.argmax(work))
        sc = float(work[ti])
        if sc <= 0.0:
            break
        ni = int(node_per_t[ti])
        t0_s = float(t0_grid[ti])
        t_utc = (datetime(2014, 3, 8, 0, 0, 0, tzinfo=timezone.utc) + timedelta(seconds=t0_s)).strftime("%H:%M:%S")
        peaks.append({
            "rank": len(peaks) + 1,
            "score": sc,
            "t0_s": t0_s,
            "t0_utc": t_utc,
            "lat": float(grid_lats[ni]),
            "lon": float(grid_lons[ni]),
            "theta_deg": float(grid_thetas[ni]),
        })
        lo = max(0, ti - sep_idx)
        hi = min(len(work), ti + sep_idx + 1)
        work[lo:hi] = -1.0
    return peaks


def query_usgs_catalog(starttime: str, endtime: str, minmag: float = 3.5) -> List[Dict[str, object]]:
    """Fetch public USGS earthquake catalog events in the time window."""
    try:
        r = requests.get(
            USGS_EVENT_API,
            params={
                "format": "geojson",
                "starttime": starttime,
                "endtime": endtime,
                "minmagnitude": minmag,
            },
            timeout=20,
        )
        r.raise_for_status()
        feats = r.json().get("features", [])
    except Exception as exc:
        return [{"error": str(exc)}]

    events = []
    t_ref = datetime(2014, 3, 8, 0, 0, 0, tzinfo=timezone.utc).timestamp()
    for f in feats:
        props = f.get("properties", {})
        coords = f.get("geometry", {}).get("coordinates", [0, 0, 0])
        t_ms = props.get("time", 0)
        t_rel_s = t_ms / 1000.0 - t_ref
        lon, lat, depth = float(coords[0]), float(coords[1]), float(coords[2])
        # Compute predicted P-wave arrival at NWAO and T-phase at COCO/DGAR/AIS
        d_coco = float(haversine_km(lat, lon, STATIONS[0].lat, STATIONS[0].lon))
        d_nwao = float(haversine_km(lat, lon, STATIONS[3].lat, STATIONS[3].lon))
        events.append({
            "id": f.get("id"),
            "mag": props.get("mag"),
            "place": props.get("place"),
            "time_utc": datetime.fromtimestamp(t_ms / 1000.0, tz=timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "t_rel_20140308_00z_s": round(t_rel_s, 1),
            "lat": lat,
            "lon": lon,
            "depth_km": depth,
            "dist_coco_km": round(d_coco, 1),
            "pred_p_nwao_rel_s": round(t_rel_s + float(pwave_travel_time_iasp91_approx(np.array([d_nwao]))[0]), 1),
            "pred_t_coco_rel_s": round(t_rel_s + d_coco / float(sofar_speed_km_s(lat, STATIONS[0].lat)), 1),
        })
    return events


def run_unblinding(data_dir: Path, out_dir: Path) -> Dict[str, object]:
    """Run guarded unblinding on 2014-03-08 00:00-01:30 UTC."""
    swarm_path = out_dir / "pre_unblinding_swarm.json"
    if not swarm_path.exists():
        raise RuntimeError("UNBLINDING BLOCKED: results/pre_unblinding_swarm.json not found!")
    swarm = json.loads(swarm_path.read_text())
    if not swarm.get("pass_gates", {}).get("ALL_PASSED", False):
        raise RuntimeError(f"UNBLINDING BLOCKED: Pre-unblinding pass gates did NOT pass: {swarm.get('pass_gates')}")

    print(f"[UNBLIND] Pre-unblinding gates verified PASSED. Fetching {TARGET_DATE}...", flush=True)
    day_raw = load_or_fetch_day(TARGET_DATE, data_dir / "target", allow_target=True)
    feats = build_day_features(day_raw)

    # Measure background velocity RMS (nm/s) in T-phase band per station
    bg_noise_nm_s = {}
    for i, sta in enumerate(STATIONS):
        if feats["valid_mask"][i]:
            nyq = 0.5 * sta.fs
            bp = bandpass_sos(day_raw[sta.code]["vel"], sta.fs, 1.0, min(10.0, 0.85 * nyq))
            mad_rms = float(1.4826 * np.median(np.abs(bp - np.median(bp))))
            bg_noise_nm_s[sta.code] = round(mad_rms * 1e9, 3)
        else:
            bg_noise_nm_s[sta.code] = None

    grid_lats, grid_lons, grid_thetas = build_7th_arc_grid()
    tau, dist_km = compute_tphase_travel_times(grid_lats, grid_lons)
    t0_grid = np.arange(0.0, SCAN_DURATION_S + 0.1, SCAN_DT_S)

    # Primary 4-station T-phase array scores
    ra = score_detector_a(feats["det_a_scores"], feats["valid_mask"], tau, t0_grid, grid_lats, grid_lons, grid_thetas, PRIMARY_IDX)
    rb = score_detector_b(feats["env_t_z"], feats["valid_mask"], tau, t0_grid, grid_lats, grid_lons, grid_thetas, PRIMARY_IDX)
    rc = score_detector_c(feats["env_t_z"], feats["spec_ratio_z"], feats["valid_mask"], tau, dist_km, t0_grid, grid_lats, grid_lons, grid_thetas, PRIMARY_IDX, feats["ncc_bank"])

    # Full 7-station array scores
    ra7 = score_detector_a(feats["det_a_scores"], feats["valid_mask"], tau, t0_grid, grid_lats, grid_lons, grid_thetas, ALL_IDX)
    rb7 = score_detector_b(feats["env_t_z"], feats["valid_mask"], tau, t0_grid, grid_lats, grid_lons, grid_thetas, ALL_IDX)
    rc7 = score_detector_c(feats["env_t_z"], feats["spec_ratio_z"], feats["valid_mask"], tau, dist_km, t0_grid, grid_lats, grid_lons, grid_thetas, ALL_IDX, feats["ncc_bank"])

    # Secondary body-wave P-phase check on Australian stations (NWAO, MBWA, FITZ, WRAB)
    tau_p = pwave_travel_time_iasp91_approx(dist_km)
    aus_idx = [3, 4, 5, 6]
    rb_pwave = score_detector_b(feats["env_b_z"], feats["valid_mask"], tau_p, t0_grid, grid_lats, grid_lons, grid_thetas, aus_idx)

    # Core MH370 7th-arc fuel-exhaustion window: 00:10:00 - 00:35:00 UTC (600..2100 s)
    core_mask = (t0_grid >= 600.0) & (t0_grid <= 2100.0)
    core_summary = {}
    for name, res in (("a", ra), ("b", rb), ("c", rc)):
        sub = res["score_grid"][:, core_mask]
        flat = int(np.argmax(sub))
        bi, bt_sub = np.unravel_index(flat, sub.shape)
        t0_c = float(t0_grid[core_mask][bt_sub])
        core_summary[name] = {
            "max_score": float(sub[bi, bt_sub]),
            "t0_s": t0_c,
            "t0_utc": (datetime(2014, 3, 8, 0, 0, 0, tzinfo=timezone.utc) + timedelta(seconds=t0_c)).strftime("%H:%M:%S"),
            "lat": float(grid_lats[bi]),
            "lon": float(grid_lons[bi]),
            "theta_deg": float(grid_thetas[bi]),
            "exceeds_p1e3_thresh": bool(float(sub[bi, bt_sub]) > swarm["detectors"][name]["thresh_full90m_p1e3"]),
        }

    # Query USGS earthquakes for teleseismic contamination check
    usgs_events = query_usgs_catalog("2014-03-07T23:00:00", "2014-03-08T02:30:00", minmag=3.5)

    out = {
        "target_date": TARGET_DATE,
        "valid_stations": [STATIONS[i].code for i in range(len(STATIONS)) if feats["valid_mask"][i]],
        "missing_stations": [STATIONS[i].code for i in range(len(STATIONS)) if not feats["valid_mask"][i]],
        "background_tphase_rms_nm_s": bg_noise_nm_s,
        "primary_4sta_results": {},
        "full_7sta_max_scores": {"a": ra7["max_score"], "b": rb7["max_score"], "c": rc7["max_score"]},
        "body_wave_aus_4sta_pwave": {
            "max_score": rb_pwave["max_score"],
            "best_t0_s": rb_pwave["best_t0"],
            "best_lat": rb_pwave["best_lat"],
            "best_lon": rb_pwave["best_lon"],
        },
        "core_window_0010_0035_utc": core_summary,
        "usgs_catalog_events": usgs_events,
    }

    for name, res in (("a", ra), ("b", rb), ("c", rc)):
        th = swarm["detectors"][name]["thresh_full90m_p1e3"]
        med = swarm["detectors"][name]["null_full90m_median"]
        out["primary_4sta_results"][name] = {
            "max_score": res["max_score"],
            "frozen_thresh_p1e3": th,
            "null_median": med,
            "exceeds_p1e3_thresh": bool(res["max_score"] > th),
            "best_t0_s": res["best_t0"],
            "best_t0_utc": (datetime(2014, 3, 8, 0, 0, 0, tzinfo=timezone.utc) + timedelta(seconds=res["best_t0"])).strftime("%H:%M:%S"),
            "best_lat": res["best_lat"],
            "best_lon": res["best_lon"],
            "best_theta": res["best_theta"],
            "n_contributing": res["n_contributing"],
            "per_station_scores": {STATIONS[k].code: round(v, 3) for k, v in res["per_station_scores"].items()},
            "top_5_peaks": extract_top_peaks(res["score_grid"], t0_grid, grid_lats, grid_lons, grid_thetas, k=5),
        }

    (out_dir / "unblinded_2014_03_08.json").write_text(json.dumps(out, indent=2))
    print(f"[UNBLIND] Saved results to {out_dir / 'unblinded_2014_03_08.json'}", flush=True)
    return out


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", type=Path, default=Path("data"))
    ap.add_argument("--out-dir", type=Path, default=Path("results"))
    args = ap.parse_args()
    run_unblinding(args.data_dir, args.out_dir)
