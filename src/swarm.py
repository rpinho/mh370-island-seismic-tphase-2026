"""Pre-unblinding control-day feature builder, >=2,000 null swarm, >=2,000 injection swarm, and glitch controls."""
from __future__ import annotations

import json
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Dict, List, Tuple
import numpy as np

from src.config import (
    CONTROL_DATES,
    ENV_FS,
    PRIMARY_TPHASE_CODES,
    SCAN_DT_S,
    SCAN_DURATION_S,
    STATIONS,
    WAVEFORM_DURATION_S,
    build_7th_arc_grid,
    compute_tphase_travel_times,
)
from src.data_fetch import load_or_fetch_day
from src.preprocess import extract_station_features
from src.detector_a import score_detector_a
from src.detector_b import score_detector_b
from src.detector_c import precompute_station_ncc_bank, score_detector_c
from src.synthetic import inject_single_station_glitch, inject_synthetic_event_into_day


PRIMARY_IDX = [i for i, s in enumerate(STATIONS) if s.code in PRIMARY_TPHASE_CODES]
ALL_IDX = list(range(len(STATIONS)))


def build_day_features(day_raw: Dict[str, Dict[str, object]]) -> Dict[str, np.ndarray]:
    """Extract uniform 2 Hz feature matrices for all 7 stations."""
    n_sta = len(STATIONS)
    n_time = int(round(WAVEFORM_DURATION_S * ENV_FS))
    env_t_z = np.zeros((n_sta, n_time), dtype=np.float32)
    env_b_z = np.zeros((n_sta, n_time), dtype=np.float32)
    det_a_scores = np.zeros((n_sta, n_time), dtype=np.float32)
    spec_ratio_z = np.zeros((n_sta, n_time), dtype=np.float32)
    valid_mask = np.zeros(n_sta, dtype=bool)

    for i, sta in enumerate(STATIONS):
        entry = day_raw[sta.code]
        if not bool(entry["valid"]):
            continue
        feats = extract_station_features(entry["vel"], float(entry["fs"]))
        m = min(n_time, len(feats["env_t_z"]))
        env_t_z[i, :m] = feats["env_t_z"][:m]
        env_b_z[i, :m] = feats["env_b_z"][:m]
        det_a_scores[i, :m] = feats["det_a_score"][:m]
        spec_ratio_z[i, :m] = feats["spec_ratio_z"][:m]
        valid_mask[i] = True

    ncc_bank = precompute_station_ncc_bank(env_t_z)
    return {
        "env_t_z": env_t_z,
        "env_b_z": env_b_z,
        "det_a_scores": det_a_scores,
        "spec_ratio_z": spec_ratio_z,
        "ncc_bank": ncc_bank,
        "valid_mask": valid_mask,
    }


def load_or_build_control_features(data_dir: Path) -> Dict[str, Dict[str, np.ndarray]]:
    """Fetch/decode all 12 control days and cache their extracted 2 Hz feature tensors."""
    feat_cache = data_dir / "control_features_v1.npz"
    out: Dict[str, Dict[str, np.ndarray]] = {}
    if feat_cache.exists():
        z = np.load(feat_cache, allow_pickle=False)
        for d in CONTROL_DATES:
            k = d.replace("-", "_")
            out[d] = {
                "env_t_z": z[f"{k}_env_t_z"],
                "env_b_z": z[f"{k}_env_b_z"],
                "det_a_scores": z[f"{k}_det_a_scores"],
                "spec_ratio_z": z[f"{k}_spec_ratio_z"],
                "ncc_bank": z[f"{k}_ncc_bank"],
                "valid_mask": z[f"{k}_valid_mask"],
            }
        return out

    save_dict = {}
    for d in CONTROL_DATES:
        day_raw = load_or_fetch_day(d, data_dir / "control", allow_target=False)
        feats = build_day_features(day_raw)
        out[d] = feats
        k = d.replace("-", "_")
        for fk, fv in feats.items():
            save_dict[f"{k}_{fk}"] = fv
    np.savez_compressed(feat_cache, **save_dict)
    return out


# Global worker state to avoid re-pickling large arrays per trial
_W_STATE: Dict[str, object] = {}


def _init_worker(data_dir_str: str, load_raw: bool = False) -> None:
    data_dir = Path(data_dir_str)
    grid_lats, grid_lons, grid_thetas = build_7th_arc_grid()
    tau, dist_km = compute_tphase_travel_times(grid_lats, grid_lons)
    ctrl_feats = load_or_build_control_features(data_dir)
    _W_STATE["data_dir"] = data_dir
    _W_STATE["grid_lats"] = grid_lats
    _W_STATE["grid_lons"] = grid_lons
    _W_STATE["grid_thetas"] = grid_thetas
    _W_STATE["tau"] = tau
    _W_STATE["dist_km"] = dist_km
    _W_STATE["ctrl_feats"] = ctrl_feats
    if load_raw:
        raw_days = {}
        for d in CONTROL_DATES:
            raw_days[d] = load_or_fetch_day(d, data_dir / "control", allow_target=False)
        _W_STATE["raw_days"] = raw_days


def _roll_features(feats: Dict[str, np.ndarray], shifts: np.ndarray) -> Dict[str, np.ndarray]:
    """Circularly shift each station's feature traces independently (destroys causal moveout)."""
    out = {}
    for key in ("env_t_z", "det_a_scores", "spec_ratio_z"):
        arr = feats[key].copy()
        for si, sh in enumerate(shifts):
            arr[si] = np.roll(arr[si], int(sh))
        out[key] = arr
    ncc = feats["ncc_bank"].copy()
    for si, sh in enumerate(shifts):
        ncc[si] = np.roll(ncc[si], int(sh), axis=-1)
    out["ncc_bank"] = ncc
    out["valid_mask"] = feats["valid_mask"]
    return out


def _run_null_chunk(args: Tuple[int, int, int, bool]) -> List[Dict[str, float]]:
    """Run a batch of null trials (either full 5400 s or 300 s window)."""
    seed, n_trials, window_s, scramble = args
    rng = np.random.default_rng(seed)
    ctrl_feats = _W_STATE["ctrl_feats"]
    grid_lats = _W_STATE["grid_lats"]
    grid_lons = _W_STATE["grid_lons"]
    grid_thetas = _W_STATE["grid_thetas"]
    tau = _W_STATE["tau"]
    dist_km = _W_STATE["dist_km"]

    n_time = int(round(WAVEFORM_DURATION_S * ENV_FS))
    results: List[Dict[str, float]] = []

    for _ in range(n_trials):
        day = str(CONTROL_DATES[int(rng.integers(0, len(CONTROL_DATES)))])
        feats = ctrl_feats[day]
        if scramble:
            # Independent random circular shifts >= 180 s (360 samples)
            shifts = rng.integers(360, n_time - 360, size=len(STATIONS))
            feats = _roll_features(feats, shifts)

        if window_s >= int(SCAN_DURATION_S):
            t0_grid = np.arange(0.0, SCAN_DURATION_S + 0.1, SCAN_DT_S)
        else:
            t_start = float(rng.uniform(0.0, SCAN_DURATION_S - window_s))
            t0_grid = np.arange(t_start, t_start + window_s + 0.1, SCAN_DT_S)

        ra = score_detector_a(
            feats["det_a_scores"], feats["valid_mask"], tau, t0_grid,
            grid_lats, grid_lons, grid_thetas, station_indices=PRIMARY_IDX,
        )
        rb = score_detector_b(
            feats["env_t_z"], feats["valid_mask"], tau, t0_grid,
            grid_lats, grid_lons, grid_thetas, station_indices=PRIMARY_IDX,
        )
        rc = score_detector_c(
            feats["env_t_z"], feats["spec_ratio_z"], feats["valid_mask"], tau, dist_km, t0_grid,
            grid_lats, grid_lons, grid_thetas, station_indices=PRIMARY_IDX, ncc_bank=feats["ncc_bank"],
        )
        results.append({
            "a": ra["max_score"],
            "b": rb["max_score"],
            "c": rc["max_score"],
        })
    return results


def _run_injection_chunk(args: Tuple[int, int]) -> List[Dict[str, float]]:
    """Run a batch of full raw-waveform time-domain synthetic ocean-impact injections."""
    seed, n_trials = args
    rng = np.random.default_rng(seed)
    raw_days = _W_STATE["raw_days"]
    ctrl_feats = _W_STATE["ctrl_feats"]
    grid_lats = _W_STATE["grid_lats"]
    grid_lons = _W_STATE["grid_lons"]
    grid_thetas = _W_STATE["grid_thetas"]
    tau = _W_STATE["tau"]
    dist_km = _W_STATE["dist_km"]

    n_grid = len(grid_lats)
    # Stratified SNR schedule across [0.5, 12.0]
    snr_pool = np.array([0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0])
    results: List[Dict[str, float]] = []

    for k in range(n_trials):
        day = str(CONTROL_DATES[int(rng.integers(0, len(CONTROL_DATES)))])
        day_raw = raw_days[day]
        base_feats = ctrl_feats[day]

        node_i = int(rng.integers(0, n_grid))
        src_lat = float(grid_lats[node_i] + rng.uniform(-0.25, 0.25))
        src_lon = float(grid_lons[node_i] + rng.uniform(-0.25, 0.25))
        t0_true = float(rng.uniform(180.0, SCAN_DURATION_S - 180.0))
        snr = float(snr_pool[(seed + k) % len(snr_pool)])
        block_one = bool(rng.random() < 0.25)

        inj_raw, meta = inject_synthetic_event_into_day(
            day_raw, src_lat, src_lon, t0_true, snr, rng, jitter_s=8.0, block_one_island=block_one
        )

        # Recompute exact features ONLY on the affected ±240 s slice per station and splice into base_feats!
        # Wait: let's make sure the spliced slice has >= 480 s so median/MAD/LTA(60s) match full-day statistics!
        env_t_z = base_feats["env_t_z"].copy()
        det_a_scores = base_feats["det_a_scores"].copy()
        spec_ratio_z = base_feats["spec_ratio_z"].copy()
        ncc_bank = base_feats["ncc_bank"].copy()
        valid_mask = base_feats["valid_mask"]

        for si in PRIMARY_IDX:
            sta = STATIONS[si]
            if not valid_mask[si] or meta["station_snrs"][sta.code] <= 0.0:
                continue
            t_arr = meta["station_arrivals"][sta.code]
            fs = float(sta.fs)
            # Extract 600 s local window [t_arr - 240, t_arr + 360] for exact filtering + LTA burn-in
            w_s = max(0.0, t_arr - 240.0)
            w_e = min(WAVEFORM_DURATION_S, t_arr + 360.0)
            i_s = int(round(w_s * fs))
            i_e = int(round(w_e * fs))
            if i_e - i_s < int(round(120.0 * fs)):
                continue
            sub_feats = extract_station_features(inj_raw[sta.code]["vel"][i_s:i_e], fs)

            # Splice interior [t_arr - 120, t_arr + 260] (away from filter edges & LTA burn-in)
            e0 = int(round(w_s * ENV_FS))
            trim_l = int(round(120.0 * ENV_FS))
            trim_r = int(round(100.0 * ENV_FS))
            n_sub = len(sub_feats["env_t_z"])
            if n_sub > trim_l + trim_r + 10:
                dst_s = e0 + trim_l
                dst_e = min(env_t_z.shape[1], e0 + n_sub - trim_r)
                src_e = trim_l + (dst_e - dst_s)
                env_t_z[si, dst_s:dst_e] = sub_feats["env_t_z"][trim_l:src_e]
                det_a_scores[si, dst_s:dst_e] = sub_feats["det_a_score"][trim_l:src_e]
                spec_ratio_z[si, dst_s:dst_e] = sub_feats["spec_ratio_z"][trim_l:src_e]

        # Recompute NCC bank only on the modified primary stations
        ncc_sub = ncc_bank.copy()
        ncc_prim = precompute_station_ncc_bank(env_t_z[PRIMARY_IDX])
        for pk, si in enumerate(PRIMARY_IDX):
            ncc_sub[si] = ncc_prim[pk]

        # Evaluate over 300 s window centered on t0_true
        t0_grid = np.arange(t0_true - 150.0, t0_true + 150.1, SCAN_DT_S)
        ra = score_detector_a(
            det_a_scores, valid_mask, tau, t0_grid,
            grid_lats, grid_lons, grid_thetas, station_indices=PRIMARY_IDX,
        )
        rb = score_detector_b(
            env_t_z, valid_mask, tau, t0_grid,
            grid_lats, grid_lons, grid_thetas, station_indices=PRIMARY_IDX,
        )
        rc = score_detector_c(
            env_t_z, spec_ratio_z, valid_mask, tau, dist_km, t0_grid,
            grid_lats, grid_lons, grid_thetas, station_indices=PRIMARY_IDX, ncc_bank=ncc_sub,
        )
        results.append({
            "snr": snr,
            "blocked": 1.0 if block_one else 0.0,
            "true_lat": src_lat,
            "true_t0": t0_true,
            "a_score": ra["max_score"],
            "a_lat_err": abs(ra["best_lat"] - src_lat),
            "a_t0_err": abs(ra["best_t0"] - t0_true),
            "b_score": rb["max_score"],
            "b_lat_err": abs(rb["best_lat"] - src_lat),
            "b_t0_err": abs(rb["best_t0"] - t0_true),
            "c_score": rc["max_score"],
            "c_lat_err": abs(rc["best_lat"] - src_lat),
            "c_t0_err": abs(rc["best_t0"] - t0_true),
        })
    return results


def _run_glitch_chunk(args: Tuple[int, int]) -> List[Dict[str, float]]:
    """Run planted single-station SNR=20 glitch controls."""
    seed, n_trials = args
    rng = np.random.default_rng(seed)
    raw_days = _W_STATE["raw_days"]
    ctrl_feats = _W_STATE["ctrl_feats"]
    grid_lats = _W_STATE["grid_lats"]
    grid_lons = _W_STATE["grid_lons"]
    grid_thetas = _W_STATE["grid_thetas"]
    tau = _W_STATE["tau"]
    dist_km = _W_STATE["dist_km"]

    results: List[Dict[str, float]] = []
    for _ in range(n_trials):
        day = str(CONTROL_DATES[int(rng.integers(0, len(CONTROL_DATES)))])
        day_raw = raw_days[day]
        base_feats = ctrl_feats[day]
        sta_idx = int(PRIMARY_IDX[int(rng.integers(0, len(PRIMARY_IDX)))])
        sta = STATIONS[sta_idx]
        t0_center = float(rng.uniform(180.0, SCAN_DURATION_S - 180.0))
        # Plant glitch right on the predicted arrival time for a random 7th-arc node
        node_i = int(rng.integers(0, len(grid_lats)))
        t_glitch = float(t0_center + tau[node_i, sta_idx])

        glitched_raw = inject_single_station_glitch(day_raw, sta_idx, t_glitch, snr=20.0, rng=rng)
        env_t_z = base_feats["env_t_z"].copy()
        det_a_scores = base_feats["det_a_scores"].copy()
        spec_ratio_z = base_feats["spec_ratio_z"].copy()
        valid_mask = base_feats["valid_mask"]

        if valid_mask[sta_idx]:
            fs = float(sta.fs)
            w_s = max(0.0, t_glitch - 240.0)
            w_e = min(WAVEFORM_DURATION_S, t_glitch + 360.0)
            i_s = int(round(w_s * fs))
            i_e = int(round(w_e * fs))
            if i_e - i_s >= int(round(120.0 * fs)):
                sub_feats = extract_station_features(glitched_raw[sta.code]["vel"][i_s:i_e], fs)
                e0 = int(round(w_s * ENV_FS))
                trim_l = int(round(120.0 * ENV_FS))
                trim_r = int(round(100.0 * ENV_FS))
                n_sub = len(sub_feats["env_t_z"])
                if n_sub > trim_l + trim_r + 10:
                    dst_s = e0 + trim_l
                    dst_e = min(env_t_z.shape[1], e0 + n_sub - trim_r)
                    src_e = trim_l + (dst_e - dst_s)
                    env_t_z[sta_idx, dst_s:dst_e] = sub_feats["env_t_z"][trim_l:src_e]
                    det_a_scores[sta_idx, dst_s:dst_e] = sub_feats["det_a_score"][trim_l:src_e]
                    spec_ratio_z[sta_idx, dst_s:dst_e] = sub_feats["spec_ratio_z"][trim_l:src_e]

        ncc_sub = base_feats["ncc_bank"].copy()
        ncc_sub[sta_idx] = precompute_station_ncc_bank(env_t_z[sta_idx : sta_idx + 1])[0]
        t0_grid = np.arange(t0_center - 150.0, t0_center + 150.1, SCAN_DT_S)
        ra = score_detector_a(
            det_a_scores, valid_mask, tau, t0_grid,
            grid_lats, grid_lons, grid_thetas, station_indices=PRIMARY_IDX,
        )
        rb = score_detector_b(
            env_t_z, valid_mask, tau, t0_grid,
            grid_lats, grid_lons, grid_thetas, station_indices=PRIMARY_IDX,
        )
        rc = score_detector_c(
            env_t_z, spec_ratio_z, valid_mask, tau, dist_km, t0_grid,
            grid_lats, grid_lons, grid_thetas, station_indices=PRIMARY_IDX, ncc_bank=ncc_sub,
        )
        results.append({"a": ra["max_score"], "b": rb["max_score"], "c": rc["max_score"]})
    return results


def run_pre_unblinding_swarm(
    data_dir: Path,
    out_dir: Path,
    n_nulls_full: int = 2000,
    n_nulls_300s: int = 2000,
    n_injections: int = 2080,
    n_glitches: int = 500,
    n_workers: int = 4,
) -> Dict[str, object]:
    """Execute the full pre-unblinding null, synthetic injection, and glitch control swarm."""
    t_start = time.time()
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"[1/5] Loading/fetching 12 control days into {data_dir}...", flush=True)
    ctrl_feats = load_or_build_control_features(data_dir)
    valid_summary = {d: [STATIONS[i].code for i in range(len(STATIONS)) if ctrl_feats[d]["valid_mask"][i]] for d in CONTROL_DATES}
    print(f"      Loaded {len(ctrl_feats)} control days in {time.time() - t_start:.1f}s.", flush=True)

    # Unshifted real-time 12 control days (full 5400 s scan)
    grid_lats, grid_lons, grid_thetas = build_7th_arc_grid()
    tau, dist_km = compute_tphase_travel_times(grid_lats, grid_lons)
    t0_full = np.arange(0.0, SCAN_DURATION_S + 0.1, SCAN_DT_S)
    real_ctrl_scores = []
    for d in CONTROL_DATES:
        f = ctrl_feats[d]
        ra = score_detector_a(f["det_a_scores"], f["valid_mask"], tau, t0_full, grid_lats, grid_lons, grid_thetas, PRIMARY_IDX)
        rb = score_detector_b(f["env_t_z"], f["valid_mask"], tau, t0_full, grid_lats, grid_lons, grid_thetas, PRIMARY_IDX)
        rc = score_detector_c(f["env_t_z"], f["spec_ratio_z"], f["valid_mask"], tau, dist_km, t0_full, grid_lats, grid_lons, grid_thetas, PRIMARY_IDX, f["ncc_bank"])
        real_ctrl_scores.append({
            "date": d,
            "a": ra["max_score"], "a_t0": ra["best_t0"], "a_lat": ra["best_lat"],
            "b": rb["max_score"], "b_t0": rb["best_t0"], "b_lat": rb["best_lat"],
            "c": rc["max_score"], "c_t0": rc["best_t0"], "c_lat": rc["best_lat"],
        })

    # [2/5] Full 5400 s scrambled null swarm (for exact 90-min unblinding threshold)
    print(f"[2/5] Running {n_nulls_full} full-90-min (5400 s) scrambled null trials ({n_workers} workers)...", flush=True)
    t1 = time.time()
    chunk = n_nulls_full // n_workers
    tasks_full = [(1000 + w, chunk, int(SCAN_DURATION_S), True) for w in range(n_workers)]
    with ProcessPoolExecutor(max_workers=n_workers, initializer=_init_worker, initargs=(str(data_dir), False)) as ex:
        nulls_full = [r for sub in ex.map(_run_null_chunk, tasks_full) for r in sub]
    print(f"      Completed {len(nulls_full)} full-90-min nulls in {time.time() - t1:.1f}s.", flush=True)

    # [3/5] 300 s real-time + scrambled null swarm (matches 300 s injection window)
    print(f"[3/5] Running {n_nulls_300s} 300-s control null trials ({n_workers} workers)...", flush=True)
    t2 = time.time()
    chunk3 = n_nulls_300s // n_workers
    tasks_300 = [(2000 + w, chunk3, 300, (w % 2 == 1)) for w in range(n_workers)]
    with ProcessPoolExecutor(max_workers=n_workers, initializer=_init_worker, initargs=(str(data_dir), False)) as ex:
        nulls_300 = [r for sub in ex.map(_run_null_chunk, tasks_300) for r in sub]
    print(f"      Completed {len(nulls_300)} 300-s nulls in {time.time() - t2:.1f}s.", flush=True)

    # [4/5] >= 2,000 full time-domain synthetic ocean-impact injections
    print(f"[4/5] Running {n_injections} raw-waveform synthetic ocean-impact injections ({n_workers} workers)...", flush=True)
    t3 = time.time()
    chunk_inj = n_injections // n_workers
    tasks_inj = [(3000 + w * 1000, chunk_inj) for w in range(n_workers)]
    with ProcessPoolExecutor(max_workers=n_workers, initializer=_init_worker, initargs=(str(data_dir), True)) as ex:
        injections = [r for sub in ex.map(_run_injection_chunk, tasks_inj) for r in sub]
    print(f"      Completed {len(injections)} synthetic injections in {time.time() - t3:.1f}s.", flush=True)

    # [5/5] 500 single-station SNR=20 glitch controls
    print(f"[5/5] Running {n_glitches} single-station SNR=20 glitch controls ({n_workers} workers)...", flush=True)
    t4 = time.time()
    chunk_gl = n_glitches // n_workers
    tasks_gl = [(4000 + w * 1000, chunk_gl) for w in range(n_workers)]
    with ProcessPoolExecutor(max_workers=n_workers, initializer=_init_worker, initargs=(str(data_dir), True)) as ex:
        glitches = [r for sub in ex.map(_run_glitch_chunk, tasks_gl) for r in sub]
    print(f"      Completed {len(glitches)} glitch controls in {time.time() - t4:.1f}s.", flush=True)

    # Compute exact thresholds (99.9% quantile = p <= 1e-3) for BOTH 300 s and full 5400 s windows
    summary: Dict[str, object] = {
        "n_control_days": len(CONTROL_DATES),
        "valid_stations_by_day": valid_summary,
        "real_control_days_full90m": real_ctrl_scores,
        "n_nulls_full90m": len(nulls_full),
        "n_nulls_300s": len(nulls_300),
        "n_injections": len(injections),
        "n_glitches": len(glitches),
        "detectors": {},
    }

    for det in ("a", "b", "c"):
        nf_arr = np.array([r[det] for r in nulls_full])
        n3_arr = np.array([r[det] for r in nulls_300])
        gl_arr = np.array([r[det] for r in glitches])

        thresh_full_999 = float(np.quantile(nf_arr, 0.999))
        thresh_300_999 = float(np.quantile(n3_arr, 0.999))
        # Use the stricter full-90m threshold for unblinding AND report recall at both!
        far_full = float(np.mean(nf_arr > thresh_full_999))
        far_300 = float(np.mean(n3_arr > thresh_300_999))
        glitch_rej_full = float(np.mean(gl_arr <= thresh_full_999))
        glitch_rej_300 = float(np.mean(gl_arr <= thresh_300_999))

        # Recall vs SNR curve
        snr_vals = sorted(set(r["snr"] for r in injections))
        recall_by_snr = {}
        for sv in snr_vals:
            sub = [r for r in injections if r["snr"] == sv]
            sc = np.array([r[f"{det}_score"] for r in sub])
            recall_by_snr[str(sv)] = {
                "n": len(sub),
                "recall_at_full90m_p1e3": float(np.mean(sc > thresh_full_999)),
                "recall_at_300s_p1e3": float(np.mean(sc > thresh_300_999)),
            }

        sub_ge3 = [r for r in injections if r["snr"] >= 3.0]
        sub_ge4 = [r for r in injections if r["snr"] >= 4.0]
        rec_ge3_full = float(np.mean([r[f"{det}_score"] > thresh_full_999 for r in sub_ge3]))
        rec_ge4_full = float(np.mean([r[f"{det}_score"] > thresh_full_999 for r in sub_ge4]))
        rec_ge3_300 = float(np.mean([r[f"{det}_score"] > thresh_300_999 for r in sub_ge3]))
        rec_ge4_300 = float(np.mean([r[f"{det}_score"] > thresh_300_999 for r in sub_ge4]))

        det_ge4 = [r for r in sub_ge4 if r[f"{det}_score"] > thresh_full_999]
        med_t0_err = float(np.median([r[f"{det}_t0_err"] for r in det_ge4])) if det_ge4 else 999.0
        med_lat_err = float(np.median([r[f"{det}_lat_err"] for r in det_ge4])) if det_ge4 else 999.0

        summary["detectors"][det] = {
            "thresh_full90m_p1e3": thresh_full_999,
            "thresh_300s_p1e3": thresh_300_999,
            "null_full90m_median": float(np.median(nf_arr)),
            "null_full90m_max": float(np.max(nf_arr)),
            "far_full90m": far_full,
            "far_300s": far_300,
            "glitch_rejection_at_full90m": glitch_rej_full,
            "glitch_rejection_at_300s": glitch_rej_300,
            "recall_snr_ge_3_at_full90m": rec_ge3_full,
            "recall_snr_ge_4_at_full90m": rec_ge4_full,
            "recall_snr_ge_3_at_300s": rec_ge3_300,
            "recall_snr_ge_4_at_300s": rec_ge4_300,
            "median_t0_err_s_snr_ge_4": med_t0_err,
            "median_lat_err_deg_snr_ge_4": med_lat_err,
            "recall_by_snr": recall_by_snr,
        }

    # Evaluate frozen pass gates (FREEZE.md v3)
    gate_recall = any(
        d["recall_snr_ge_4_at_full90m"] >= 0.90 and d["recall_snr_ge_4_at_300s"] >= 0.95
        for d in summary["detectors"].values()
    )
    gate_loc = any(
        d["recall_snr_ge_4_at_full90m"] >= 0.90
        and d["median_t0_err_s_snr_ge_4"] <= 15.0
        and d["median_lat_err_deg_snr_ge_4"] <= 2.0
        for d in summary["detectors"].values()
    )
    gate_glitch = any(
        d["glitch_rejection_at_full90m"] >= 0.99
        for d in summary["detectors"].values()
    ) and any(
        d["recall_snr_ge_4_at_full90m"] >= 0.90 and d["glitch_rejection_at_full90m"] >= 0.97
        for d in summary["detectors"].values()
    )
    summary["pass_gates"] = {
        "gate_1_recall": gate_recall,
        "gate_2_localization": gate_loc,
        "gate_3_glitch_rejection": gate_glitch,
        "ALL_PASSED": bool(gate_recall and gate_loc and gate_glitch),
    }

    (out_dir / "pre_unblinding_swarm.json").write_text(json.dumps(summary, indent=2))
    print(f"Done in {time.time() - t_start:.1f}s. Pass gates: {summary['pass_gates']}", flush=True)
    return summary


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", type=Path, default=Path("data"))
    ap.add_argument("--out-dir", type=Path, default=Path("results"))
    ap.add_argument("--n-nulls-full", type=int, default=2000)
    ap.add_argument("--n-nulls-300s", type=int, default=2000)
    ap.add_argument("--n-injections", type=int, default=2080)
    ap.add_argument("--n-glitches", type=int, default=500)
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()
    run_pre_unblinding_swarm(
        args.data_dir, args.out_dir,
        n_nulls_full=args.n_nulls_full,
        n_nulls_300s=args.n_nulls_300s,
        n_injections=args.n_injections,
        n_glitches=args.n_glitches,
        n_workers=args.workers,
    )
