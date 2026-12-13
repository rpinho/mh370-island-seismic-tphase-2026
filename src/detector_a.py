"""Detector A: Multi-band kurtosis + recursive STA/LTA causal coincidence trigger."""
from __future__ import annotations

from typing import Dict, List, Optional, Sequence
import numpy as np
from scipy.ndimage import maximum_filter1d

from src.config import ENV_FS


def score_detector_a(
    det_a_scores: np.ndarray,
    valid_mask: np.ndarray,
    tau: np.ndarray,
    t0_grid: np.ndarray,
    grid_lats: np.ndarray,
    grid_lons: np.ndarray,
    grid_thetas: np.ndarray,
    station_indices: Optional[Sequence[int]] = None,
    tol_s: float = 15.0,
    sta_thresh: float = 3.0,
    sta_cap: float = 12.0,
    min_stations: int = 2,
) -> Dict[str, object]:
    """
    Evaluate Detector A over (N_grid, N_t0).
    Args:
        det_a_scores: shape (N_sta, N_time) at ENV_FS (2 Hz)
        valid_mask: bool shape (N_sta,)
        tau: shape (N_grid, N_sta) travel times in seconds
        t0_grid: shape (N_t0,) origin times in seconds
    """
    if station_indices is None:
        idx_sta = np.where(valid_mask)[0]
    else:
        idx_sta = np.array([i for i in station_indices if valid_mask[i]], dtype=np.int32)

    n_grid = tau.shape[0]
    n_t0 = len(t0_grid)
    if len(idx_sta) < min_stations:
        return {
            "score_grid": np.zeros((n_grid, n_t0), dtype=np.float32),
            "max_score": 0.0,
            "best_node_idx": 0,
            "best_lat": float(grid_lats[0]),
            "best_lon": float(grid_lons[0]),
            "best_theta": float(grid_thetas[0]),
            "best_t0": float(t0_grid[0]),
            "n_contributing": 0,
            "per_station_scores": {},
        }

    n_time = det_a_scores.shape[1]
    win_samples = int(round(2.0 * tol_s * ENV_FS)) + 1

    # Stack aligned per-station max scores within ±tol_s
    aligned = np.zeros((len(idx_sta), n_grid, n_t0), dtype=np.float32)
    for k, si in enumerate(idx_sta):
        s_max = maximum_filter1d(det_a_scores[si], size=win_samples, mode="nearest")
        t_arr_idx = np.round((t0_grid[None, :] + tau[:, si : si + 1]) * ENV_FS).astype(np.int32)
        in_bounds = (t_arr_idx >= 0) & (t_arr_idx < n_time)
        t_arr_clip = np.clip(t_arr_idx, 0, n_time - 1)
        vals = s_max[t_arr_clip]
        vals = np.where(in_bounds, vals, 0.0)
        aligned[k] = vals

    n_trig = np.sum(aligned > sta_thresh, axis=0)  # (N_grid, N_t0)
    pos_aligned = np.maximum(aligned, 0.0)
    # Sort descending along station axis; relative cap at 1.5 * top2 crushes single-station glitches
    # without capping genuine 2- or 3-station events (even with bathymetric blockage)
    sorted_s = np.sort(pos_aligned, axis=0)
    if len(idx_sta) >= 2:
        top2 = sorted_s[-2]
        rel_cap = np.minimum(pos_aligned, 1.5 * top2[None, :, :])
        k_top = min(3, len(idx_sta))
        top_k_sum = np.sum(np.sort(rel_cap, axis=0)[-k_top:, :, :], axis=0)
        score_grid = np.where((n_trig >= min_stations) & (top2 > sta_thresh), top_k_sum, 0.0).astype(np.float32)
    else:
        score_grid = np.zeros((n_grid, n_t0), dtype=np.float32)

    flat_best = int(np.argmax(score_grid))
    bi, bt = np.unravel_index(flat_best, score_grid.shape)
    return {
        "score_grid": score_grid,
        "max_score": float(score_grid[bi, bt]),
        "best_node_idx": int(bi),
        "best_lat": float(grid_lats[bi]),
        "best_lon": float(grid_lons[bi]),
        "best_theta": float(grid_thetas[bi]),
        "best_t0": float(t0_grid[bt]),
        "n_contributing": int(n_trig[bi, bt]),
        "per_station_scores": {int(idx_sta[k]): float(aligned[k, bi, bt]) for k in range(len(idx_sta))},
    }
