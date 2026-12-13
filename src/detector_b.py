"""Detector B: Coherent multi-station T-phase envelope shift-and-stack beamformer."""
from __future__ import annotations

from typing import Dict, Optional, Sequence
import numpy as np
from scipy.ndimage import maximum_filter1d

from src.config import ENV_FS


def score_detector_b(
    env_t_z: np.ndarray,
    valid_mask: np.ndarray,
    tau: np.ndarray,
    t0_grid: np.ndarray,
    grid_lats: np.ndarray,
    grid_lons: np.ndarray,
    grid_thetas: np.ndarray,
    station_indices: Optional[Sequence[int]] = None,
    z2_guard: float = 2.0,
    tol_s: float = 6.0,
    z_cap: float = 6.0,
    min_stations: int = 2,
) -> Dict[str, object]:
    """
    Evaluate Detector B (Nth-root n=2 signed envelope stack with second-highest-station guard).
    Args:
        env_t_z: shape (N_sta, N_time) MAD-standardized log10 Hilbert envelope at ENV_FS (2 Hz)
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

    n_time = env_t_z.shape[1]
    win_samples = max(1, int(round(2.0 * tol_s * ENV_FS)) + 1)
    aligned = np.zeros((len(idx_sta), n_grid, n_t0), dtype=np.float32)
    for k, si in enumerate(idx_sta):
        z_tol = maximum_filter1d(env_t_z[si], size=win_samples, mode="nearest") if win_samples > 1 else env_t_z[si]
        t_arr_idx = np.round((t0_grid[None, :] + tau[:, si : si + 1]) * ENV_FS).astype(np.int32)
        in_bounds = (t_arr_idx >= 0) & (t_arr_idx < n_time)
        t_arr_clip = np.clip(t_arr_idx, 0, n_time - 1)
        vals = z_tol[t_arr_clip]
        aligned[k] = np.where(in_bounds, vals, 0.0)

    # Relative cap at 1.5 * z2 crushes single-station SNR=20 glitches while leaving
    # genuine multi-station events unbounded (even with 1 bathymetrically blocked station)
    sorted_raw = np.sort(aligned, axis=0)
    z2 = sorted_raw[-2]
    rel_cap = np.minimum(aligned, 1.5 * np.maximum(z2, 0.0)[None, :, :])

    # Nth-root (n=2) signed stack over top-3 stations (resilient to 1 blocked station)
    k_top = min(3, len(idx_sta))
    top_k = np.sort(rel_cap, axis=0)[-k_top:, :, :]
    r_signed = np.sign(top_k) * np.sqrt(np.abs(top_k))
    r_bar = np.mean(r_signed, axis=0)
    beam = np.sign(r_bar) * (r_bar ** 2)

    n_pos = np.sum(aligned >= z2_guard, axis=0)
    score_grid = np.where((z2 >= z2_guard) & (beam > 0.0), beam, 0.0).astype(np.float32)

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
        "n_contributing": int(n_pos[bi, bt]),
        "per_station_scores": {int(idx_sta[k]): float(aligned[k, bi, bt]) for k in range(len(idx_sta))},
    }
