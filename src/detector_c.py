"""Detector C: Matched-filter water-impact spectral template detector."""
from __future__ import annotations

from typing import Dict, Optional, Sequence, Tuple
import numpy as np
from scipy.signal import correlate
from scipy.ndimage import maximum_filter1d, uniform_filter1d

from src.config import ENV_FS


TEMPLATE_CODA_WIDTHS_S: Tuple[float, ...] = (12.0, 16.0, 20.0, 26.0)


def build_impact_envelope_template(coda_s: float, rise_s: float = 3.0, fs: float = ENV_FS) -> np.ndarray:
    """
    Build zero-mean, unit-norm water-impact T-phase envelope template:
    rapid rise (~3 s) followed by exponential dispersive SOFAR coda of decay time coda_s.
    Centered so peak onset aligns near the template center/start (lead pad 8 s, tail 2.5*coda_s).
    """
    lead_n = int(round(8.0 * fs))
    tail_n = int(round(2.5 * coda_s * fs))
    t = np.arange(-lead_n, tail_n + 1, dtype=np.float64) / fs
    h = np.zeros_like(t)
    pos = t >= 0.0
    # Smooth rise * exponential decay: (1 - exp(-t/rise)) * exp(-t/coda)
    h[pos] = (1.0 - np.exp(-t[pos] / rise_s)) * np.exp(-t[pos] / coda_s)
    # Zero-mean, unit-L2-norm
    h -= np.mean(h)
    norm = np.linalg.norm(h)
    if norm > 0:
        h /= norm
    return h.astype(np.float64)


def sliding_ncc(x: np.ndarray, template: np.ndarray) -> np.ndarray:
    """
    Exact zero-mean, unit-norm normalized cross-correlation (NCC) between 1D signal x
    and zero-mean unit-norm template, aligned so index t corresponds to template onset t=0
    (located at offset lead_n = int(round(8.0 * ENV_FS)) inside template).
    """
    m = len(template)
    n = len(x)
    if n < m:
        return np.zeros(n, dtype=np.float32)

    x64 = x.astype(np.float64, copy=False)
    # Valid correlation: c[j] = sum_{k=0}^{m-1} x[j+k] * template[k]
    num = correlate(x64, template, mode="valid", method="fft")
    # Local variance of x over window length m
    cs1 = np.concatenate(([0.0], np.cumsum(x64)))
    cs2 = np.concatenate(([0.0], np.cumsum(x64 * x64)))
    sum_x = cs1[m:] - cs1[:-m]
    sum_x2 = cs2[m:] - cs2[:-m]
    var_x = np.maximum(sum_x2 - (sum_x * sum_x) / m, 1e-12)
    ncc_valid = num / np.sqrt(var_x)

    # Align so output[t] corresponds to onset at index t (j + lead_n = t -> j = t - lead_n)
    lead_n = int(round(8.0 * ENV_FS))
    out = np.zeros(n, dtype=np.float32)
    start_t = lead_n
    end_t = start_t + len(ncc_valid)
    if end_t <= n:
        out[start_t:end_t] = np.clip(ncc_valid, -1.0, 1.0)
    else:
        avail = n - start_t
        if avail > 0:
            out[start_t:n] = np.clip(ncc_valid[:avail], -1.0, 1.0)
    return out


def precompute_station_ncc_bank(env_t_z: np.ndarray) -> np.ndarray:
    """
    Precompute sliding NCC for each station against the 4 range-dependent templates.
    Returns shape (N_sta, len(TEMPLATE_CODA_WIDTHS_S), N_time).
    """
    n_sta, n_time = env_t_z.shape
    templates = [build_impact_envelope_template(w) for w in TEMPLATE_CODA_WIDTHS_S]
    bank = np.zeros((n_sta, len(templates), n_time), dtype=np.float32)
    for si in range(n_sta):
        for wi, tmpl in enumerate(templates):
            bank[si, wi] = sliding_ncc(env_t_z[si], tmpl)
    return bank


def score_detector_c(
    env_t_z: np.ndarray,
    spec_ratio_z: np.ndarray,
    valid_mask: np.ndarray,
    tau: np.ndarray,
    dist_km: np.ndarray,
    t0_grid: np.ndarray,
    grid_lats: np.ndarray,
    grid_lons: np.ndarray,
    grid_thetas: np.ndarray,
    station_indices: Optional[Sequence[int]] = None,
    ncc_bank: Optional[np.ndarray] = None,
    ncc_thresh: float = 0.35,
    z_thresh: float = 2.0,
    tol_s: float = 3.0,
    min_stations: int = 2,
) -> Dict[str, object]:
    """
    Evaluate Detector C (Matched-filter water-impact template + spectral ratio discriminant).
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

    if ncc_bank is None:
        ncc_bank = precompute_station_ncc_bank(env_t_z)

    n_time = env_t_z.shape[1]
    widths_arr = np.array(TEMPLATE_CODA_WIDTHS_S)
    win_samples = max(1, int(round(2.0 * tol_s * ENV_FS)) + 1)

    aligned_ncc = np.zeros((len(idx_sta), n_grid, n_t0), dtype=np.float32)
    aligned_z = np.zeros((len(idx_sta), n_grid, n_t0), dtype=np.float32)
    aligned_spec = np.zeros((len(idx_sta), n_grid, n_t0), dtype=np.float32)

    for k, si in enumerate(idx_sta):
        # Range-dependent coda width T_coda(D) = 8 + 0.004 * D_km
        coda_pred = 8.0 + 0.004 * dist_km[:, si]  # (N_grid,)
        w_idx = np.argmin(np.abs(coda_pred[:, None] - widths_arr[None, :]), axis=1)  # (N_grid,)

        t_arr_idx = np.round((t0_grid[None, :] + tau[:, si : si + 1]) * ENV_FS).astype(np.int32)
        in_bounds = (t_arr_idx >= 0) & (t_arr_idx < n_time)
        t_arr_clip = np.clip(t_arr_idx, 0, n_time - 1)

        # Apply ±tol_s dispersion tolerance to per-station NCC & envelope z
        ncc_tol = maximum_filter1d(ncc_bank[si], size=win_samples, axis=-1, mode="nearest") if win_samples > 1 else ncc_bank[si]
        z_tol = maximum_filter1d(env_t_z[si], size=win_samples, mode="nearest") if win_samples > 1 else env_t_z[si]
        sp_tol = maximum_filter1d(spec_ratio_z[si], size=win_samples, mode="nearest") if win_samples > 1 else spec_ratio_z[si]

        ncc_vals = ncc_tol[w_idx[:, None], t_arr_clip]
        z_vals = z_tol[t_arr_clip]
        sp_vals = sp_tol[t_arr_clip]

        aligned_ncc[k] = np.where(in_bounds, ncc_vals, 0.0)
        aligned_z[k] = np.where(in_bounds, z_vals, 0.0)
        aligned_spec[k] = np.where(in_bounds, sp_vals, 0.0)

    # Per-station matched-filter + spectral discriminant score (unbounded above, relative-capped at 1.5*c2)
    sta_hit = (aligned_ncc >= ncc_thresh) & (aligned_z >= z_thresh)
    n_hits = np.sum(sta_hit, axis=0)

    spec_weight = 1.0 + 0.15 * np.maximum(0.0, aligned_spec)
    amp_weight = np.log1p(np.maximum(0.0, aligned_z))
    per_sta_contrib = np.maximum(0.0, aligned_ncc) * spec_weight * amp_weight

    # Relative cap at 1.5 * c2 crushes single-station glitches without capping genuine 2-3 station events
    sorted_c = np.sort(per_sta_contrib, axis=0)
    c2 = sorted_c[-2]
    rel_c = np.minimum(per_sta_contrib, 1.5 * c2[None, :, :])
    k_top = min(3, len(idx_sta))
    top_k_mean = np.mean(np.sort(rel_c, axis=0)[-k_top:, :, :], axis=0)
    score_grid = np.where(n_hits >= min_stations, top_k_mean, 0.0).astype(np.float32)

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
        "n_contributing": int(n_hits[bi, bt]),
        "per_station_scores": {int(idx_sta[k]): float(per_sta_contrib[k, bi, bt]) for k in range(len(idx_sta))},
    }
