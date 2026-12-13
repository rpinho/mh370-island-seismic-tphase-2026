"""Signal preprocessing, bandpass filtering, envelopes, STA/LTA, kurtosis, and spectral ratios."""
from __future__ import annotations

from typing import Dict, Tuple
import numpy as np
from scipy.signal import butter, sosfiltfilt, hilbert, resample_poly
from scipy.ndimage import gaussian_filter1d, uniform_filter1d

from src.config import ENV_FS


def robust_zscore(x: np.ndarray, eps: float = 1e-12) -> np.ndarray:
    """Robustly standardize array using median and MAD (1.4826 * MAD)."""
    med = np.median(x)
    mad = np.median(np.abs(x - med))
    scale = max(1.4826 * mad, eps)
    return (x - med) / scale


def bandpass_sos(x: np.ndarray, fs: float, f_low: float, f_high: float, order: int = 4) -> np.ndarray:
    """Zero-phase Butterworth SOS bandpass filter with Nyquist safety guard."""
    nyq = 0.5 * fs
    hi = min(f_high, 0.92 * nyq)
    lo = max(f_low, 0.01)
    if lo >= hi:
        raise ValueError(f"Invalid passband [{lo}, {hi}] for fs={fs}")
    sos = butter(order, [lo / nyq, hi / nyq], btype="bandpass", output="sos")
    return sosfiltfilt(sos, x)


def detrend_taper(x: np.ndarray, taper_frac: float = 0.01) -> np.ndarray:
    """Remove mean, linear trend, and apply cosine taper."""
    n = len(x)
    if n < 4:
        return np.zeros_like(x, dtype=np.float64)
    y = x.astype(np.float64, copy=True)
    y -= np.mean(y)
    # Fast linear detrend
    t = np.linspace(-1.0, 1.0, n)
    slope = np.dot(t, y) / np.dot(t, t)
    y -= slope * t
    m = max(1, int(n * taper_frac))
    win = 0.5 * (1.0 - np.cos(np.pi * np.arange(m) / m))
    y[:m] *= win
    y[-m:] *= win[::-1]
    return y


def compute_envelope_2hz(x_bp: np.ndarray, fs: float, smooth_s: float = 6.0) -> np.ndarray:
    """
    Compute analytic Hilbert envelope, downsample to ENV_FS (2 Hz),
    and smooth with a Gaussian kernel of sigma = smooth_s / 2.355 (FWHM = smooth_s).
    """
    # Use analytic signal power envelope; pad/slice cleanly
    env = np.abs(hilbert(x_bp))
    decim = int(round(fs / ENV_FS))
    if decim > 1:
        # Block RMS/mean decimation avoids ringing on sharp transients
        n_out = len(env) // decim
        env_2hz = np.sqrt(np.mean(env[: n_out * decim].reshape(n_out, decim) ** 2, axis=1))
    else:
        env_2hz = env
    sigma_samples = max(0.5, (smooth_s / 2.355) * ENV_FS)
    env_smooth = gaussian_filter1d(env_2hz, sigma=sigma_samples, mode="nearest")
    return env_smooth


def recursive_stalta_2hz(env_2hz: np.ndarray, sta_s: float = 5.0, lta_s: float = 60.0) -> np.ndarray:
    """
    Compute causal recursive STA/LTA on a 2 Hz amplitude envelope.
    Vectorized exponential moving average (IIR) matching classic seismic recursive STA/LTA.
    """
    from scipy.signal import lfilter

    c_sta = 1.0 / (sta_s * ENV_FS)
    c_lta = 1.0 / (lta_s * ENV_FS)
    # Energy (squared envelope) for classic STA/LTA sensitivity
    p = env_2hz ** 2
    p0 = float(np.median(p[: max(10, int(lta_s * ENV_FS))])) + 1e-30
    sta = lfilter([c_sta], [1.0, -(1.0 - c_sta)], p, zi=[p0 * (1.0 - c_sta)])[0]
    lta = lfilter([c_lta], [1.0, -(1.0 - c_lta)], p, zi=[p0 * (1.0 - c_lta)])[0]
    ratio = sta / np.maximum(lta, p0 * 1e-3)
    # Suppress startup transient (first lta_s)
    n_burn = int(lta_s * ENV_FS)
    ratio[:n_burn] = 1.0
    return ratio


def rolling_excess_kurtosis_2hz(x_bp: np.ndarray, fs: float, win_s: float = 15.0) -> np.ndarray:
    """
    Compute rolling excess kurtosis of a bandpass-filtered waveform, evaluated on the 2 Hz grid.
    Uses exact second and fourth central moments in sliding window via uniform_filter1d.
    """
    decim = int(round(fs / ENV_FS))
    n_out = len(x_bp) // decim
    # Compute 2 Hz block sums of x, x^2, x^3, x^4 (zero-mean bandpass so x_bar ~ 0)
    xb = x_bp[: n_out * decim].reshape(n_out, decim)
    m2_blk = np.mean(xb ** 2, axis=1)
    m4_blk = np.mean(xb ** 4, axis=1)

    win_n = max(3, int(round(win_s * ENV_FS)))
    m2 = uniform_filter1d(m2_blk, size=win_n, mode="nearest")
    m4 = uniform_filter1d(m4_blk, size=win_n, mode="nearest")
    kurt = m4 / np.maximum(m2 ** 2, 1e-30) - 3.0
    return np.clip(kurt, -3.0, 100.0)


def extract_station_features(raw_vel: np.ndarray, fs: float) -> Dict[str, np.ndarray]:
    """
    Extract all frozen per-station features on the uniform 2 Hz (0.5 s) grid:
      - env_tphase_z: MAD-standardized log10 Hilbert envelope in T-phase band (1-10 Hz / 1-8.5 Hz)
      - env_body_z: MAD-standardized log10 Hilbert envelope in body-wave band (0.5-5 Hz)
      - det_a_score: Multi-band kurtosis + recursive STA/LTA transient score
      - spec_ratio_z: Standardized log(E_{3-8Hz} / E_{0.5-1.5Hz}) discriminant
    """
    x = detrend_taper(raw_vel)
    nyq = 0.5 * fs
    t_hi = 10.0 if nyq >= 15.0 else 8.5

    # Primary T-phase band
    x_t = bandpass_sos(x, fs, 1.0, t_hi)
    env_t = compute_envelope_2hz(x_t, fs, smooth_s=6.0)
    log_env_t = np.log10(np.maximum(env_t, 1e-20))
    env_t_z = robust_zscore(log_env_t)

    # Body-wave band (0.5 - 5.0 Hz)
    x_b = bandpass_sos(x, fs, 0.5, 5.0)
    env_b = compute_envelope_2hz(x_b, fs, smooth_s=6.0)
    env_b_z = robust_zscore(np.log10(np.maximum(env_b, 1e-20)))

    # Multi-band kurtosis + recursive STA/LTA for Detector A
    subbands = [(1.0, 3.0), (3.0, 6.0), (6.0, min(9.0, 0.85 * nyq)), (0.5, 5.0)]
    band_scores = []
    for flo, fhi in subbands:
        xb = bandpass_sos(x, fs, flo, fhi)
        eb = compute_envelope_2hz(xb, fs, smooth_s=4.0)
        stalta = recursive_stalta_2hz(eb, sta_s=5.0, lta_s=60.0)
        kurt = rolling_excess_kurtosis_2hz(xb, fs, win_s=15.0)
        s_stalta = robust_zscore(np.log10(np.maximum(stalta, 1e-6)))
        s_kurt = np.clip(robust_zscore(kurt), 0.0, 10.0)
        band_scores.append(s_stalta + 0.5 * s_kurt)
    det_a_score = np.max(np.vstack(band_scores), axis=0)

    # Spectral ratio discriminant for Detector C: E_{3-8 Hz} / E_{0.5-1.5 Hz}
    x_hi = bandpass_sos(x, fs, 3.0, min(8.0, 0.85 * nyq))
    x_lo = bandpass_sos(x, fs, 0.5, 1.5)
    e_hi = compute_envelope_2hz(x_hi, fs, smooth_s=8.0)
    e_lo = compute_envelope_2hz(x_lo, fs, smooth_s=8.0)
    spec_ratio = np.log10(np.maximum(e_hi, 1e-20) / np.maximum(e_lo, 1e-20))
    spec_ratio_z = np.clip(robust_zscore(spec_ratio), -2.0, 4.0)

    return {
        "env_t_z": env_t_z.astype(np.float32),
        "env_b_z": env_b_z.astype(np.float32),
        "det_a_score": det_a_score.astype(np.float32),
        "spec_ratio_z": spec_ratio_z.astype(np.float32),
        "env_t_raw": env_t.astype(np.float32),
    }
