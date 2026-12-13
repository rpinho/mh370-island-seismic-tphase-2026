"""Physics-based synthetic ocean-impact T-phase waveform generator and time-domain injector."""
from __future__ import annotations

from typing import Dict, List, Optional, Tuple
import numpy as np

from src.config import STATIONS, Station, haversine_km, sofar_speed_km_s
from src.preprocess import bandpass_sos


ROLE_COUPLING: Dict[str, float] = {
    "island": 1.0,
    "coastal": 0.60,
    "continental": 0.25,
}


def generate_tphase_wavepacket(
    fs: float,
    dist_km: float,
    rng: np.random.Generator,
    rise_s: Optional[float] = None,
    f_low: float = 1.5,
    f_high: float = 8.0,
) -> np.ndarray:
    """
    Generate a unit-peak-RMS dispersive broadband SOFAR T-phase wavepacket at sampling rate fs.
    Duration scales with distance: T_coda(D) = 8 + 0.004 * D_km.
    """
    if rise_s is None:
        rise_s = float(rng.uniform(2.0, 4.5))
    coda_s = 8.0 + 0.004 * dist_km
    dur_s = min(150.0, 4.0 * coda_s + 15.0)
    n = int(round(dur_s * fs))
    t = np.arange(n, dtype=np.float64) / fs

    # Broadband random carrier in T-phase passband
    nyq = 0.5 * fs
    hi = min(f_high, 0.85 * nyq)
    noise = rng.standard_normal(n)
    carrier = bandpass_sos(noise, fs, f_low, hi, order=4)

    # Dispersive envelope: rapid rise, exponential SOFAR coda
    env = (1.0 - np.exp(-t / rise_s)) * np.exp(-t / coda_s)
    pkt = carrier * env

    # Normalize so peak 4-second RMS equals 1.0
    win = max(1, int(round(4.0 * fs)))
    cs = np.concatenate(([0.0], np.cumsum(pkt * pkt)))
    peak_rms = float(np.sqrt(np.max((cs[win:] - cs[:-win]) / win)))
    if peak_rms > 0:
        pkt /= peak_rms
    return pkt


def inject_synthetic_event_into_day(
    day_raw: Dict[str, Dict[str, object]],
    src_lat: float,
    src_lon: float,
    t0_s: float,
    network_snr: float,
    rng: np.random.Generator,
    jitter_s: float = 8.0,
    block_one_island: bool = False,
) -> Tuple[Dict[str, Dict[str, object]], Dict[str, object]]:
    """
    Superpose a synthetic ocean-impact T-phase arrival directly into raw velocity traces
    of a real control day. Returns (modified_day_raw, truth_metadata).
    """
    dists = np.array([float(haversine_km(src_lat, src_lon, s.lat, s.lon)) for s in STATIONS])
    speeds = np.array([float(sofar_speed_km_s(src_lat, s.lat)) for s in STATIONS])
    taus = dists / speeds

    # Median distance among island/coastal stations for SNR normalization
    primary_dists = dists[:4]
    d_med = float(np.median(primary_dists))

    blocked_idx = -1
    if block_one_island:
        blocked_idx = int(rng.integers(0, 3))  # COCO, DGAR, or AIS

    out: Dict[str, Dict[str, object]] = {}
    station_snrs: Dict[str, float] = {}
    station_arrivals: Dict[str, float] = {}

    for i, sta in enumerate(STATIONS):
        entry = day_raw[sta.code]
        vel = np.array(entry["vel"], dtype=np.float64, copy=True)
        valid = bool(entry["valid"])
        fs = float(entry["fs"])

        if valid and i != blocked_idx:
            # Cylindrical SOFAR spreading + mild acoustic attenuation + role coupling
            geom = np.sqrt(d_med / max(dists[i], 100.0)) * np.exp(-0.00015 * (dists[i] - d_med))
            sta_snr = float(network_snr * geom * ROLE_COUPLING[sta.role])

            # Local background RMS in T-phase band around arrival window
            t_arr = float(t0_s + taus[i] + rng.uniform(-jitter_s, jitter_s))
            i0 = int(round(t_arr * fs))
            bg_s = max(0, i0 - int(120 * fs))
            bg_e = min(len(vel), i0 + int(120 * fs))
            if bg_e - bg_s > int(20 * fs):
                nyq = 0.5 * fs
                bg_bp = bandpass_sos(vel[bg_s:bg_e], fs, 1.0, min(10.0, 0.85 * nyq))
                # Robust MAD-based RMS estimate so a passing glitch doesn't inflate injection
                bg_rms = float(1.4826 * np.median(np.abs(bg_bp - np.median(bg_bp))))
            else:
                bg_rms = float(np.std(vel))

            pkt = generate_tphase_wavepacket(fs, float(dists[i]), rng)
            if 0 <= i0 < len(vel):
                end_i = min(len(vel), i0 + len(pkt))
                vel[i0:end_i] += (sta_snr * bg_rms) * pkt[: end_i - i0]

            station_snrs[sta.code] = sta_snr
            station_arrivals[sta.code] = t_arr
        else:
            station_snrs[sta.code] = 0.0
            station_arrivals[sta.code] = -1.0

        out[sta.code] = {
            "vel": vel.astype(np.float32),
            "valid": valid,
            "missing_frac": entry["missing_frac"],
            "fs": fs,
        }

    meta = {
        "src_lat": src_lat,
        "src_lon": src_lon,
        "t0_s": t0_s,
        "network_snr": network_snr,
        "blocked_station": STATIONS[blocked_idx].code if blocked_idx >= 0 else None,
        "station_snrs": station_snrs,
        "station_arrivals": station_arrivals,
    }
    return out, meta


def inject_single_station_glitch(
    day_raw: Dict[str, Dict[str, object]],
    sta_idx: int,
    t_glitch_s: float,
    snr: float,
    rng: np.random.Generator,
) -> Dict[str, Dict[str, object]]:
    """Plant a strong single-station SNR=20 broadband transient to test multi-station glitch rejection."""
    out: Dict[str, Dict[str, object]] = {}
    for i, sta in enumerate(STATIONS):
        entry = day_raw[sta.code]
        vel = np.array(entry["vel"], dtype=np.float64, copy=True)
        fs = float(entry["fs"])
        if i == sta_idx and bool(entry["valid"]):
            i0 = int(round(t_glitch_s * fs))
            bg_s = max(0, i0 - int(120 * fs))
            bg_e = min(len(vel), i0 + int(120 * fs))
            nyq = 0.5 * fs
            bg_bp = bandpass_sos(vel[bg_s:bg_e], fs, 1.0, min(10.0, 0.85 * nyq))
            bg_rms = float(1.4826 * np.median(np.abs(bg_bp - np.median(bg_bp))))
            pkt = generate_tphase_wavepacket(fs, 2000.0, rng)
            if 0 <= i0 < len(vel):
                end_i = min(len(vel), i0 + len(pkt))
                vel[i0:end_i] += (snr * bg_rms) * pkt[: end_i - i0]
        out[sta.code] = {
            "vel": vel.astype(np.float32),
            "valid": bool(entry["valid"]),
            "missing_frac": entry["missing_frac"],
            "fs": fs,
        }
    return out
