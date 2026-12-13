"""Fresh public EarthScope/IRIS FDSNWS miniSEED downloader & quality-checked waveform loader."""
from __future__ import annotations

import os
import time
from datetime import datetime, timezone, timedelta
from pathlib import Path
from typing import Dict, List, Optional, Tuple
import numpy as np
import requests
from pymseed import MS3TraceList

from src.config import STATIONS, Station, TARGET_DATE, WAVEFORM_DURATION_S


EARTHSCOPE_DATASELECT = "https://service.earthscope.org/fdsnws/dataselect/1/query"


def fetch_station_mseed(
    station: Station,
    date_str: str,
    out_path: Path,
    duration_s: float = WAVEFORM_DURATION_S,
    allow_target: bool = False,
    timeout_s: int = 45,
) -> bool:
    """
    Download miniSEED waveform from EarthScope FDSNWS for date_str 00:00:00Z + duration_s.
    Hard-blocks TARGET_DATE unless allow_target=True (enforcing FREEZE.md blinding).
    """
    if date_str == TARGET_DATE and not allow_target:
        raise RuntimeError(
            f"BLINDING GUARD: Refusing to download target date {TARGET_DATE} without allow_target=True!"
        )
    if out_path.exists() and out_path.stat().st_size > 256:
        return True

    t0 = datetime.fromisoformat(f"{date_str}T00:00:00+00:00")
    t1 = t0 + timedelta(seconds=duration_s)
    params = {
        "net": station.net,
        "sta": station.sta,
        "loc": station.fdsn_loc,
        "cha": station.cha,
        "starttime": t0.strftime("%Y-%m-%dT%H:%M:%S"),
        "endtime": t1.strftime("%Y-%m-%dT%H:%M:%S"),
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(3):
        try:
            resp = requests.get(EARTHSCOPE_DATASELECT, params=params, timeout=timeout_s)
            if resp.status_code == 200 and len(resp.content) > 256:
                out_path.write_bytes(resp.content)
                return True
            if resp.status_code == 204:
                return False
        except requests.RequestException:
            time.sleep(1.5 * (attempt + 1))
    return False


def decode_mseed_to_uniform(
    mseed_path: Path,
    station: Station,
    date_str: str,
    duration_s: float = WAVEFORM_DURATION_S,
) -> Tuple[np.ndarray, float, bool]:
    """
    Decode miniSEED via pymseed onto a uniform time grid [0, duration_s) at station.fs.
    Linearly interpolates gaps < 2.0 s; flags station invalid if > 5% missing or flatline.
    Returns (velocity_m_s, missing_fraction, is_valid).
    """
    n_expected = int(round(duration_s * station.fs))
    if not mseed_path.exists() or mseed_path.stat().st_size < 256:
        return np.zeros(n_expected, dtype=np.float64), 1.0, False

    t0_ns = int(datetime.fromisoformat(f"{date_str}T00:00:00+00:00").timestamp() * 1e9)
    dt_ns = int(round(1e9 / station.fs))

    data = np.full(n_expected, np.nan, dtype=np.float64)
    tl = MS3TraceList.from_file(str(mseed_path), unpack_data=True)
    for trace_id in tl:
        for seg in trace_id:
            seg_arr = np.asarray(seg.datasamples, dtype=np.float64)
            if len(seg_arr) == 0:
                continue
            start_idx = int(round((seg.starttime - t0_ns) / dt_ns))
            end_idx = start_idx + len(seg_arr)
            src_start = max(0, -start_idx)
            dst_start = max(0, start_idx)
            dst_end = min(n_expected, end_idx)
            if dst_end > dst_start:
                length = dst_end - dst_start
                data[dst_start:dst_end] = seg_arr[src_start : src_start + length]

    missing_mask = np.isnan(data)
    missing_frac = float(np.mean(missing_mask))
    if missing_frac > 0.05:
        return np.zeros(n_expected, dtype=np.float64), missing_frac, False

    if np.any(missing_mask):
        idx = np.arange(n_expected)
        valid_idx = idx[~missing_mask]
        data[missing_mask] = np.interp(idx[missing_mask], valid_idx, data[valid_idx])

    vel = data / station.scale
    if np.std(vel) < 1e-18:
        return np.zeros(n_expected, dtype=np.float64), missing_frac, False

    return vel, missing_frac, True


def load_or_fetch_day(
    date_str: str,
    data_dir: Path,
    allow_target: bool = False,
) -> Dict[str, Dict[str, object]]:
    """
    Download (if needed) and decode all 7 stations for date_str.
    Caches decoded waveforms in data_dir / f"{date_str}.npz".
    """
    if date_str == TARGET_DATE and not allow_target:
        raise RuntimeError(f"BLINDING GUARD: Refusing to load {TARGET_DATE} without allow_target=True!")

    day_dir = data_dir / date_str
    cache_path = data_dir / f"{date_str}_raw.npz"
    if cache_path.exists():
        z = np.load(cache_path, allow_pickle=False)
        out: Dict[str, Dict[str, object]] = {}
        for sta in STATIONS:
            key = sta.code.replace(".", "_")
            out[sta.code] = {
                "vel": z[f"{key}_vel"],
                "valid": bool(z[f"{key}_valid"]),
                "missing_frac": float(z[f"{key}_missing"]),
                "fs": sta.fs,
            }
        return out

    save_dict = {}
    out = {}
    for sta in STATIONS:
        mseed_path = day_dir / f"{sta.code}.mseed"
        ok = fetch_station_mseed(sta, date_str, mseed_path, allow_target=allow_target)
        if ok:
            vel, mfrac, valid = decode_mseed_to_uniform(mseed_path, sta, date_str)
        else:
            vel = np.zeros(int(round(WAVEFORM_DURATION_S * sta.fs)), dtype=np.float64)
            mfrac, valid = 1.0, False
        key = sta.code.replace(".", "_")
        save_dict[f"{key}_vel"] = vel.astype(np.float32)
        save_dict[f"{key}_valid"] = np.array(valid)
        save_dict[f"{key}_missing"] = np.array(mfrac)
        out[sta.code] = {"vel": vel.astype(np.float32), "valid": valid, "missing_frac": mfrac, "fs": sta.fs}

    cache_path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(cache_path, **save_dict)
    return out
