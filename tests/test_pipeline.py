"""Permanent pytest regression suite for MH370 seismo-hydroacoustic pipeline."""
from __future__ import annotations

from pathlib import Path
import numpy as np
import pytest

from src.config import (
    ENV_FS,
    STATIONS,
    TARGET_DATE,
    build_7th_arc_grid,
    compute_tphase_travel_times,
    haversine_km,
    pwave_travel_time_iasp91_approx,
    sofar_speed_km_s,
)
from src.data_fetch import fetch_station_mseed, load_or_fetch_day
from src.detector_a import score_detector_a
from src.detector_b import score_detector_b
from src.detector_c import (
    build_impact_envelope_template,
    precompute_station_ncc_bank,
    score_detector_c,
    sliding_ncc,
)
from src.preprocess import bandpass_sos, extract_station_features
from src.swarm import PRIMARY_IDX, build_day_features
from src.synthetic import inject_single_station_glitch, inject_synthetic_event_into_day


def test_blinding_guard_blocks_target_date(tmp_path: Path) -> None:
    """Blinding boundary: target date 2014-03-08 MUST raise RuntimeError unless allow_target=True."""
    with pytest.raises(RuntimeError, match="BLINDING GUARD"):
        fetch_station_mseed(STATIONS[0], TARGET_DATE, tmp_path / "x.mseed", allow_target=False)
    with pytest.raises(RuntimeError, match="BLINDING GUARD"):
        load_or_fetch_day(TARGET_DATE, tmp_path, allow_target=False)


def test_7th_arc_grid_geometry() -> None:
    """Verify 7th-arc grid has 93 nodes spanning 25S-40S and ~82E-103E."""
    lats, lons, thetas = build_7th_arc_grid()
    assert len(lats) == 93
    assert np.isclose(lats.min(), -40.0)
    assert np.isclose(lats.max(), -25.0)
    assert lons.min() > 80.0 and lons.max() < 106.0
    assert set(thetas.tolist()) == {41.0, 42.0, 43.0}

    tau, dist = compute_tphase_travel_times(lats, lons)
    assert tau.shape == (93, len(STATIONS))
    assert np.all(dist > 300.0) and np.all(dist < 6000.0)
    # T-phase speed ~ 1.47-1.49 km/s -> travel times 200-4100 s (G.AIS is ~350 km from 40S arc)
    assert np.all(tau > 200.0) and np.all(tau < 4100.0)
    # P-wave must be much faster than T-phase
    tp = pwave_travel_time_iasp91_approx(dist)
    assert np.all(tp < 0.35 * tau)


def test_sofar_speed_decreases_poleward() -> None:
    """SOFAR sound speed is slower at higher southern latitudes."""
    c_trop = sofar_speed_km_s(np.array([-10.0]), np.array([-10.0]))[0]
    c_south = sofar_speed_km_s(np.array([-38.0]), np.array([-38.0]))[0]
    assert 1.47 < c_south < c_trop < 1.50


def test_bandpass_nyquist_safety_20hz_and_40hz() -> None:
    """20 Hz G.AIS and 40 Hz stations filter cleanly without NaN or blowup."""
    rng = np.random.default_rng(42)
    for fs in (20.0, 40.0):
        x = rng.standard_normal(int(fs * 600))
        y = bandpass_sos(x, fs, 1.0, 10.0)
        assert np.all(np.isfinite(y))
        assert 0.1 < np.std(y) < 1.5


def test_sliding_ncc_exact_peak_alignment() -> None:
    """Sliding NCC must peak at ~1.0 at the exact onset index of a planted template."""
    tmpl = build_impact_envelope_template(16.0)
    n = 1000
    x = np.zeros(n, dtype=np.float64)
    onset_idx = 300
    lead_n = int(round(8.0 * ENV_FS))
    x[onset_idx - lead_n : onset_idx - lead_n + len(tmpl)] = tmpl * 5.0 + 1.0
    ncc = sliding_ncc(x, tmpl)
    assert int(np.argmax(ncc)) == onset_idx
    assert ncc[onset_idx] > 0.999


def test_synthetic_injection_recovery_and_glitch_rejection() -> None:
    """
    On synthetic Gaussian background noise across all 7 stations:
    1) A planted SNR=6 ocean impact on the 7th arc must be strongly recovered by Detectors A, B, and C
       within <= 10 s of true t0 and <= 1.5 deg of true latitude.
    2) A planted single-station SNR=20 glitch must be rejected (zero or near-zero score) by B and C.
    """
    rng = np.random.default_rng(12345)
    dur_s = 3600.0
    # Build synthetic quiet day_raw
    day_raw = {}
    for sta in STATIONS:
        n = int(round(dur_s * sta.fs))
        vel = (1e-8 * rng.standard_normal(n)).astype(np.float32)
        day_raw[sta.code] = {"vel": vel, "valid": True, "missing_frac": 0.0, "fs": sta.fs}

    lats, lons, thetas = build_7th_arc_grid()
    tau, dist_km = compute_tphase_travel_times(lats, lons)

    # Plant SNR=6 event at node 46 (~32.5S on 42 deg arc), t0=400 s
    node_i = 46
    t0_true = 400.0
    inj_raw, _ = inject_synthetic_event_into_day(
        day_raw, float(lats[node_i]), float(lons[node_i]), t0_true, network_snr=6.0, rng=rng, jitter_s=2.0
    )

    # Build features on 3600 s synthetic day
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
    ra = score_detector_a(det_a_s, valid_mask, tau, t0_grid, lats, lons, thetas, PRIMARY_IDX)
    rb = score_detector_b(env_t_z, valid_mask, tau, t0_grid, lats, lons, thetas, PRIMARY_IDX)
    rc = score_detector_c(env_t_z, spec_r, valid_mask, tau, dist_km, t0_grid, lats, lons, thetas, PRIMARY_IDX, ncc_bank)

    assert rb["max_score"] > 3.0
    assert abs(rb["best_t0"] - t0_true) <= 10.0
    assert abs(rb["best_lat"] - lats[node_i]) <= 1.5
    assert ra["max_score"] > 10.0
    assert rc["max_score"] > 0.4

    # Single-station SNR=20 glitch on COCO only -> must NOT match multi-station injection score
    gl_raw = inject_single_station_glitch(day_raw, 0, float(t0_true + tau[node_i, 0]), snr=20.0, rng=rng)
    env_g = np.zeros((n_sta, n_time), dtype=np.float32)
    spec_g = np.zeros((n_sta, n_time), dtype=np.float32)
    for i, sta in enumerate(STATIONS):
        f = extract_station_features(gl_raw[sta.code]["vel"], sta.fs)
        env_g[i] = f["env_t_z"]
        spec_g[i] = f["spec_ratio_z"]
    ncc_g = precompute_station_ncc_bank(env_g)
    rb_g = score_detector_b(env_g, valid_mask, tau, t0_grid, lats, lons, thetas, PRIMARY_IDX)
    rc_g = score_detector_c(env_g, spec_g, valid_mask, tau, dist_km, t0_grid, lats, lons, thetas, PRIMARY_IDX, ncc_g)
    assert rb_g["max_score"] < 0.5 * rb["max_score"]
    assert rc_g["max_score"] < 0.5 * rc["max_score"]


def test_decode_mseed_pymseed_iteration_regression(tmp_path: Path) -> None:
    """Regression test: decode_mseed_to_uniform iterates MS3TraceList/MS3TraceID directly."""
    from datetime import datetime, timezone
    from pymseed import MS3TraceList
    from src.data_fetch import decode_mseed_to_uniform

    date_str = "2014-01-18"
    sta = STATIONS[0]  # 40 Hz
    samples = np.sin(np.linspace(0, 20 * np.pi, 400)).astype(np.float32) * 1e6

    tl = MS3TraceList()
    try:
        tl.add_data("FDSN:II_COCO_10_B_H_Z", samples, "f", sta.fs, starttime_str="2014-01-18T00:00:00Z")
    except TypeError:
        tl.add_data("FDSN:II_COCO_10_B_H_Z", samples, "f", sta.fs, "2014-01-18T00:00:00Z")
    mseed_file = tmp_path / "synthetic.mseed"
    tl.to_file(str(mseed_file))

    vel, mfrac, valid = decode_mseed_to_uniform(mseed_file, sta, date_str, duration_s=10.0)
    assert valid is True
    assert mfrac == 0.0
    assert len(vel) == 400
    assert np.allclose(vel, samples / sta.scale, rtol=1e-4)


def test_late_origin_time_out_of_bounds_slice_guard() -> None:
    """Regression test: late t0 where far continental station arrival > WAVEFORM_DURATION_S must not crash."""
    from src.config import WAVEFORM_DURATION_S

    rng = np.random.default_rng(99)
    day_raw = {
        s.code: {
            "vel": (1e-8 * rng.standard_normal(int(round(WAVEFORM_DURATION_S * s.fs)))).astype(np.float32),
            "valid": True,
            "missing_frac": 0.0,
            "fs": s.fs,
        }
        for s in STATIONS
    }
    # Southernmost node (-40S, 80.5E) at late t0 = 5200 s -> WRAB arrival ~ 8900 s > 8400 s
    inj_raw, meta = inject_synthetic_event_into_day(day_raw, -40.0, 80.5, 5200.0, network_snr=5.0, rng=rng)
    assert meta["station_arrivals"]["II.WRAB"] > WAVEFORM_DURATION_S
    # Primary stations must still be inside 8400 s
    for code in ("II.COCO", "II.DGAR", "G.AIS", "IU.NWAO"):
        assert meta["station_arrivals"][code] < WAVEFORM_DURATION_S - 100.0
        assert np.all(np.isfinite(inj_raw[code]["vel"]))


def test_unbounded_relative_cap_survives_blocked_island() -> None:
    """Regression test: 3-station strong event with 1 blocked island must NOT hit a hard ceiling."""
    lats, lons, thetas = build_7th_arc_grid()
    tau, dist_km = compute_tphase_travel_times(lats, lons)
    n_sta = len(STATIONS)
    n_time = 7200
    env_z = np.zeros((n_sta, n_time), dtype=np.float32)
    spec_z = np.zeros((n_sta, n_time), dtype=np.float32)
    valid = np.ones(n_sta, dtype=bool)
    node_i = 46
    t0 = 400.0
    # Plant z=10 at stations 1, 2, 3 while station 0 is completely blocked (z=0)
    for si in (1, 2, 3):
        idx = int(round((t0 + tau[node_i, si]) * ENV_FS))
        env_z[si, idx - 4 : idx + 20] = 10.0
    t0_grid = np.arange(350.0, 450.1, 2.0)
    rb = score_detector_b(env_z, valid, tau, t0_grid, lats, lons, thetas, PRIMARY_IDX)
    assert rb["max_score"] > 9.5  # Top-3 stack must preserve full z=10 amplitude despite 1 blocked station



