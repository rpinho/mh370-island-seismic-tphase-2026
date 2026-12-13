# REFEREE_R1.md — Independent Blind Clean-Room Referee Report

**Target Repository:** `rpinho/mh370-island-seismic-tphase-2026` (pre-release clean-room audit)
**Classification:** `SOCIAL EMBARGO` (MH370 private)
**Reviewed Commit:** `181a6417a448aab6c10336225a0d853ab9250e22`
**Compute Host:** Apple Silicon isolated referee environment (fresh clone, clean Python venv)
**Verdict:** **`VERDICT: MINOR REVISION`**

---

## 1. Executive Summary

The core scientific result — a blind, pre-registered multi-station Indian Ocean seismic & island T-phase search over `2014-03-08 00:00–01:30 UTC` yielding a null detection (`Detector C = 1.2947` vs `p <= 1e-3` threshold `2.0574`, `p > 0.5`) and a calibrated upper limit (`E_acoustic >= 3.2e8 J` coupled into SOFAR, with normal B777 surface-splash coupling suppressed by `-21.4 dB` via Lloyd's mirror) — is **reproducible bit-for-bit** from a clean fresh clone and backed by authentic EarthScope FDSNWS data.

However, independent clean-room execution on M4 identified **two concrete audit/documentation discrepancies** (`M1`, `M2`) where auxiliary artifacts (`results/assumptions_audit.json`, `ASSUMPTIONS.md`, and `GRIEF.md`) were not regenerated after the v3 detector update (`e27f56b`), including an **overturned claim** about Detector C rejecting a simulated teleseismic M6.0 P-wave. Fixing these requires no re-unblinding and no changes to the frozen detectors or March 8 result; hence **`VERDICT: MINOR REVISION`**.

---

## 2. Independent Verification Checklist

| Check | Result | Exact Verified Numbers |
|---|---|---|
| **Git pre-registration ordering** | **PASS** | `231c300` (`FREEZE.md` v1) -> `d566d97`/`e27f56b` (v2/v3 calibration on control days only; `BLINDING GUARD` in `src/data_fetch.py:31-34,122-123`) -> `eaed1cf` (`pre_unblinding_swarm.json` `ALL_PASSED=True` + final `FREEZE.md`) -> `e841563` (`unblinded_2014_03_08.json`). |
| **Fresh-clone `pytest` on M4** | **PASS** | `python -m pytest -v` passed **9/9** in 5.76 s in fresh clone `/tmp/referee_mh370_seismo_clean` (note `m2` below on bare `pytest`). |
| **EarthScope BHZ provenance** | **PASS** | Live `fdsnws/station/1/query` matched all 7 stations (`II.COCO`, `II.DGAR`, `G.AIS`, `IU.NWAO`, `IU.MBWA`, `AU.FITZ`, `II.WRAB`) to 6 sig figs (`lat, lon, fs, scale`). Fresh `2014-03-08` miniSEED downloads: 7/7 contiguous segments, `0.00%` missing (`<= 0.03 s` boundary). |
| **12 Control-Day reproduction** | **PASS** | Re-scoring all 12 real control days (`2014-01-18` .. `2014-04-05`) on M4 matched `results/pre_unblinding_swarm.json:109-253` bit-for-bit (`max_abs_diff = 0.0` on Detectors A, B, C). |
| **Detector C calibration** | **PASS** | `results/pre_unblinding_swarm.json:426-508`: `90.94%` (`0.909375`) TPR at `SNR >= 4` (full 90m `p <= 1e-3`, `thresh = 2.05744`, `FAR = 0.001`), `96.56%` (300 s), `97.6%` glitch rejection (`500` `SNR=20` spikes), `10.0 s` median `t0` error, `0.166°` median lat error. Spot-check of 600 s local-splice (`src/swarm.py:217-257`) vs exact full-day `build_day_features` (20 trials, `SNR = 4–5`) confirmed splice is slightly conservative (`C median diff = -0.028`, `B median diff = -0.217`, identical `1.00` recall). |
| **March 8 `00:00–01:30Z` null** | **PASS** | Fresh-clone `python -m src.unblind` with fresh EarthScope download reproduced `results/unblinded_2014_03_08.json` **bit-for-bit** (`EXACT JSON MATCH: True`; `diff = 0.000e+00` on A=`25.742927551269531`, B=`3.740378141403198`, C=`1.294740080833435`). Upper limit algebra verified: `SNR = 5.5` × `158.4 nm/s` (`II.DGAR`) = `871 nm/s` -> `E_acoustic = 3.18e8 J ≈ 3.2e8 J` at `D = 2000 km`. |
| **`-21.4 dB` Lloyd's-mirror proof** | **PASS** | `src/assumptions_audit.py:113-115`: `z = 5.0 m`, `lambda = 1480/4 = 370 m`, `(2*pi*z/lambda)^2 = 0.0072094` (`-21.42 dB`). Exact pressure-release dipole factor $4(kz\sin\theta)^2$ is even smaller (`<= -26.8 dB`) for shallow SOFAR grazing angles ($\theta \le 16^\circ$), so `-21.4 dB` is conservative. |
| **Fresh-clone `assumptions_audit.py`** | **FAIL (M1)** | Committed `results/assumptions_audit.json:119-169` does **NOT** reproduce on HEAD (stale from pre-v3). |

---

## 3. Required Revisions (Must Fix Before `ACCEPT`)

### M1. Stale `results/assumptions_audit.json` and Overturned Detector C Teleseismic Claim (`ASSUMPTIONS.md:40-55`)
- **Locations:**
  - `results/assumptions_audit.json:119-169`
  - `ASSUMPTIONS.md:40-43` (Assumption 3 — Teleseismic M6.0 P-wave)
  - `ASSUMPTIONS.md:51-55` (Assumption 4 — Sound-speed bias sweep)
- **Finding:** `results/assumptions_audit.json` was generated prior to the v3 detector update (`e27f56b`), as evidenced by `a_score = 48.0` (the old v1/v2 `4 × 12.0` hard cap) across all `dc` values (`results/assumptions_audit.json:122-158`). Rerunning `python -m src.assumptions_audit` on commit `181a641` produces materially different numbers:
  - **Teleseismic M6.0 P-wave (`audit_sound_speed_error_and_teleseismic`):**
    - Committed (stale): `A = 30.837` (below `34.00`), `B = 13.046` (above `6.91`), `C = 0.949` (below `2.057`).
    - Actual v3 rerun: **`A = 50.590`** (exceeds `34.00`), **`B = 23.787`** (exceeds `6.91`), **`C = 2.485`** (**EXCEEDS** `2.057`!).
    - **Impact:** The claim in `ASSUMPTIONS.md:43` that *"Detector C scored `0.95` (**REJECTED** — far below the `2.06` threshold, proving that the `E_{3-8Hz} / E_{0.5-1.5Hz}` spectral ratio + dispersive template rejects low-frequency teleseismic P-waves!)"* is **false under the actual v3 code** (switching to unbounded `log1p(z)` and top-3 mean pushed the simulated M6.0 P-wave above threshold). Because `2014-03-08` had zero `M >= 5` Indian Ocean earthquakes in the USGS catalog (`results/unblinded_2014_03_08.json:259-325`), the March 8 null result is unaffected, but `ASSUMPTIONS.md:38-44` must be corrected to state that **all three v3 detectors** trigger on the simulated M6.0 P-wave and that teleseismic rejection relies on USGS catalog vetting (as performed on `2014-03-08`).
  - **Sound-speed bias sweep (`±0.03 km/s`):**
    - Committed (stale): `B = 22.37 -> 12.04`, `C = 2.87 -> 1.68` (dropping below `2.06` at `+0.03 km/s`).
    - Actual v3 rerun: `A = 54.632` (all `dc`), `B = 24.049 -> 24.021`, `C = 4.876 -> 4.316` (remains well above `2.057` across the entire `±0.03 km/s` sweep, with `b_t0_err_s` increasing from `2.0 s` to `32.0 s`).
- **Required Fix:** Regenerate `results/assumptions_audit.json` on the frozen v3 code and update `ASSUMPTIONS.md:38-55` to reflect the exact v3 numbers and corrected Assumption 3 conclusion.

### M2. Stale v1 Control-Day Numbers Cited in `GRIEF.md:23` and `GRIEF.md:45`
- **Locations:**
  - `GRIEF.md:23`
  - `GRIEF.md:45`
- **Finding:**
  - `GRIEF.md:45` reports v1 unshifted control-day maxima (`A <= 34.25`, `B <= 3.51`, `C <= 0.91`), whereas the actual v3 `results/pre_unblinding_swarm.json:109-253` maxima across the 12 unshifted control days are **`A <= 29.10`** (`2014-03-04`), **`B <= 4.92`** (`2014-02-02`), and **`C <= 1.60`** (`2014-02-02`). All three remain well below the v3 thresholds (`34.00 / 6.91 / 2.06`), so the anti-conservatism defense holds, but the quoted numbers are stale.
  - `GRIEF.md:23` cites v1 `2014-02-23` coincidence (`B = 3.12` at `3242 s / -32.0°`, `C = 0.91` at `3238 s / -32.0°`). In v3 (`results/pre_unblinding_swarm.json:171-181`), `2014-02-23` has `B = 4.05` (`2534 s / -39.5°`) and `C = 1.33` (`2040 s / -33.5°`). The actual v3 control-day noise coincidences are `2014-02-16` (`B = 4.22, C = 1.47`, both at `5202 s / -27.5°`, `0 s` / `0.0°` diff) and `2014-03-01` (`B = 4.85` at `5108 s / -25.5°`, `C = 1.45` at `5110 s / -25.5°`, `2 s` / `0.0°` diff).
- **Required Fix:** Update `GRIEF.md:23` and `GRIEF.md:45` to cite the exact v3 numbers from `results/pre_unblinding_swarm.json`.

---

## 4. Minor Observations (Non-Blocking)

- **m1 (`src/data_fetch.py:70,96-105` vs `FREEZE.md:39`):** The protocol specifies linearly interpolating gaps `< 2.0 s`, but `decode_mseed_to_uniform()` interpolates all missing samples whenever total `missing_frac <= 0.05` without checking contiguous gap length. Across all 82 control-day miniSEED files on M4, exactly one station-day (`2014-02-02`, `AU.FITZ`, continental) had a `10.0 s` contiguous gap (`0.119%` missing) that was interpolated; zero primary T-phase stations (`COCO, DGAR, AIS, NWAO`) and zero `2014-03-08` stations had gaps `>= 2.0 s`. Disclose or guard with a unit test if touching `data_fetch.py` in future work (do not alter frozen code for this revision).
- **m2 (Dead parameters & pytest invocation):** `src/detector_a.py:22` (`sta_cap: float = 12.0`) and `src/detector_b.py:22` (`z_cap: float = 6.0`) are unused legacy parameters from v1/v2. Also, running bare `pytest` without `python -m pytest` raises `ModuleNotFoundError: No module named 'src'` due to missing `pyproject.toml`/`pytest.ini` (`pythonpath = .`).
