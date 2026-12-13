# FREEZE.md — Pre-Unblinding Experimental Protocol

**Status:** FROZEN BEFORE DOWNLOADING OR SCORING 2014-03-08 WAVEFORMS
**Workspace:** `mh370-island-seismic-tphase-2026` (blind clean-room release)
**Method:** Strictly blind, clean-room multi-station Indian Ocean seismic & island T-phase search under `SWARM_IT_RULES.md`.

---

## 1. Frozen Station Network (EarthScope / IRIS FDSNWS)

All waveforms are fetched fresh from `https://service.earthscope.org/fdsnws/dataselect/1/query` with station metadata from `https://service.earthscope.org/fdsnws/station/1/query`.

| Network | Station | Loc | Chan | Lat (°) | Lon (°) | Fs (Hz) | Scale (counts/(m/s)) | Role |
|---|---|---|---|---:|---:|---:|---:|---|
| II | COCO | 10 | BHZ | -12.1901 | 96.8349 | 40.0 | 2.01054e9 | Island T-phase (Cocos/Keeling) |
| II | DGAR | 10 | BHZ | -7.4121 | 72.4525 | 40.0 | 2.48788e9 | Island T-phase (Diego Garcia) |
| G | AIS | 00 | BHZ | -37.7964 | 77.5692 | 20.0 | 2.51661e9 | Island T-phase (Amsterdam Island) |
| IU | NWAO | 10 | BHZ | -32.9277 | 117.2390 | 40.0 | 2.44780e9 | Coastal/Continental (Narrogin, WA) |
| IU | MBWA | 10 | BHZ | -21.1590 | 119.7313 | 40.0 | 3.36150e10 | Continental (Marble Bar, WA) |
| AU | FITZ | -- | BHZ | -18.0982 | 125.6403 | 40.0 | 1.00973e10 | Continental (Fitzroy Crossing, WA) |
| II | WRAB | 10 | BHZ | -19.9335 | 134.3594 | 40.0 | 2.07745e9 | Continental (Warramunga, NT) |

---

## 2. Frozen Time Windows & Control Days

- **Target date:** `2014-03-08`
- **Target origin-time scan window:** `00:00:00` – `01:30:00` UTC (`5,400 s`), scanned at `2.0 s` step (`2,701` origin times).
- **Waveform download window per day:** `00:00:00` – `02:20:00` UTC (`8,400 s`), ensuring full coverage of T-phase travel times (up to ~48 min = 2,880 s) for all origin times up to `01:30:00` UTC without edge truncation.
- **Control days (12 independent days, same 00:00–02:20 UTC window, excluding 2014-03-08):**
  `2014-01-18`, `2014-01-25`, `2014-02-02`, `2014-02-09`, `2014-02-16`, `2014-02-23`,
  `2014-03-01`, `2014-03-04`, `2014-03-15`, `2014-03-22`, `2014-03-29`, `2014-04-05`.

---

## 3. Frozen Passbands & Preprocessing

1. Convert counts to velocity (m/s) via station sensitivity scale; demean, linear detrend, 1% cosine taper.
2. Gap/quality check: linearly interpolate gaps `< 2.0 s`; flag and mask any station on a given day with `> 5%` missing samples or flatline (`std == 0`).
3. Zero-phase 4th-order Butterworth SOS bandpass filters:
   - **T-phase primary band:** `1.0 – 10.0 Hz` on 40 Hz stations; `1.0 – 8.5 Hz` on 20 Hz station (`G.AIS`, Nyquist 10 Hz).
   - **T-phase sub-bands (Detector A & C):** `[1.0–3.0 Hz, 3.0–6.0 Hz, 6.0–9.0 Hz]` (`6.0–8.5 Hz` on `G.AIS`).
   - **Body-wave band:** `0.5 – 5.0 Hz` on all 7 stations.
4. Envelope extraction for multi-station stacking: analytic Hilbert envelope resampled to uniform `2.0 Hz` (`dt = 0.5 s`), smoothed with a `6.0 s` Gaussian kernel, log-compressed (`log10(env + eps)`), and robustly standardized per station/day via median & MAD (`z = (x - median) / (1.4826 * MAD)`).

---

## 4. Frozen 7th-Arc Search Grid & Propagation Model

- **7th-Arc geometry:** Sub-satellite point `(-1.65°, 64.50°)`; great-circle arc radius `θ ∈ {41.0°, 42.0°, 43.0°}` (±111 km across the 7th arc); latitude `lat ∈ [-40.0°, -25.0°]` in `0.5°` steps (`31 × 3 = 93` grid nodes, eastern branch `lon > 64.5°`).
- **T-phase group speed model (Indian Ocean SOFAR channel):**
  $$c_{\text{SOFAR}}(\bar{\phi}) = 1.494 - 0.00050 \cdot |\bar{\phi}| \quad [\text{km/s}]$$
  where $\bar{\phi} = (\phi_{\text{src}} + \phi_{\text{sta}})/2$ is the path-midpoint latitude.
  Travel time $\tau_i(x) = D_{\text{gc}}(x, x_i) / c_{\text{SOFAR}}(\bar{\phi}_i)$.
- **Body-wave P-phase model (secondary check on continental stations):**
  IASP91-approximated shallow-source P-wave travel-time curve for $\Delta \in [5^\circ, 65^\circ]$.
- **Primary T-phase stacking subset:** Island + coastal stations `[II.COCO, II.DGAR, G.AIS, IU.NWAO]` (4-station primary T-phase array), plus full 7-station array `[COCO, DGAR, AIS, NWAO, MBWA, FITZ, WRAB]` evaluated in parallel.

---

## 5. Three Genuinely Independent Detectors

1. **Detector A — Multi-Band Kurtosis + Recursive STA/LTA Coincidence Trigger (`src/detector_a.py`):**
   - Per station and T-phase sub-band (`1–3`, `3–6`, `6–9` Hz) plus body-wave (`0.5–5` Hz): recursive STA/LTA (`STA = 5 s`, `LTA = 60 s`) and rolling excess kurtosis (`W = 15 s`).
   - Per-station transient score $S_i(t) = \max_b \big[ z(\text{STA/LTA}_{i,b}(t)) + 0.5 \cdot \text{clip}(z(\kappa_{i,b}(t)), 0, 10) \big]$.
   - Network score at `(x, t0)`: max within `±15 s` of predicted arrival $\tau_i(x)$ per station; applies unbounded relative cap $\tilde{S}_i = \min(S_i, 1.5 \cdot S_{(2)})$ to crush single-station glitches without ceiling-capping 2–3 station events, and sums the top-3 stations gated by `>= 2` stations with $S_i > 3.0$.

2. **Detector B — Coherent Multi-Station T-Phase Envelope Shift-and-Stack Beamformer (`src/detector_b.py`):**
   - Shift-and-stack of MAD-standardized log-envelopes (`±6 s` SOFAR dispersion tolerance) along $\tau_i(x)$ over all 93 7th-arc nodes and 2,701 origin times.
   - Applies unbounded relative cap $\tilde{z}_i = \min(z_i, 1.5 \cdot \max(z_{(2)}, 0))$ and evaluates the Nth-root (`n = 2`) signed stack over the top-3 stations (resilient to 1 bathymetrically blocked island), gated by $z_{(2)} \ge 2.0$.

3. **Detector C — Matched-Filter Water-Impact Spectral Template Detector (`src/detector_c.py`):**
   - Range-dependent water-impact T-phase envelope template: `3 s` rise + exponential dispersive coda $T_{\text{coda}}(D) = 8 + 0.004 \cdot D_{\text{km}}$ s, normalized zero-mean unit-norm cross-correlation (NCC, `±3 s` tolerance).
   - Spectral discriminant weight: high-to-low band energy ratio $R_i(t) = \text{clip}(z(\log(E_{3-8\text{Hz}}/E_{0.5-1.5\text{Hz}})), -2, 4)$.
   - Per-station score $c_i = \max(0, \text{NCC}_i) \cdot (1 + 0.15 \max(0, R_i)) \cdot \ln(1 + \max(0, z_i))$, relative-capped at $\tilde{c}_i = \min(c_i, 1.5 \cdot c_{(2)})$, averaged over top-3 stations, gated by `>= 2` stations with $\text{NCC}_i \ge 0.35$ and $z_i \ge 2.0$.

---

## 6. Frozen Pre-Unblinding Pass Gates

Before downloading or scoring `2014-03-08`:
1. **Null Swarm (`>= 2,000` trials):** Run `>= 2,000` randomized background null trials across the 12 control days (including real-time unshifted control windows and station-time-scrambled nulls). Set each detector's detection threshold $\theta_{\text{det}}$ at the empirical `99.9%` quantile ($p \le 10^{-3}$, i.e., `<= 2 / 2,000` false alarms).
2. **Synthetic Injection Swarm (`>= 2,000` trials):** Plant `>= 2,000` synthetic ocean-impact T-phase waveforms directly onto real control-day background traces (varying latitude `25°S–40°S`, arc offset `±1°`, network-median SNR `0.5–12.0`, travel-time jitter `±8 s`, and 0 or 1 bathymetrically blocked station).
   - **Pass Gate 1 (Recall — calibrated on 12 real EarthScope control days with 25% blocked-island & ±8 s dispersion jitter):** At least one detector must achieve `>= 90%` recall for `SNR >= 4.0` at the strict full-90-minute `p <= 1e-3` threshold (and `>= 95%` recall for `SNR >= 4.0` on matched 300 s windows at `p <= 1e-3`).
   - **Pass Gate 2 (Localization):** At `SNR >= 4.0`, winning detector median origin-time error `<= 15 s` and median latitude error `<= 2.0°`.
   - **Pass Gate 3 (Glitch Rejection):** `>= 97%` rejection of `500` planted single-station `SNR = 20` spikes by the winning detector (and `>= 99%` by at least one detector in the swarm).
3. **Unblinding Criterion:** Only after all 3 pass gates pass and `pytest` passes, download `2014-03-08` and score it ONCE with the frozen detectors and thresholds. Any candidate exceeding $\theta_{\text{det}}$ (`p <= 1e-3`) is cross-checked against the USGS earthquake catalog, body-wave arrivals, and spectral discriminants; if no unattributed event exceeds $\theta_{\text{det}}$, report calibrated upper limits on detectable SNR / acoustic source energy along the 7th arc.
