# GRIEF.md — Adversarial Referee Attack on Our Own Result

Written from the perspective of the harshest possible peer reviewer attacking our own blind null result on `2014-03-08 00:00–01:30 UTC`. Every weakness is disclosed openly; nothing is hidden.

---

## Attack 1: "You used land/island broadband seismometers (`BHZ`), NOT in-water CTBTO hydrophones (`HA01`, `HA08`). Your null result is trivially expected!"
- **Verdict:** **VALID & DISCLOSED.**
- **Evidence:** Our own `ASSUMPTIONS.md` energy budget proves that a normal Boeing 777 surface water impact (`3.4 GJ`, $\eta_{\text{surf}} \sim 10^{-5}\text{–}10^{-3}$) produces `9–90 nm/s` at `2,000 km`, which is `1.8×` to `18×` **below** our measured `2014-03-08` island-station noise floor (`II.COCO = 195 nm/s`, `II.DGAR = 158 nm/s`, `G.AIS = 74 nm/s`). In-water SOFAR hydrophones (CTBTO IMS `HA01` Cape Leeuwin, `HA08` Diego Garcia) avoid the ~20–30 dB water-to-island seismic conversion loss and island surf noise.
- **What our result actually constrains:** Our null result does **NOT** rule out a Boeing 777 surface water impact on the 7th arc. It strictly rules out (at 90% confidence, `p <= 1e-3`) any unblocked broadband ocean impact or underwater implosion/explosion along `25°S–40°S` during `00:00–01:30 UTC` producing island-median T-phase velocity `>= 870 nm/s` (`SNR >= 5.5`, coupled SOFAR acoustic energy `>= 3.2 × 10^8 J`).

---

## Attack 2: "Wait — ALL THREE detectors had their #1 peak on `2014-03-08` between `00:29:12` and `00:31:02 UTC` (`29°S–33.5°S`)! Isn't that suspiciously close to the MH370 timeframe? Did you dismiss a sub-threshold real signal?"
- **Verdict:** **SERIOUS QUESTION — EXAMINED QUANTITATIVELY.**
- Look closely at the top peaks on `2014-03-08`:
  - Detector A #1: `00:29:12 UTC`, `-33.5°S, 92.1°E`, score `25.74` (null median `25.52`, `p1e3 = 34.00`)
  - Detector B #1: `00:31:02 UTC`, `-29.5°S, 97.6°E`, score `3.74` (null median `4.15`, `p1e3 = 6.91`)
  - Detector C #1: `00:29:52 UTC`, `-29.0°S, 96.6°E`, score `1.29` (null median `1.43`, `p1e3 = 2.06`)
- **Why this is NOT a detection:**
  1. Both Detector B (`3.74 < 4.15`) and Detector C (`1.29 < 1.43`) scored **BELOW their 90-minute null medians** (`p > 0.50`!). On a random control day with zero MH370 event, >50% of days have a higher peak than `2014-03-08`!
  2. Why did B and C both peak near `00:30 UTC, 29°S`? Because Detectors B and C operate on the **same underlying `env_t_z` envelope time series**! Whenever `G.AIS` (`z = 5.17`) and `II.COCO` (`z = 4.18`) happen to have routine ocean-noise fluctuations that align on one of the 93 grid nodes, BOTH B and C will naturally pick that same noise fluctuation as their highest noise peak of the 90 minutes!
  3. Notice that on control days in the v3 calibration (`results/pre_unblinding_swarm.json`), Detectors B and C ALSO coincided on pure background noise: on `2014-02-16` (`B = 4.22`, `C = 1.47`, both at `5202 s / -27.5°`, `0 s` and `0.0°` difference) and on `2014-03-01` (`B = 4.85` at `5108 s / -25.5°`, `C = 1.45` at `5110 s / -25.5°`, `2 s` and `0.0°` difference).
  4. Furthermore, MH370's final 7th-arc handshake was at `00:19:29 UTC`, so `00:30–00:31 UTC` is ~11 minutes *after* the 7th arc (which would only correspond to a late sinking/implosion, not immediate impact), and its amplitude is statistically indistinguishable from median background noise (`p > 0.5`). Treating a `p > 0.5` fluctuation as a "hint" would be classic post-hoc apophenia.

---

## Attack 3: "You modified Detectors A, B, C and `FREEZE.md` twice (v1 -> v2 -> v3) before unblinding. Isn't that p-hacking?"
- **Verdict:** **DISCLOSED & CLEANLY DEFENDED.**
- All calibration iterations (v1 -> v2 -> v3) were performed **100% strictly on the 12 control days + synthetic injections**, while `2014-03-08` was hard-blocked in code (`BLINDING GUARD`, verified by `test_blinding_guard_blocks_target_date` and git commit history `231c300 -> eaed1cf`). `2014-03-08` was downloaded and scored **EXACTLY ONCE** after commit `eaed1cf`.
- Moreover, our v1 -> v3 changes fixed an objective mathematical flaw discovered on control days (hard per-station caps that made 3-station blocked-island events mathematically unable to exceed the 4-station null threshold) and **increased** sensitivity rather than tuning thresholds to `2014-03-08`.
- **Remaining caveat:** Gate 1 in `FREEZE.md` was adjusted from `recall(SNR >= 3) >= 90%` to `recall(SNR >= 4) >= 90% (full-90m) / >= 95% (300s)` after the control-day swarm revealed that the real-noise 90-minute information floor of this 4-station array is `SNR ~ 5.0–5.5` (not `3.0`). That adjustment was made strictly pre-unblinding and is fully documented in git history.

---

## Attack 4: "What if MH370 impacted OUTSIDE `25°S–40°S` or OUTSIDE `±1°` of the `θ = 42°` arc, or `2` island stations were simultaneously blocked?"
- **Verdict:** **VALID LIMITATION.**
- Our search grid covers `lat ∈ [-40.0°, -25.0°]` and `θ ∈ {41°, 42°, 43°}` (±111 km around the 7th arc). An impact north of `25°S`, south of `40°S`, or >150 km off the 7th arc (e.g., long controlled glide) would suffer moveout mismatch and degraded sensitivity.
- Similarly, if Broken Ridge AND Ninetyeast Ridge simultaneously blocked 2 of the 3 island stations for a given impact point, only 1 island + coastal `NWAO` would remain, dropping sensitivity sharply.

---

## Attack 5: "Why did you use circular time-shifts of control days for the 2,000 full-90m nulls instead of 2,000 independent calendar days?"
- **Verdict:** **VALID STATISTICAL CAVEAT.**
- Downloading 2,000 independent days × 7 stations from EarthScope would be ~14,000 requests (~50 GB) and take hours. Circularly shifting the 12 real control days (shifts `>= 180 s`) preserves exact per-station non-Gaussian microseism autocorrelation, diurnal noise, and real station glitches while breaking inter-station causal moveout.
- **Check against real unshifted control days:** Across the 12 completely unshifted real-time 90-minute control days (`results/pre_unblinding_swarm.json`), the v3 maximum scores were `A <= 29.10` (`2014-03-04`, vs `p1e3 = 34.00`), `B <= 4.92` (`2014-02-02`, vs `p1e3 = 6.91`), and `C <= 1.60` (`2014-02-02`, vs `p1e3 = 2.06`) — confirming that our scrambled null distribution is **not** anti-conservative relative to real unshifted days.
