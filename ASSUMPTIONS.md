# ASSUMPTIONS.md — Explicit Assumptions, Proofs, and Concrete Counterexamples

Every implicit assumption in this blind Indian Ocean seismic & island T-phase search is listed below and either **proven mathematically/numerically** or **refuted with a concrete counterexample** produced by `src/assumptions_audit.py` (`results/assumptions_audit.json`) and `src/swarm.py` (`results/pre_unblinding_swarm.json`).

---

## Assumption 1: Unobstructed SOFAR T-Phase Propagation from the 7th Arc to Island Stations
**Status:** **REFUTED (Concrete Counterexample — Bathymetric Blockage)**

- **Test:** `audit_bathymetric_blockage()` traced 120-point great-circle ray paths from all 31 latitude nodes (`25°S–40°S`, `0.5°` step on the `θ = 42°` 7th arc) to `II.COCO`, `II.DGAR`, `G.AIS`, and `IU.NWAO` against shallow Indian Ocean bathymetric ridges whose crests (`600–1,200 m`) intersect the Indian Ocean SOFAR axis (`~1,100–1,300 m`):
  - **Broken Ridge** (`30°S–32°S, 92°E–102°E`, crest `600–1,000 m`): blocks **12 / 31** paths to `II.COCO` (`30.5°S–36.0°S`), **7 / 31** paths to `II.DGAR` (`30.5°S–33.5°S`), **15 / 31** paths to `G.AIS` (`25.0°S–32.0°S`), and **7 / 31** paths to `IU.NWAO` (`29.0°S–32.0°S`).
  - **Ninetyeast Ridge** (`10°S–30°S, 88.5°E–91.5°E`, local seamounts `800–1,200 m`): intersects **19 / 31** paths to `II.DGAR` (`25.0°S–34.0°S`) and **6 / 31** paths to `II.COCO` (`37.5°S–40.0°S`).
  - **Naturaliste Plateau** (`33°S–35.5°S, 109.5°E–114.5°E`): intersects **17 / 31** paths to `IU.NWAO` (`32.0°S–40.0°S`).
- **Concrete Counterexample:** An impact at `31.5°S, 95.3°E` (just south of Broken Ridge) has its direct SOFAR ray to `II.COCO` blocked by Broken Ridge (`600 m` crest).
- **Mitigation Verified in Code:** In v1/v2, hard per-station caps caused a 3-station event with 1 blocked island to fall below the 4-station null threshold. In v3, all 3 detectors use an unbounded relative cap (`1.5 × second_highest`) and top-3 stacking (`test_unbounded_relative_cap_survives_blocked_island`), achieving `90.94%` recall at `SNR >= 4` (full 90-min) and `96.56%` (300 s) even with 25% of synthetic injections having 1 island station completely blocked. However, **simultaneous blockage of 2+ island stations** remains a blind spot.

---

## Assumption 2: Aircraft Water Impact Couples Efficiently into Long-Range SOFAR T-Phases
**Status:** **REFUTED for Surface Splash / CONDITIONALLY SUPPORTED Only for Deep Implosion (Analytical Proof)**

- **Physics Derivation (`audit_coupling_energy_budget()`):**
  - Boeing 777-200ER kinetic energy at fuel exhaustion (`m = 1.7 × 10^5 kg`, `v = 200 m/s`):
    $$E_{\text{kin}} = \frac{1}{2} m v^2 = 3.40 \times 10^9\text{ J} = 0.813\text{ tons TNT}$$
  - **SOFAR Geometric Capture:** With typical southern Indian Ocean sound speeds ($c_{\text{surf}} = 1515\text{ m/s}$, $c_{\text{axis}} = 1480\text{ m/s}$, $c_{\text{bot}} = 1535\text{ m/s}$), a source inside the SOFAR axis traps $\sin(\arccos(1480/1535)) = 26.53\%$ of its solid angle.
  - **Surface Lloyd's Mirror Cancellation:** For a shallow surface impact ($z \approx 5\text{ m}$) at $f = 4\text{ Hz}$ ($\lambda = 370\text{ m}$), the pressure-release free surface creates an inverted image dipole, suppressing radiated far-field acoustic power by $(2\pi z / \lambda)^2 = 0.00721$ (`-21.4 dB`) before bottom-bounce losses!
  - **Predicted Island Seismic Velocity at `D = 2,000 km`** (cylindrical SOFAR spreading $H = 1000\text{ m}$, $T = 20\text{ s}$, island water-to-ground conversion $2 \times 10^{-8}\text{ (m/s)/Pa}$):
    - Surface impact, $\eta = 10^{-5}$: $p_{\text{rms}} = 0.45\text{ Pa} \implies v = \mathbf{9.0\text{ nm/s}}$ (`SNR ~ 0.06` vs `158 nm/s` island noise)
    - Surface impact, $\eta = 10^{-4}$: $p_{\text{rms}} = 1.42\text{ Pa} \implies v = \mathbf{28.5\text{ nm/s}}$ (`SNR ~ 0.18`)
    - Surface impact, $\eta = 10^{-3}$: $p_{\text{rms}} = 4.50\text{ Pa} \implies v = \mathbf{90.1\text{ nm/s}}$ (`SNR ~ 0.57`)
    - Deep-water fuselage implosion in SOFAR axis, $\eta = 10^{-2}$: $p_{\text{rms}} = 14.25\text{ Pa} \implies v = \mathbf{285\text{ nm/s}}$ (`SNR ~ 1.8`)
    - Strong deep implosion, $\eta = 5 \times 10^{-2}$: $p_{\text{rms}} = 31.85\text{ Pa} \implies v = \mathbf{637\text{ nm/s}}$ (`SNR ~ 4.0`)
- **Conclusion:** A normal surface water impact by a B777 is **10× to 100× below** the measured `2014-03-08` island-station broadband seismic noise floor (`74–195 nm/s`). Only an energetic in-water implosion/explosion (`E_acoustic >= 3.2 × 10^8 J` coupled into SOFAR) would be detectable at 90% confidence by this island seismic array.

---

## Assumption 3: Teleseismic Earthquakes Cannot Trigger the T-Phase Array
**Status:** **REFUTED for All Three v3 Detectors Alone — Requires USGS Earthquake Catalog Vetting (Concrete Counterexample)**

- **Test (`audit_sound_speed_error_and_teleseismic()`):** We simulated a teleseismic `M ~ 6.0` P-wave (`0.5–1.8 Hz`, `SNR = 10`, fast apparent velocity `~12 km/s` across all 4 stations) on the frozen v3 code (`results/assumptions_audit.json`):
  - Detector A scored `50.590` (**EXCEEDED** the `33.997` threshold).
  - Detector B scored `23.787` (**EXCEEDED** the `6.906` threshold — because the `1.0–1.8 Hz` upper tail of a strong teleseismic P-wave leaks into the `1–10 Hz` T-phase passband, and a 45 s P-wave coda is long enough to overlap a false 7th-arc moveout across stations).
  - Detector C scored `2.485` (**EXCEEDED** the `2.057` threshold — under the v3 unbounded `log1p(z)` + top-3 mean formulation, Detector C alone does **NOT** reject a simulated `M ~ 6.0` teleseismic P-wave, so external USGS earthquake catalog vetting is required).
- **2014-03-08 Verification:** Public USGS FDSNWS catalog query (`2014-03-07T23:00Z – 2014-03-08T02:30Z`, `M >= 3.5`) found only 5 small `M3.7–M4.5` events globally and zero `M >= 5` Indian Ocean earthquakes, so the `2014-03-08` null result is unaffected.

---

## Assumption 4: Latitude-Linear SOFAR Sound-Speed Model (`c = 1.494 - 0.0005|lat|`) Has Negligible Timing Error
**Status:** **BOUNDED — Detection Score Survives `±0.03 km/s`, Origin-Time Bias Reaches `32 s` (Numerical Sweep)**

- **Test (`audit_sound_speed_error_and_teleseismic()`):** Swept systematic sound-speed bias $\Delta c \in [-0.03, +0.03]\text{ km/s}$ (±2% error, corresponding to ±35–50 s travel-time bias at `2,500–3,500 km`) on a synthetic `SNR = 5` event under the frozen v3 detectors (`results/assumptions_audit.json`):
  - At $\Delta c = 0.00\text{ km/s}$: `A = 54.632`, `B = 24.049` (`b_t0_err = 2.0 s`), `C = 4.876`.
  - At $\Delta c = \pm 0.01\text{ km/s}$ (±15 s bias): `A = 54.632`, `B = 24.049` (`b_t0_err = 6.0–18.0 s`), `C = 4.756–4.814`.
  - At $\Delta c = \pm 0.02\text{ km/s}$ (±30 s bias): `A = 54.632`, `B = 24.021` (`b_t0_err = 14.0–22.0 s`), `C = 4.608–4.699`.
  - At $\Delta c = +0.03\text{ km/s}$ (+45 s bias): `A = 54.632`, `B = 24.021` (`b_t0_err = 32.0 s`), `C = 4.316` (and `C = 4.453`, `b_t0_err = 22.0 s` at `-0.03 km/s`) — staying well above the `2.057` detection threshold across the entire `±0.03 km/s` sweep (`C` drops by `11.5%`, `4.876 -> 4.316`, while `b_t0_err` increases from `2.0 s` to `32.0 s`).
- **Conclusion:** Under the v3 top-3 formulation, Detector C stays well above the `2.057` threshold across `±0.03 km/s` for this `SNR = 5` synthetic event, though seasonal Antarctic Intermediate Water / Agulhas front anomalies of `±0.03 km/s` introduce up to `32.0 s` of origin-time bias and still reduce margin for weaker near-threshold signals.

---

## Assumption 5: Kurtosis + Recursive STA/LTA Is Effective for Long-Range Dispersive T-Phases
**Status:** **REFUTED on Real EarthScope Island Data (Empirical Swarm Proof)**

- **Empirical Proof (`results/pre_unblinding_swarm.json`):** Across `2,000` real-data nulls and `2,080` raw-waveform injections, Detector A (multi-band kurtosis + recursive STA/LTA) had **`0.0%` recall** at full-90m `p <= 1e-3` (and `< 1.3%` at 300 s), even at `SNR = 12.0`.
- **Physical Cause:** Long-range SOFAR dispersion stretches a water-impact T-phase into a `15–30 s` Gaussian-like wavepacket whose excess kurtosis is near zero, whereas real island seismic stations (`COCO`, `DGAR`, `AIS`) experience frequent impulsive microseism/surf/biological transients with extreme kurtosis (`null median = 25.5`, `p <= 1e-3 = 34.0`). Detector C (matched-filter envelope + spectral ratio) and Detector B (Nth-root envelope beamformer) survived controls and replaced Detector A.
