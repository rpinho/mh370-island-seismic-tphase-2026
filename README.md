# Blind Multi-Station Indian Ocean Island Seismic & T-Phase Search for MH370 (2014-03-08)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25166826.svg)](https://doi.org/10.5281/zenodo.25166826)

> **SOCIAL EMBARGO: no X/social until Ricardo's green light**
> Do NOT post anything to X, Instagram, TikTok, or any other social media, and do NOT contact any search operator, government agency, or family member.

**Author:** Ricardo Pinho (ORCID: [0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599))
**License:** [CC-BY-4.0](LICENSE)
**Audit Status:** Independent Blind `CLEAN_ROOM` Referee R2 **`VERDICT: ACCEPT`** (audited commit `eaf9fdb830cc2849431e00afb2a118e1298d08c2`; see [REFEREE_R1.md](REFEREE_R1.md) and [REFEREE_R2.md](REFEREE_R2.md))

---

## Summary of Verified Results

We performed a strictly pre-registered, blinded multi-station Indian Ocean broadband seismic (`BHZ`) and island T-phase search over the `2014-03-08 00:00–01:30 UTC` MH370 end-of-flight window along the 7th arc (`25°S–40°S`, `θ ∈ {41°, 42°, 43°}`), calibrated exclusively on real control-day background waveforms before touching target-day data.

### Headline Numbers (R2 Verified)
- **Live EarthScope FDSNWS Network (`7` BHZ stations):** 3 Indian Ocean island T-phase stations (`II.COCO`, `II.DGAR`, `G.AIS`) + 1 coastal Western Australia station (`IU.NWAO`) + 3 continental Australian stations (`IU.MBWA`, `AU.FITZ`, `II.WRAB`), downloaded fresh from `service.earthscope.org`.
- **Pre-Unblinding Control Calibration (`12` real control days, `6,580` total control trials):**
  - `12` independent control days (`2014-01-18` to `2014-04-05`, `00:00–02:20 UTC`, excluding `2014-03-08`)
  - `2,000` full-90-minute background nulls + `2,000` 300-second background nulls + `2,080` raw-waveform synthetic T-phase injections (including 25% 1-island bathymetric blockage and `±8 s` dispersion jitter) + `500` single-station `SNR = 20` glitch controls
- **Winner — Detector C (Matched-Filter Water-Impact Spectral Template):**
  - **`90.94%`** full-90m TPR (`p <= 1e-3`, `thresh = 2.0574`) and **`96.56%`** 300s TPR at `SNR >= 4`
  - **`97.6%`** single-station `SNR = 20` glitch rejection
  - **`10.0 s`** median origin-time error and **`0.17°`** (`0.166°`) median latitude error at `SNR >= 4`
  - Detector B (Runner-Up, Nth-Root Envelope Beamformer) also passed; Detector A (Kurtosis + Recursive STA/LTA) was eliminated on real island noise (`0.0%` full-90m recall despite `100%` glitch rejection).
- **Single Unblinding of `2014-03-08 00:00–01:30 UTC` (`7/7` stations valid, `0.00%` missing):**
  - **Detector C (Winner):** `C = 1.2947` vs `2.0574` `p <= 1e-3` threshold (null median `1.4347`) → **NO DETECTION (`p > 0.5`)**
  - **Detector B (Runner-Up):** `B = 3.7404` vs `6.9056` threshold (null median `4.1451`) → **NO DETECTION (`p > 0.5`)**
  - **Detector A (Eliminated):** `A = 25.7429` vs `33.9969` threshold (null median `25.5182`) → **NO DETECTION**
  - **Body-wave P-phase check (Australian 4-station array, `0.5–5 Hz`):** max `2.2671` → **NO DETECTION**
- **Calibrated Upper Limit (90% confidence, `p <= 1e-3`):**
  - Rules out unblocked ocean impacts or underwater implosions/explosions along `25°S–40°S` during `00:00–01:30 UTC` with coupled SOFAR acoustic energy **`E_acoustic >= 3.2 × 10^8 J`** (`SNR >= 5.5`, `~870 nm/s` island median velocity).
- **Analytical `-21.4 dB` Lloyd's-Mirror Surface-Splash Cancellation Proof:**
  - For a shallow aircraft water impact (`z = 5 m`, `f = 4 Hz`, `λ = 370 m`), the pressure-release free-surface dipole suppresses far-field SOFAR radiation by `(2πz/λ)² = 0.00721` (**`-21.4 dB`**) before bottom-bounce losses.
  - A normal Boeing 777 surface impact (`E_kin = 3.4 GJ`, `η ~ 10⁻⁵–10⁻³`) yields `9–90 nm/s` at `2,000 km`, which is **`10–100×` below** the measured `2014-03-08` island seismic noise floor (`II.COCO = 195.4 nm/s`, `II.DGAR = 158.4 nm/s`, `G.AIS = 74.0 nm/s`, `IU.NWAO = 15.1 nm/s`). Our null result therefore does **not** rule out a normal B777 surface impact on the 7th arc.

---

## Honest Qualifications & Caveats

- **Teleseismic M6.0 P-Wave Caveat (`ASSUMPTIONS.md`, `REFEREE_R2.md`):** Under the frozen v3 unbounded `log1p(z)` + top-3 formulation, all three detectors (`A = 50.590`, `B = 23.787`, `C = 2.485 > 2.057`) trigger on a simulated teleseismic `M ~ 6.0` P-wave. External USGS earthquake catalog vetting is therefore required alongside the array detectors. On `2014-03-08` (`2014-03-07T23:00Z – 2014-03-08T02:30Z`), the public USGS FDSNWS catalog shows zero `M >= 5` Indian Ocean earthquakes, so the March 8 null result is unaffected.
- **Land/Island Seismometers vs. In-Water Hydrophones (`GRIEF.md`):** Island broadband `BHZ` seismometers suffer ~20–30 dB water-to-ground coupling loss and island surf noise relative to in-water CTBTO IMS SOFAR hydrophones (`HA01`, `HA08`).
- **Bathymetric Blockage & Spatial Coverage:** Top-3 stacking mitigates blockage of 1 island station (Broken Ridge / Ninetyeast Ridge), but simultaneous blockage of 2+ island stations or an impact outside `25°S–40°S` / `±1°` of the 7th arc remains a blind spot.

---

## Repository Structure

- `FREEZE.md` — Pre-unblinding protocol, station metadata, passbands, detectors, and pass gates.
- `ASSUMPTIONS.md` — Explicit assumptions, analytical Lloyd's-mirror proof, bathymetric ray-tracing audit, sound-speed sweep, and teleseismic M6.0 counterexample.
- `GRIEF.md` — Adversarial self-critique of the null result and sub-threshold peak inspection.
- `STATUS.md` — Run checklist and key numbers summary.
- `REFEREE_R1.md` & `REFEREE_R2.md` — Independent blind `CLEAN_ROOM` referee reports (R1 `MINOR REVISION` → R2 `VERDICT: ACCEPT`).
- `LAUNCH_FACTS.md` — Verified R2 headline facts and provenance checksums.
- `src/` — Data fetching with blinding guard, preprocessing, Detectors A/B/C, synthetic waveform generator, pre-unblinding swarm, single-unblinding runner, and assumptions audit.
- `tests/test_pipeline.py` — Permanent `pytest` regression suite (`9/9` passing).
- `results/` — Compact JSON outputs (`pre_unblinding_swarm.json`, `unblinded_2014_03_08.json`, `assumptions_audit.json`). Raw miniSEED waveforms (>5 MB) are excluded and fetched live on demand from EarthScope FDSNWS.

---

## Reproduction

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

# 1. Run the permanent regression test suite (offline, 9/9 tests)
python -m pytest -v

# 2. Reproduce the assumptions & physics audit (offline)
python -m src.assumptions_audit

# 3. Reproduce the 2014-03-08 unblinding from live EarthScope FDSNWS waveforms
python -m src.unblind
```

---

## Citation

If you use this code, data provenance, or analysis, please cite:

> Pinho, R. (2026). *Pre-Registered Blind Multi-Station Indian Ocean Island Seismic and T-Phase Search for MH370 (2014-03-08)* (Version 1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25166826 (Concept DOI: https://doi.org/10.5281/zenodo.25166825)

---

## AI-Assistance Disclosure

Directed by Ricardo Pinho; analysis, code, and independent blind `CLEAN_ROOM` refereeing (R1 and R2) were performed by AI agents; all headline numbers were reproduced bit-for-bit from an isolated fresh clone (`9/9` pytest passed; exact JSON match on `unblinded_2014_03_08.json`, 12 control days, and `assumptions_audit.json`). AI systems are not listed as authors. Not externally peer-reviewed.
