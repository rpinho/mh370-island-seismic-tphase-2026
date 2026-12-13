# LAUNCH_FACTS.md — MH370 Indian Ocean Island Seismic & T-Phase Blind Search (2026)

> **SOCIAL EMBARGO: no X/social until Ricardo's green light**
> Do NOT post anything to X, Instagram, TikTok, or any other social media, and do NOT contact any search operator, government agency, or family member.

## Publication & Provenance
- **Repository:** https://github.com/rpinho/mh370-island-seismic-tphase-2026
- **Zenodo DOI:** https://doi.org/10.5281/zenodo.25166826 (Concept DOI: `10.5281/zenodo.25166825`; Record: https://zenodo.org/records/25166826)
- **Author:** Ricardo Pinho (ORCID: `0009-0006-2744-2599`)
- **AI-Assistance Disclosure:** Directed by Ricardo Pinho; analysis, code, and independent blind `CLEAN_ROOM` refereeing (R1 and R2) were performed by AI agents; all headline numbers were reproduced bit-for-bit from an isolated fresh clone (`9/9` pytest passed; `diff = 0.000e+00` on Detectors A, B, C for `2014-03-08` and all 12 control days; `AUDIT_EXACT_MATCH: True` on `assumptions_audit.json`). Not externally peer-reviewed.
- **Independent Blind Referee Verdict:** R2 **`VERDICT: ACCEPT`** (`9/9` pytest passed; fresh-clone bit-for-bit reproducibility verified — see `REFEREE_R1.md` and `REFEREE_R2.md`).
- **License:** CC-BY-4.0 (`LICENSE`).
- **Pre-Registration & Audited Commits:** `FREEZE.md` + pre-unblinding swarm (`ALL_PASSED=True`) committed prior to any `2014-03-08` waveform access (`eaed1cf`); R2 audited commit `eaf9fdb830cc2849431e00afb2a118e1298d08c2`.
- **Canonical Determinism SHA-256:**
  - `results/pre_unblinding_swarm.json`: `1434da1d477b8ee6e192d1c949707e87d4f85a10748724e55f8836086d52c12a`
  - `results/unblinded_2014_03_08.json`: `ede1d9167cd1328e70820bddb0afe37b21532502791e14f6fe7ce13cb60f3915`
  - `results/assumptions_audit.json`: `f701b8984d9f353f55fd759f914684cbd37df1bef713674e39c66b3cc43f4e9b`

## Verified R2 Headline Numbers

1. **Station Network & Control Calibration:**
   - **`7` live EarthScope FDSNWS BHZ stations:** `II.COCO`, `II.DGAR`, `G.AIS`, `IU.NWAO` (4-station primary T-phase array) + `IU.MBWA`, `AU.FITZ`, `II.WRAB` (continental array).
   - **`12` real control days** (`2014-01-18` .. `2014-04-05`, `00:00–02:20 UTC`, excluding `2014-03-08`) and **`6,580` pre-unblinding control trials** (`2,000` full-90m nulls + `2,000` 300s nulls + `2,080` raw-waveform synthetic injections + `500` single-station `SNR=20` glitch controls).
2. **Winner Detector C (Matched-Filter Spectral Template):**
   - **`90.94%`** full-90m TPR and **`96.56%`** 300s TPR at `SNR >= 4` (`p <= 1e-3`, `thresh = 2.0574`).
   - **`97.6%`** single-station `SNR = 20` glitch rejection.
   - **`10.0 s`** median origin-time error and **`0.17°`** (`0.166°`) median latitude error at `SNR >= 4`.
   - Detector A (Kurtosis + STA/LTA) eliminated for `0.0%` full-90m recall on real island noise despite `100%` glitch rejection.
3. **Single Unblinding of `2014-03-08 00:00–01:30 UTC` (`7/7` stations valid, `0.00%` missing):**
   - **Detector C (Winner):** **`C = 1.2947`** vs `2.0574` threshold (null median `1.4347`) → **NO DETECTION (`p > 0.5`)**.
   - **Detector B (Runner-Up):** **`B = 3.7404`** vs `6.9056` threshold (null median `4.1451`) → **NO DETECTION (`p > 0.5`)**.
   - **Detector A (Eliminated):** `A = 25.7429` vs `33.9969` threshold → **NO DETECTION**.
   - **Body-wave P-phase check (Australian 4-station array, `0.5–5 Hz`):** max `2.2671` → **NO DETECTION**.
4. **Calibrated Upper Limit & Analytical Lloyd's-Mirror Proof:**
   - Rules out unblocked ocean impacts or underwater implosions along `25°S–40°S` with coupled SOFAR acoustic energy **`E_acoustic >= 3.2 × 10^8 J`** (`SNR >= 5.5`, `~870 nm/s` island median velocity, 90% confidence at `p <= 1e-3`).
   - Analytical **`-21.4 dB`** Lloyd's-mirror surface-splash cancellation proof (`(2πz/λ)² = 0.00721` at `z = 5 m, f = 4 Hz`) shows a normal B777 surface impact (`9–90 nm/s` at `2,000 km`) is **`10–100×` below** the measured `2014-03-08` island seismic noise floor (`74–195 nm/s`).
5. **Honest Caveats (`ASSUMPTIONS.md`, `GRIEF.md`, `REFEREE_R2.md`):**
   - **Teleseismic M6.0 P-wave USGS-vetting caveat:** All three frozen v3 detectors (`A = 50.590`, `B = 23.787`, `C = 2.485 > 2.057`) trigger on a simulated teleseismic `M ~ 6.0` P-wave; external USGS catalog vetting is required (verified on `2014-03-08`: zero `M >= 5` Indian Ocean earthquakes).
   - **Island BHZ vs. in-water CTBTO hydrophones:** Island seismometers have ~20–30 dB water-to-ground coupling loss and surf noise; null result does NOT exclude a normal B777 surface water impact.
   - **Simultaneous 2+ island blockage & grid bounds:** Top-3 stacking mitigates 1 blocked island (Broken Ridge / Ninetyeast Ridge), but 2+ simultaneously blocked islands or impacts outside `25°S–40°S` / `±1°` of the 7th arc remain blind spots.
