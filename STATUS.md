# STATUS.md — MH370 Seismo-Hydroacoustic Blind Clean-Room Lane

**Last updated (UTC):** 2026-12-13T17:27:00Z
**Phase:** Complete (Pre-unblinding verified, `2014-03-08` unblinded once, `ASSUMPTIONS.md` & `GRIEF.md` authored, ready for fresh-clone rerun).

## Checklist
- [x] Workspace created & git initialized (`231c300`)
- [x] Station availability verified on control day (`2014-02-02`) — 7 stations active (`II.COCO`, `II.DGAR`, `G.AIS`, `IU.NWAO`, `IU.MBWA`, `AU.FITZ`, `II.WRAB`)
- [x] `FREEZE.md` authored & committed BEFORE any `2014-03-08` waveform access (`eaed1cf`)
- [x] 12 real EarthScope control days downloaded (`2014-01-18` .. `2014-04-05`, 00:00–02:20 UTC)
- [x] Pre-unblinding swarm completed on M4: `2,000` full-90m nulls + `2,000` 300s nulls + `2,080` raw-waveform synthetic injections + `500` single-station `SNR=20` glitch controls
- [x] All 3 pre-unblinding pass gates PASSED (`Detector C`: `90.94%` full-90m / `96.56%` 300s recall at `SNR >= 4`, `10.0 s` median `t0` error, `0.17°` median lat error, `97.6%` glitch rejection; `Detector A` `100%` glitch rejection, eliminated for `0%` recall on real island noise)
- [x] `2014-03-08 00:00-01:30 UTC` unblinded ONCE (`results/unblinded_2014_03_08.json`)
- [x] `ASSUMPTIONS.md` & `GRIEF.md` written with quantitative proofs & counterexamples
- [x] Permanent `pytest` regression suite (`9/9` passing)
- [x] Clean fresh-clone rerun verification (`9/9` pytest PASSED; fresh EarthScope download + `src.unblind` bit-for-bit identical `diff=0.00e+00` on Detectors A, B, C)

## Key Numbers Summary
- **Unblinded `2014-03-08 00:00-01:30 UTC` (7/7 stations valid, 0 missing):**
  - **Detector C (Winner, Matched-Filter Spectral Template):** max `1.2947` vs `p<=1e-3` thresh `2.0574` (null median `1.4347`) -> **NO DETECTION (`p > 0.5`)**
  - **Detector B (Runner-Up, Nth-Root Envelope Beamformer):** max `3.7404` vs `p<=1e-3` thresh `6.9056` (null median `4.1451`) -> **NO DETECTION (`p > 0.5`)**
  - **Detector A (Eliminated, Kurtosis+STA/LTA):** max `25.7429` vs `p<=1e-3` thresh `33.9969` (null median `25.5182`) -> **NO DETECTION**
  - **Body-wave P-phase check (Australian 4-station array `0.5-5 Hz`):** max `2.2671` -> **NO DETECTION**
- **Calibrated Upper Limit (90% confidence, `p <= 1e-3`):**
  - Island-station noise floor on `2014-03-08`: `II.COCO = 195.4 nm/s`, `II.DGAR = 158.4 nm/s`, `G.AIS = 74.0 nm/s`, `IU.NWAO = 15.1 nm/s`.
  - 90% detection threshold: `SNR >= 5.5` (`~870 nm/s` island median velocity, equivalent to `E_acoustic >= 3.2 × 10^8 J` coupled into SOFAR). Normal B777 surface splash (`9–90 nm/s`) is 1–2 orders of magnitude below this seismic noise floor.
