# REFEREE_R2.md — Blind Clean-Room Referee Verification (Round 2)

**Target Repository:** `rpinho/mh370-island-seismic-tphase-2026` (pre-release clean-room audit)
**Classification:** `SOCIAL EMBARGO` (MH370 private)
**Reviewed Commit:** `eaf9fdb830cc2849431e00afb2a118e1298d08c2` (diff vs R1 commit `181a6417a448aab6c10336225a0d853ab9250e22`)
**Compute Host:** Apple Silicon isolated referee environment (fresh clone, clean Python venv)
**Verdict:** **`VERDICT: ACCEPT`**

---

## 1. Scope & Integrity Check (`181a641..eaf9fdb`)

`git diff --stat 181a641..eaf9fdb` confirms **only 3 files** were modified:
- `ASSUMPTIONS.md` (`27` lines changed)
- `GRIEF.md` (`4` lines changed)
- `results/assumptions_audit.json` (`60` lines changed)

**Zero changes** to `src/`, `tests/`, `FREEZE.md`, `results/pre_unblinding_swarm.json`, or `results/unblinded_2014_03_08.json`. Pre-registration and single-unblinding integrity remain intact.

---

## 2. Verification of R1 Fixes

| R1 Item | Status | Verification Evidence |
|---|---|---|
| **M1 (`results/assumptions_audit.json`, `ASSUMPTIONS.md:38-55`)** | **RESOLVED** | Fresh-clone rerun of `src.assumptions_audit` on M4 returned **`AUDIT_EXACT_MATCH: True`**. `ASSUMPTIONS.md` now accurately reports v3 teleseismic M6.0 P-wave scores (`A = 50.590`, `B = 23.787`, `C = 2.485 > 2.057`, explicitly disclosing that USGS catalog vetting is required) and v3 sound-speed bias sweep (`A = 54.632`, `B = 24.049 -> 24.021`, `C = 4.876 -> 4.316`, `b_t0_err = 2.0 -> 32.0 s`). |
| **M2 (`GRIEF.md:23,45`)** | **RESOLVED** | `GRIEF.md:23` now cites exact v3 control-day noise coincidences (`2014-02-16`: `B=4.22, C=1.47`, both `5202 s / -27.5°`; `2014-03-01`: `B=4.85` at `5108 s / -25.5°`, `C=1.45` at `5110 s / -25.5°`). `GRIEF.md:45` now cites exact v3 unshifted control-day maxima (`A <= 29.10`, `B <= 4.92`, `C <= 1.60`). |
| **Fresh-clone `pytest` on M4** | **PASS** | `python -m pytest -q` passed **9/9** in 8.81 s in clean clone `/tmp/ref_r2`. |

---

## 3. Final Decision

All R1 verification checks (git pre-registration ordering, live EarthScope BHZ station provenance, 12-control-day bit-for-bit reproduction, Detector C calibration, bit-for-bit March 8 `00:00–01:30Z` null & `E_acoustic >= 3.2e8 J` upper limit, and `-21.4 dB` Lloyd's-mirror proof) and both R1 required revisions (`M1`, `M2`) are independently verified.

**Final Verdict:** **`VERDICT: ACCEPT`** (`SOCIAL EMBARGO` honored).
