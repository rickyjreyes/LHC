# LHCb evidence, reconstructed

**Status.** *Fitted*: chosen on the same data. *Transferred*: taken from another data set. *Derived*: follows from an identity or an operator. *Frozen*: fixed before the test it was used in.

## The two recorded numbers

| Number | What it is | Status |
|---|---|---|
| k = 3.512912912912913 | log-frequency in ln q² | Half of the CMS value 7.025825825825827. **Fitted** at CMS, then **transferred** and **frozen** for LHCb. The factor 1/2 is **derived** from q² = m². It was never measured at LHCb. |
| a = 1.22828736 | slope between two sets of three winding indices, lower sideband to signal window | **Fitted**. The triplets were selected from the same wells for being close to Koide's ratio. |
| √(3/2) = 1.2247 | proposed meaning of a | **Assigned after** a was known. |

A slope is a ratio of frequencies between regions. It is not a frequency, a decay rate or an energy ratio.

## Archived analyses

"Rerun" means computed again in this study from archived files. The candidate ROOT files are not in the repository, so stages that read events could not be rerun.

| Stage | Result in the archive | Status | Rerun |
|---|---|---|---|
| 09d two waves | best k = 23.08, not the reference 19.53; both pass a local null, p = 0.0002 | fitted | no, needs ROOT |
| 11 angular moments | three moments pass, at other k than the yield | fitted | no, needs event angles |
| 12 integer winding | preferred integer changes with bandwidth | fitted | no, needs ROOT |
| 13, 16 combs | beat the smooth null; Q = 4/9 beats Q = 2/3; amplitude limits active | fitted | no, needs ROOT |
| 17, 28 sideband subtraction | nothing left: p = 0.82 | control | bins only |
| 19 wells | well positions | fitted | **yes, all positions and gains** |
| 20 Koide geometry | signal window p = 0.27 | fitted | **yes, original code** |
| 21 slope | a = 1.228287, p = 0.0059; affine p = 0.14; phase p = 0.45 | fitted | **yes, original code** |
| 22 stability | a from 1.003 to 1.228 with the number of wells: `UNSTABLE` | control | **yes, original code** |
| 24 to 26 vetoes, locked branches | results move with the excluded windows | control | no, needs ROOT |
| 27 control channel | no valid verdict | control | no, needs ROOT |
| 29 charm-trimmed | the subtracted spectrum passes, p = 0.002; the sidebands show stronger structure than the signal window | control | no, needs ROOT |
| 31 CMS wave, fixed phase and sign | **fails**: amplitude 0, p = 1 | **frozen** | fit from bins, in `../visualizations` |
| 32, 33 free phase | strong response | after unblinding | fit from bins, in `../visualizations` |
| 34, 35 background degrees, deep null | 0 of 1,000 at degrees 2 to 6; 0 of 10,000 at degree 6 | after unblinding | no, needs ROOT |
| Paper of April 2026 on C9 | k ≈ 9.2 in ln q² from digitised P5′ points | fitted | no |
| PR 12, PR 13 | sidebands without signal respond like the signal: `TRANSFER_NOT_IDENTIFIABLE` | control | contrasts and fits, in `../visualizations` |

The reruns of stages 20 to 22 agree with the archive to 11 digits or better; their p-values agree within 0.0025 (`replay.py`, `results/replay.json`).

## The CMS to LHCb relation

If the same wave were in both spectra, q² = m² would force k(LHCb) = k(CMS)/2, with the phase and sign unchanged. The coordinate map is justified. The premise is not: the frozen transfer failed, and nothing identifies one source for an inclusive muon-pair spectrum and one rare decay.
