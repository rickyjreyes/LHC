# Protocol, frozen before the blind calculations

This file, `predict.py`, `predictions.json`, `threshold.py`, `medium.py` and `quantum.py` are frozen together. `FREEZE.sha256` lists their hashes. The commit that adds it is the time stamp.

**Already run before the freeze:** the threshold series of spherical lumps with the plain second-order law (`threshold.py lump_a lump_b lump_c fine`), the ring with ε = 0 (`medium.py ring_0`), the one-dimensional signal test, and the quantum-number table. These are derivations with a check, not blind tests.

**Not run before the freeze:** N1 to N4 in `predictions.json`: other time laws, the finite-speed completion of lumps and rings, and the ring's own threshold series.

**No collider data are opened.** P1 to P8 say what a WCT ring would show. No measured state is known to be such a ring, and the theory fixes neither its size nor its coupling. So no dataset meets the eligibility rules at present. The reserved CMS, LHCb, ATLAS and GWTC samples stay closed. All earlier frozen protocols and failed transfers stand.

**Two identification checks (T1, T2)** use published masses whose approximate values I knew. They can only exclude.

**Rules.** Every result is reported, passed or failed. Tolerances are those in `predictions.json`. If a program needs a change to run at all (memory, grid size), the change and its reason go into REPORT.md, and the formula under test stays as it is.
