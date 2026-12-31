# Addendum to the protocol: a second blind test for rings

**N3 failed as frozen.** For the 9-turn ring the corrected spacing at cut-offs 24 to 30 is 42 to 35. The prediction was 25.5 within 10%.

**What I found afterwards.** The frozen formula left out a known factor. The density of a ring vanishes like sin²ⁿθ towards its axis, which removes weight from the shell waves. `shell.py` states this factor exactly, with nothing fitted. A remainder of relative order 1/l is still left. With the factor, and a straight line in 1/l through cut-offs 22 and 26, the two sectors of N3 give 25.4 and 25.6. **This is an explanation after the fact, not a passed test.**

**N5, frozen here before it is run.** The same recipe, unchanged, on states not yet calculated:

| Case | State | Sector |
|---|---|---|
| one_1p | one turn, ν = −0.28 | K = 1, σ = + |
| one_0m | one turn, ν = −0.28 | K = 0, σ = − |
| two_1p | two turns, ν = −0.319 | K = 1, σ = + |
| nine_2p | nine turns, ν = −0.3625 | K = 2, σ = + |

The limit must equal exp(4η), cosh²η = (1+A)|ν|, **within 3% in each case**. All four are reported.
