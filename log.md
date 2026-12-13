# Research log — 2026-12-13

Read the Frontier 104 record and issue #306. Switched from restricted
measurement shapes to mixing a uniform-sphere response body with a
projective response body. Optimized the scalar bounds numerically, then
replaced the search by a diameter inequality and two exact range checks.
Included a separate tensor-rounding argument to isolate the dependence on
the projective record. The verifier output is in `proof_verification_output.txt`.
