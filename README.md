# P53 · Cubic and near-cubic exclusions in dimension five

Every periodic equal-ball packing with **21, 22, 23, 24, 25 or 26 centers**
in a cubic cell has density less than **998/1000** times the D5 density.
For periods `L B`, `|det B| = 1`, `||B||op ≤ 2501/2500`, it is less than
**9997/10000** times that density. The scale and the real center coordinates
are unrestricted.

Run from this directory with Python 3.9 or newer:

```sh
python3 -I -S verify_certificate.py
```

Only the standard library is needed. The verifier reads `certificate.json`
next to the script, rejects `-O` and `-OO`, and exits nonzero on failure.
The `boxes` tuple counts strictly interior, boundary and wholly exterior box
representatives, in that order. The last line should be:

```text
PASS: N=21..26; density/D5 < 998/1000 cubic; < 9997/10000 for ||B|| <= 2501/2500
```

`Proof.md` gives the geometry, Fourier and interpolation arguments and the
integer encoding. `proof_verification_output.txt` contains the full replay.
`log.md` records the search and cross-checks. No search solver is required.

This restricted no-improvement theorem does not meet the original P53 goal
of constructing a periodic packing denser than D5.
