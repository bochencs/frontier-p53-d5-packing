# Verification log · P53

The requested comparison density is π²/(15√2). I normalized the minimum
required distance to √2, then recomputed the density ratio from ball and
cell volumes.

## Witness reconstruction and extension

The first four rows reproduce the proposed 16-subdivision witnesses in a
word encoding: a pair of counts `(a,b)` becomes `a` copies of 1 and `b`
copies of 2. Zero coefficients are omitted. I used cyclic shifts of the
integer samples, with normalization by each signal's own squared length.

For the two additional cardinalities, I searched over permutation averages
by minimizing the origin value at fixed separation. Exterior vertices give
linear cuts. On a crossing box, eliminating the common nonnegative slope
gives cuts from pairs of inside and outside vertices: the linear interpolation
of the two values at zero signed slack must be nonpositive. I added violated
cuts numerically, enlarged the resulting nonconstant coefficients slightly,
then rounded to multiples of 1/10000. No search output is trusted until all
the exact inequalities pass. The N = 25 witness uses M = 22 and two signals;
N = 26 uses M = 32 and three signals. Their origin values are 249763/10000
and 259935/10000, respectively.

## Checks

- Cyclic Gram identities, all exterior vertices, and all boundary corners
  passed. Each squared density inequality was checked before rounding any
  printed bound. The tightest deformed case is N = 24.
- As a separate arithmetic check I evaluated five sampled boundary-band
  vertices per row by explicitly enumerating all distinct padded permutations
  with rational factors. All 30 values and signed slacks agreed with the
  recursive integer evaluation. The proof itself exhausts the grid orbits.
- A negative control lowered the first separation to 1/10 in memory. The
  exterior test rejected grid index `(0,0,0,0,6)`. Both optimization flags
  `-O` and `-OO` were rejected.
- Standard-output replays under Python 3.9.6 and 3.15.1 were byte-identical.
  Command: `python3 -I -S verify_certificate.py`.
