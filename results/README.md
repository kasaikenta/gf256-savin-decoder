# BEC reference-stage result

Environment: Python 3.14.6, Apple M4 Pro, macOS 15.4.1, field modulus `0x11b`.

| Check | Size | Result | Time |
|---|---:|---:|---:|
| Unit/equivalence suite | 12 tests | all passed | 6.9 s |
| Exhaustive two-symbol check | 65,536 patterns, 4 decoders | 65,536 full-posterior matches | 25.36 s |
| Monte Carlo `(3,6)` graph | `N=12`, `E=36`, 200 samples, bit-erasure 0.25 | 200 exact matches | 14.46 s |

The exhaustive run had 20,416 successes and 45,120 failures identically in all
four representations.  The Monte Carlo run had 27 frame failures (`FER=0.135`)
and 789 residual erased bits (`bit-erasure rate=0.04109375`, expected hard-bit
`BER=0.020546875` under uniform selection from each posterior support) identically for the
candidate-mask and compressed decoders, sample by sample.  Both averaged 4.84
flooding iterations.  Random small-graph unit tests additionally compare the
expanded and exact-SPA supports on every edge at every iteration.

The exhaustive test now materializes and compares the compressed 256-bit
posterior mask for every pattern, rather than comparing only its rank.  The
machine-readable `v2` output in `bec_reference_equivalence.json` also records
the random seeds, iteration cap, convergence status, environment, and Tanner
matrix SHA-256 digest.

The unit suite also compares every prefix/suffix check-node output with the
retained direct-recomputation routine for random messages at check degrees one
through eight.
