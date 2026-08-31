# Exact basis-compressed Savin decoding over GF(2^p)

This repository contains an English research paper and a reproducible
GF(256) reference artifact for exact nonbinary LDPC decoding on a bit-wise
binary erasure channel (BEC).  The proposed message representation stores at
most `p` independent trace equations for a symbol in GF(2^p), including their
affine right-hand-side values.

The artifact implements four mathematical message formulations under the same
flooding schedule:

1. explicit 256-bit affine candidate masks,
2. at most eight augmented-RREF trace equations,
3. 255 explicit auxiliary trace coordinates with simplex closure, and
4. the full 256-component probability-domain nonbinary sum-product algorithm
   (SPA).

The compressed decoder uses prefix/suffix accumulation for all extrinsic
variable- and check-node outputs.  A separate direct check-update routine is
retained as a reference and tested against the optimized routine.  The tests
compare complete directed-message and posterior supports, not only decoded
words or aggregate error rates.

## Reproduce the checks

Python 3.11 or newer is sufficient; the implementation has no third-party
runtime dependencies.

```bash
PYTHONPATH=src python3 -m unittest discover -s tests -v
PYTHONPATH=src python3 scripts/run_equivalence.py \
  --samples 200 --erasure-probability 0.25 --seed 20260811 \
  --output results/bec_reference_equivalence.json
```

The second command exhaustively checks all `2^16` erasure patterns of a
two-symbol degree-two check with all four formulations, then performs a paired
Monte Carlo comparison on a `(dv,dc)=(3,6)`, `N=12`, `E=36` graph.

## Field convention

A GF(256) element is an integer from 0 to 255.  Bit `t` is the coefficient of
`x^t`, addition is XOR, and multiplication is reduced modulo

```text
x^8 + x^4 + x^3 + x + 1       (0x11b)
```

Channel bits use the polynomial basis `(1,x,...,x^7)`.  Trace equations use
the trace-dual basis computed at runtime and verified by
`Tr(beta_dual[s] * beta[t]) = delta[s,t]`.

## Repository layout

- `paper/main.tex`: English paper source.
- `output/pdf/basis_compressed_savin_gf2p.pdf`: built paper.
- `src/gf256_savin/affine.py`: augmented-RREF functional spaces.
- `src/gf256_savin/compressed.py`: prefix/suffix basis-compressed decoder.
- `src/gf256_savin/candidate.py`: explicit candidate-set reference.
- `src/gf256_savin/expanded.py`: 255-coordinate Savin reference.
- `src/gf256_savin/spa.py`: full probability-domain SPA reference.
- `tests/`: algebra, local-update, per-iteration, and fixed-point tests.
- `TECHNICAL.md`: update equations, proof correspondence, and complexity.
- `results/bec_reference_equivalence.json`: machine-readable results.

Build the paper with a TeX installation containing `latexmk` and IEEEtran:

```bash
make -C paper
```

## Scope

The mathematical construction is stated for arbitrary `q=2^p`; the executable
artifact specializes it to `p=8`.  The repository establishes exact BEC
message equivalence and implements the prefix/suffix update schedule.  It does
not yet include event-driven scheduling, peak-memory benchmarks, or a
general-DMC Walsh-Hadamard SPA implementation.

Here “exact SPA” means the untruncated local sum-product update, not exact MAP
inference on a loopy Tanner graph.  A binary-image matrix decoder is also not a
replacement for Savin's extended-binary construction and is intentionally
absent.

## References

- [V. Savin, Non binary LDPC codes over the binary erasure channel: density
  evolution analysis](https://arxiv.org/abs/0810.4404)
- [V. Savin, Binary Linear-Time Erasure Decoding for Non-Binary LDPC
  Codes](https://arxiv.org/abs/0910.1922)
