# BEC basis compression: equations and exactness

## Message invariant

For a symbol `X`, a compressed message stores a binary subspace `K` of field
coefficients and a linear map `f:K->F2`.  Its affine candidate set is

```text
A(K,f) = {x in GF(2^p) : Tr(a x)=f(a) for every a in K}.
```

An RREF row `(a,b)` records `Tr(aX)=b`.  Rank `r` gives exactly `2^(p-r)`
candidates, and at most `p` rows are required.  A dependent row with the opposite value raises
`InconsistentMessage`.

For polynomial channel coordinates `X=sum_t x_t beta_t`, a received bit `x_t`
inserts `(beta_t_dual,x_t)`.  The dual basis, rather than the integer bit mask
`1<<t`, is the trace coefficient.

## Variable update

Taking the span of trace equations is exactly intersection of affine candidate
sets:

```text
K_(n->m) = span(K_ch[n] union K_(m'->n), m' != m),
A_(n->m) = A_ch[n] intersection A_(m'->n).
```

The posterior uses every incoming check message.  Full rank gives a unique
symbol.

## Check update

For check `sum_j h_j X_j=0` and target `i`, transform each incoming domain to

```text
L_j = h_j^(-1) K_(j->m),
g_j(u) = f_(j->m)(u h_j).
```

Only coefficients in `U=intersection_(j!=i) L_j` can be evaluated for every
other neighbor.  On this domain,

```text
a = u h_i,
f_(m->i)(a) = XOR_(j!=i) g_j(u),
K_(m->i) = h_i U.
```

The general construction obtains a basis of `U` from the nullspace of the
`p`-by-`(r1+r2)` binary matrix `[B1^T | B2^T]`.  It then evaluates both value
maps only on that basis and never enumerates the `2^p-1` nonzero coefficients.
The checked-in `FunctionalSpace.xor_intersection` instantiates this operation
at `p=8`.

The explicit candidate update independently computes

```text
A_(m->i) = h_i^(-1) (sum_(j!=i) h_j A_(j->m)),
```

where the sum is the GF(2^p) additive set sum.  Exact SPA uses the corresponding
probability convolution; its support obeys the same set equation because all
terms are nonnegative.  In general, the expanded decoder checks all `2^p-1` trace
indices and applies `alpha_(a+b)=alpha_a XOR alpha_b` to closure.
Here “exact SPA” means the untruncated `q`-component local sum-product update,
not exact MAP inference on a loopy Tanner graph.

## Current reference complexity

All binary linear algebra has ambient dimension `p`.  Inserting a row or
evaluating a functional costs `O(p^2)` bit operations in this readable Python
representation.  A two-space intersection uses Gaussian elimination on `p`
equations and at most `2p` unknowns, hence `O(p^3)` bit operations.  The current
executable artifact specializes these bounds to `p=8`.
Scaling a `p`-row basis requires `p` field multiplications; with straightforward
`O(p^2)` polynomial multiplication, this also remains `O(p^3)` bit complexity.

The compressed decoder stores value-carrying prefix/suffix intersections, so a
degree-`dc` check computes every outgoing message in `O(dc p^3)` bit
operations.  Variable nodes use the analogous prefix/suffix spans.  A flooding
iteration therefore costs `O(E p^3)` bit operations.  The direct per-edge
check routine remains available as a regression oracle and is compared with
the optimized routine for degrees one through eight.  Event-driven scheduling
remains future work.

The explicit candidate decoder is intentionally slow.  Its set sums enumerate
up to 256 values and serve only as ground truth.  The probability SPA likewise
uses direct XOR convolution instead of the future Walsh–Hadamard transform.

## Equivalence assertions

The automated suite checks:

1. field arithmetic and all nonzero inverses;
2. trace linearity and trace-product evaluation;
3. the trace-dual basis identity;
4. RREF membership, value evaluation, and contradiction detection;
5. random subspaces against 256-bit candidate masks;
6. variable span against candidate intersection;
7. random single-check outputs for degrees 2 through 6;
8. every `v->c`, `c->v`, and posterior support at every flooding iteration for
   candidate, compressed, expanded, and exact SPA decoders;
9. all 65,536 bit-erasure patterns of a two-symbol check; and
10. direct and prefix/suffix check-update equality for degrees one through
    eight; and
11. samplewise posterior, success/failure, residual-bit count, BER, FER, and
    fixed-point agreement in a common-random-number Monte Carlo run.
