# Adversarial Review Log

This log records the review--revision loop applied to the IEEE manuscript and
its executable artifact.  A round converges only when no major or moderate
finding remains and every claimed equivalence has an executable check.

## Round 1 — Reject

- **Finding:** The manuscript asserted a compressed representation without a
  canonical affine-space theorem.
  **Revision:** Added the annihilator characterization
  (A=x_0+V \leftrightarrow (K,f)=(V^\perp,a\mapsto\operatorname{Tr}(ax_0))).
- **Finding:** The check-node equivalence proof was informal.
  **Revision:** Replaced it by the direction-space annihilator proof, including
  coefficient transport and the value map.
- **Finding:** Support equality was used to overclaim BER equality.
  **Revision:** Defined FER, residual-bit rate, and expected BER under uniform
  posterior-symbol selection separately.
- **Finding:** The exhaustive script compared only ranks for the compressed
  decoder.
  **Revision:** It now reconstructs and compares all 256-bit posterior masks.
- **Finding:** “Exact SPA” was numerically ambiguous.
  **Revision:** Distinguished the exact sum--product algorithm from its
  binary64 implementation and added a BEC-uniformity regression test.

## Round 2 — Major Revision

- **Finding:** Schedule dependence and iteration-by-iteration claims were not
  delimited.
  **Revision:** Stated the flooding alignment theorem and the fair monotone
  schedule fixed-point result separately.
- **Finding:** Reproduction metadata were insufficient.
  **Revision:** Added schema version, platform, Python version, graph and RNG
  seeds, graph SHA-256 digest, iteration cap, and convergence flags.
- **Finding:** Four-way exhaustive evidence and two-way Monte Carlo evidence
  could be confused.
  **Revision:** Separated them in the abstract, protocol, and result table.

## Round 3 — Minor Revision

- **Finding:** The field basis and trace-dual basis were not independently
  auditable.
  **Revision:** Declared the polynomial basis, irreducible polynomial
  (z^8+z^4+z^3+z+1), and the computed dual basis in hexadecimal.
- **Finding:** The 255-coordinate formulation lacked an explicit isomorphism.
  **Revision:** Added the expanded-coordinate lemma and its closure argument.
- **Finding:** Complexity could be read as measured rather than prospective.
  **Revision:** Separated the verified reference implementation from the
  prefix/suffix and event-driven optimization target.

## Round 4 — Editorial and Layout

- **Finding:** A forced bibliography column break created a nearly empty sixth
  page.
  **Revision:** Removed the manual trigger, regenerated from LaTeX, and visually
  inspected all five pages.
- **Finding:** Some result wording implied statistical validation from 200
  samples.
  **Revision:** Limited the claim to samplewise equality on the stated sample
  set and reported the exhaustive result as the finite proof check.

## Round 5 — Generality and Contribution-Driven Rewrite

- **Finding:** The manuscript introduced `q=2^p` but fixed `p=8` before stating
  its main construction, obscuring that the representation and proofs are
  field-size general.
  **Revision:** Generalized the trace representation, RREF bound, nullspace
  update, equivalence theorem, payload, and complexity to arbitrary `p`.
- **Finding:** The theoretical contribution and the GF(256) validation case
  were interleaved.
  **Revision:** Isolated the irreducible polynomial, hexadecimal dual basis,
  implementation details, and measured results in a dedicated GF(256)
  reference-artifact section.
- **Finding:** Engineering relevance appeared only after the experimental
  results.
  **Revision:** Moved logical payload, `O(E p^3)` prefix/suffix scaling,
  event-driven implications, and the general-channel boundary immediately
  after the equivalence theorem.
- **Finding:** The introduction listed contributions but did not make them the
  organizing argument.
  **Revision:** Rebuilt the section order as canonical representation,
  non-enumerative updates, exact equivalence, engineering consequences, and
  executable validation.

## Round 6 — Adversarial Review of the Generalized Claims

- **Finding:** Calling the four implementations independent overstated the
  evidence because they share finite-field and Tanner-graph primitives.
  **Revision:** Changed the claim to a four-formulation harness and retained the
  shared-primitive limitation explicitly.
- **Finding:** Domain-only prefix/suffix notation did not prove preservation of
  affine offsets.
  **Revision:** Defined an associative object combination that intersects
  domains and XORs their value maps, then formed prefix and suffix objects with
  that operation.
- **Finding:** The `O(E p^3)` iteration bound also requires avoiding repeated
  variable-node extrinsic spans.
  **Revision:** Added analogous prefix/suffix spans at variable nodes to the
  complexity argument.
- **Finding:** The old PDF filename and metadata still suggested a
  GF(256)-only theorem.
  **Revision:** Renamed the output and metadata for `GF(2^p)`, while keeping the
  implementation section explicitly at `p=8`.

## Round 7 — Prior Art and Claim Calibration

- **Finding:** The generalized introduction did not state that Savin's
  extended-binary decoder already exposes the span of recovered indices and is
  linear in alphabet size.
  **Revision:** Positioned the new contribution against Savin's materialized
  `O(q)` construction: values and every extrinsic update remain in a basis of
  size `p=log_2(q)`.
- **Finding:** The abstract and conclusion could be read as reporting an
  implemented prefix/suffix speedup.
  **Revision:** Changed the claim to an algorithmic consequence admitted by the
  data structure and stated explicitly that the checked-in reference has not
  implemented or benchmarked it.
- **Finding:** Bit-complexity omitted the cost of field scaling.
  **Revision:** Counted `p` field multiplications per transformed basis and
  showed that straightforward polynomial multiplication remains within the
  `O(p^3)` bound.
- **Finding:** “Exact SPA” could be confused with exact MAP inference on a
  loopy graph.
  **Revision:** Defined it as the untruncated `q`-component local sum-product
  update only.

## Round 8 — Theorem Preconditions and Schedule Proof

- **Finding:** The theorem did not state the nonempty-posterior condition needed
  for normalized probability messages.
  **Revision:** Required the BEC observation to be consistent with at least one
  codeword.
- **Finding:** Invertibility of every coefficient used in the check update was
  implicit.
  **Revision:** Defined the Tanner neighborhood by nonzero parity-check entries.
- **Finding:** The asynchronous fixed-point proposition omitted its atomic,
  current-message semantics and the inflationary trajectory invariant.
  **Revision:** Restricted the claim to fair serial atomic schedules and added
  the monotonic reevaluation argument.
- **Finding:** The `p=8` experiment was described too close to empirical proof
  of the general theorem.
  **Revision:** Limited it to validation of the `p=8` realization and stated
  that it does not prove the theorem's universal quantifier.

## Round 9 — Final Editorial Convergence

- **Finding:** Added review clarifications initially forced a sparse sixth page
  and produced underfull-box diagnostics.
  **Revision:** Compressed repetitive contribution, reproducibility, and timing
  prose without deleting claims; the manuscript returned to five pages with no
  LaTeX diagnostics.
- **Finding:** The nullspace formula did not declare basis-matrix orientation.
  **Revision:** Specified that basis vectors are columns of the two matrices.
- **Finding:** RREF canonicity silently depends on coordinate order.
  **Revision:** Made the fixed binary coordinate order explicit.

## Round 10 — Author-Directed Structural Revision

- **Change:** Both manuscripts were converted to one-column IEEE format and
  given the same section and equation structure.
- **Change:** The conventional decoders now precede the proposed decoder, only
  the four-way equivalence remains a theorem, and all material from Section V
  onward is consolidated into one short section.
- **Change:** The candidate-set updates, message/affine-space correspondence,
  rank interpretation, and concrete field examples remain explicit.

## Round 11 — Evidence and Prior-Art Audit

- **Finding:** The abstract could be read as applying the four-decoder
  comparison to both experiments, although Monte Carlo compares two decoders.
  **Revision:** Distinguished the four-way exhaustive test from the two-way
  paired Monte Carlo test in both abstracts.
- **Finding:** The theoretical prefix/suffix bound could be confused with the
  timing of the direct-recomputation reference realization.
  **Revision:** Marked the bound as algorithmic and the reported times as
  workflow measurements, not a speed comparison.
- **Finding:** The fixed seeds and the all-zero-codeword limitation were not
  explicit enough.
  **Revision:** Added both seeds and stated that nonzero affine offsets are
  covered only by the random local and loopy-graph tests.
- **Finding:** The extended-binary paper uses a symbol-state schedule, whereas
  the present iteration-wise comparison uses its extrinsic form.
  **Revision:** Cited the original remark that this change preserves BEC
  decoding and explained why the extrinsic form is used here.

## Round 12 — Definition Completeness and Final Bilingual Audit

- **Finding:** The proposed decoder did not collect initialization, posterior
  update, stopping, and success conditions in its own defining section.
  **Revision:** Added the uninformative check-message convention, the posterior
  span equation, and the RREF/rank stopping rule.
- **Finding:** Empty set sums and intersections were implicit at degree-one or
  isolated nodes.
  **Revision:** Added the standard `{0}` and full-space conventions.
- **Finding:** The Japanese received-coordinate notation differed from the
  English notation.
  **Revision:** Synchronized the notation and verified that all labels and
  citations occur in the same order in both manuscripts.

## Round 13 — Public-Release Audit

- **Finding:** The paper stated the `O(E p^3)` prefix/suffix algorithm as a
  principal engineering consequence, but the checked-in decoder still
  recomputed each extrinsic check message independently.
  **Revision:** Implemented value-carrying prefix/suffix intersections at
  check nodes and prefix/suffix spans at variable nodes.  Retained the direct
  check routine and added randomized equality tests for degrees one through
  eight.
- **Finding:** The related-work boundary omitted the hybrid binary-image BEC
  decoder of Yu, Chen, and Wei, which also reports complexity polynomial in
  `p=log_2(q)`.
  **Revision:** Added the closest post-Savin reference and distinguished its
  binary-image inverse-operation schedule from the canonical affine
  extrinsic-message problem addressed here.
- **Finding:** The README contained a private absolute path and described the
  prefix/suffix implementation as future work.
  **Revision:** Rewrote the README for a public, relative-path workflow and
  synchronized the implementation status across the paper and technical note.
- **Finding:** The release tree could expose downloaded literature and stale
  intermediate PDFs.
  **Revision:** Excluded `tmp/`, build products, the Japanese manuscript, and
  every PDF except the final English paper from the public Git tree.

## Round 14 — Convergence and Packaging Audit

- **Finding:** The first public-release layout left a conspicuously large
  blank region before the complexity table.
  **Revision:** Relaxed the table placement constraint, rebuilt the paper,
  and re-inspected the affected pages at full resolution.  The table and
  references now occupy the final page without clipping or overlap.
- **Finding:** A release claim based only on decoder-level agreement would not
  rule out a shared scheduling error.
  **Revision:** Kept the independent direct check update as a test oracle and
  verified every prefix/suffix output against direct recomputation across
  randomized degrees one through eight.
- **Finding:** Public packaging required a final check after all manuscript,
  code, and workflow edits.
  **Revision:** Re-ran the full test suite and exhaustive/Monte Carlo
  experiment, rebuilt the English PDF from source, checked its structure and
  embedded fonts, rendered every page, and restricted the Git release to the
  English artifact and reproducibility materials.

## Round 15 — Narrative and Evidence Hierarchy Audit

- **Finding:** The manuscript read as a catalog of four decoder realizations,
  delaying the intrinsic trace representation that carries the scientific
  contribution.
  **Revision:** Rewrote the abstract and introduction around the distinction
  between alphabet-sized expansions and the canonical pair `(K,f)`.  Section
  II now fixes reference semantics, Section III develops the intrinsic
  representation and decoder, Section IV certifies exactness, and Section V
  records complexity and implementation evidence.
- **Finding:** FER, residual-error, and wall-clock rows made the validation
  section resemble a performance study even though the experiments audit
  message equality.
  **Revision:** Recast the result table around posterior-support, decision,
  and iteration-count matches and stated the additional evidence needed for
  performance estimation.
- **Finding:** Calling the intrinsic representation "smaller" was not valid
  for every small value of `p`, even though its size is polynomial rather than
  exponential in `p`.
  **Revision:** Replaced the claim by the exact polynomial-size statement.
- **Finding:** The first narrative rebuild left three bibliography entries on
  an otherwise empty tenth page.
  **Revision:** Tightened the implementation-audit presentation without
  changing the evidence, producing a balanced nine-page paper.  All nine
  pages were rendered and visually inspected after the final rebuild.

## Current Convergence Check

- 12 unit/equivalence tests pass, including direct-versus-prefix/suffix checks.
- A fresh run of all 65,536 erasure patterns gives identical posterior masks
  and success/failure outcomes for all four decoder formulations.
- A fresh 200-frame paired Monte Carlo run gives samplewise identical
  candidate-set and compressed-decoder posteriors, iteration counts, and
  decisions; all samples converge.
- The final English LaTeX log contains no error, undefined-reference,
  undefined-citation, overfull-box, or underfull-box diagnostic.
- Structural PDF checks pass, all fonts are embedded, and all nine pages of
  the English PDF pass visual inspection.

Open major findings: **0**.  Open moderate findings: **0**.  Open minor
findings: **0**.
