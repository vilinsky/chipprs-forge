# Design notes

## Statistical object

Within a preregistered block, let `X` be array dosages and let `y_missing` be
the weighted sum of PGS variants not directly represented on the array. The
dense development comparator solves a centered ridge problem

`argmin_beta ||y_missing - a - X beta||^2 + alpha ||beta||^2`.

Alpha is selected on validation from a fixed grid. A deterministic greedy path
then adds the array column most correlated with the current train residual,
refits ridge on that support, and evaluates the support on validation. The
selected model is the smallest support within the preregistered 2% relative
NMSE tolerance of the dense validation model.

This is a score-transfer model. It never emits or evaluates per-variant missing
genotype predictions.

## Allele orientation

Each genotype column counts `allele1`. Original PGS contributions are converted
to that coding. If the PGS effect allele is `allele0`, weight `w` becomes `-w`
and the score intercept receives `2w`. Proxy weights are emitted against the
array column's declared `allele1`.

No complement/strand inference is attempted. A/T and C/G variants are rejected
by default because an unordered allele pair cannot disambiguate strand.

## Independence and freezing

Reference, train, validation, and locked-test people and families are disjoint.
The model, validation report, split manifest, locked-test membership, and
protocol file are bound into a deterministic freeze token. The locked loader
verifies those development artifacts before it performs any operation on the
locked path.

Changing a byte in any bound file invalidates the token. The token contains no
locked outcome, allele frequency, LD estimate, or genotype hash because those
would require reading locked data before freeze.

## Numerical scope

The dependency-free solver is intended for transparent synthetic validation
and small blockwise development matrices. It uses centered normal equations and
partial-pivot Gaussian elimination. A publication-scale implementation should
add a separately reviewed BLAS-backed adapter, streaming genotype input, and
condition-number diagnostics without changing schema or test-access semantics.

## Preregistered comparators

The package implements overlap-only, dense score transfer, and the sparse
compiler. It exposes a score-vector boundary for PGS-impute, frozen projection
v1.2, best-tag substitution, and Minimac4. Keeping those implementations
external avoids licensing ambiguity and accidental cross-contamination.

Synthetic reports explicitly state `NOT_EVALUATED_SYNTHETIC_ONLY`; they cannot
satisfy a scientific or publication gate.
