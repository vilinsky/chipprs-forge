# chipprs-forge

`chipprs-forge` compiles a published polygenic score (PGS) into a sparse linear
score over variants present on a named genotyping array. It predicts the
**aggregate missing-score contribution within each fixed LD block**; it does
not reconstruct missing genotypes and does not claim that direct projection is
generally better than production imputation.

Status: development implementation under `CRITIC-PERMIT v3.0`. Only unit and
synthetic integration tests are authorized. No real-data result or scientific
performance claim is included.

## Why this repository exists

For each block the compiler:

1. preserves the original contribution of PGS variants directly represented on
   the array;
2. deterministically screens at most 128 candidate chip variants per block by
   absolute reference/train correlation with the missing-score contribution;
3. fits a dense ridge score-transfer model on that frozen candidate universe;
4. constructs a deterministic OMP sparse path capped at 32 learned proxies;
5. selects the smallest support whose validation NMSE is at most 2% above the
   dense validation NMSE; and
6. emits a conventional effect-allele/weight file plus an intercept, while
   retaining any source-score constant from upstream allele recoding.

If the capped sparse path never reaches the relative 2% fidelity threshold,
the run is recorded as blocked and cannot produce a freeze token. Candidate
counts before/after screening and dense/sparse learned and total deployed
supports are part of the immutable report.

The array, PGS, alleles, genome build, block labels, person split, model,
validation report, and protocol are hash-bound. Locked-test matrix loading fails
closed until a valid freeze token exists.

## Closest prior art and candidate delta

Lin et al., *Genome Medicine* (2026), DOI
[`10.1186/s13073-026-01654-6`](https://doi.org/10.1186/s13073-026-01654-6),
introduced **PGS-impute**, which redistributes weights from unavailable PGS SNPs
to available SNPs using LD and heterozygosity matrices. This substantially
narrows the novelty available to this project.

No PGS-impute source code or paper implementation is copied here. The API
`attach_external_comparator(..., "PGS-impute", ...)` accepts scores produced by
an independently installed implementation for a preregistered head-to-head
comparison. The candidate differences to test—without claiming that they are
already novel or superior—are:

- an explicit minimum-support Pareto constraint relative to a dense validation
  upper bound;
- arbitrary array-manifest compilation with strict allele/build validation;
- future worst-ancestry robust selection;
- an immutable four-way person/family split and fail-closed locked-test guard;
- direct preregistered comparisons with PGS-impute, frozen projection v1.2,
  best-tag substitution, and Minimac4.

## Quick synthetic run

The package has no runtime dependencies beyond Python 3.10+.

```bash
python -m pip install --no-deps -e .

python -m chipprs_forge generate-synthetic \
  --config configs/synthetic.json --output-dir /tmp/chipprs-synthetic

python -m chipprs_forge compile \
  --pgs /tmp/chipprs-synthetic/pgs.json \
  --array /tmp/chipprs-synthetic/array.json \
  --reference-array /tmp/chipprs-synthetic/reference-array.json \
  --reference-pgs /tmp/chipprs-synthetic/reference-pgs.json \
  --train-array /tmp/chipprs-synthetic/train-array.json \
  --train-pgs /tmp/chipprs-synthetic/train-pgs.json \
  --validation-array /tmp/chipprs-synthetic/validation-array.json \
  --validation-pgs /tmp/chipprs-synthetic/validation-pgs.json \
  --split-manifest /tmp/chipprs-synthetic/split-manifest.json \
  --config configs/compiler.json \
  --model-output /tmp/chipprs-model.json \
  --report-output /tmp/chipprs-validation.json
```

Freeze is a separate operation. It does not read locked-test data:

```bash
python -m chipprs_forge freeze \
  --model /tmp/chipprs-model.json \
  --validation-report /tmp/chipprs-validation.json \
  --split-manifest /tmp/chipprs-synthetic/split-manifest.json \
  --protocol docs/preregistered-protocol-v1.1.md \
  --output /tmp/chipprs-freeze-token.json
```

Only after that token verifies can `evaluate-locked` open its two locked matrix
paths. See `python -m chipprs_forge --help` and the integration test for the full
command.

## Tests

```bash
PYTHONPATH=src python -m unittest discover -v
```

Tests cover schemas, allele/build mismatches, the dense and sparse estimators,
metrics, synthetic compilation, split/family separation, token tampering, and
the invariant that an invalid token is rejected before a locked-test path is
touched.

## Scientific guardrails

- Synthetic success is an implementation check, not evidence for the claim.
- The locked test cannot tune coefficients, support, alleles, calibration, or
  any gate.
- Ambiguous A/T and C/G variants are rejected by default.
- Genome-wide real-data work requires a new versioned `CRITIC-PERMIT v3.1`.
- The permanently frozen earlier result—projection versus Minimac4 wins 0/24,
  median loss ratio 18.5254—is not changed or relabelled here.

The current development protocol is
[docs/preregistered-protocol-v1.1.md](docs/preregistered-protocol-v1.1.md).
Its frozen source SHA-256 is
`a6452ac660a0b48196f604cf9c53433c38e56bb41469fe8ae9ee52914c8c9c9b`.
The earlier v1 protocol remains immutable for provenance.

## License

MIT. See [LICENSE](LICENSE). Third-party scientific methods remain governed by
their own publications and software licenses.
