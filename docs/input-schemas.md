# Input and output schemas

All files are canonical JSON in schema version 1. Unknown metadata fields may
be retained by an upstream manifest builder, but required fields are validated
strictly by the package.

## PGS

Schema `chipprs-forge.pgs.v1` contains `pgs_id`, `build`, an optional finite
`intercept` (default `0`), and `variants`. The intercept preserves constants
introduced when an upstream score is converted to the declared effect-allele
coding. Each variant requires `variant_id`, `chromosome`, one-based `position`,
`effect_allele`, `other_allele`, numeric `effect_weight`, and `block_id`.

## Array manifest

Schema `chipprs-forge.array.v1` contains `array_id`, `build`, and `variants`.
`allele1` is the counted allele in genotype matrices and in compiled output;
`allele0` is its biallelic counterpart.

## Genotype matrix

Schema `chipprs-forge.genotype-matrix.v1` declares `build`, ordered `samples`,
ordered `variants`, and a row-major `dosages` matrix. Dosage is a finite number
in `[0,2]` counting `allele1`. Every sample has `sample_id`, `family_id`, and
`ancestry`.

Real deployments should replace JSON matrices with a separately reviewed
streaming adapter. This development representation is intentionally simple and
auditable, not memory-efficient.

## Split manifest

Schema `chipprs-forge.split-manifest.v1` has exactly four non-empty partitions:
`reference`, `train`, `validation`, and `locked_test`. Samples cannot repeat,
and a family cannot cross partitions.

## Compiled model

Schema `chipprs-forge.compiled-model.v1` contains both the sparse selected score
and the dense ridge comparator. Each scoring branch declares an intercept and
rows of `variant_id`, counted `effect_allele`, `other_allele`, and weight.

## External comparator interface

PGS-impute, Minimac4, frozen projection v1.2, and best-tag substitution remain
external preregistered comparators. Their ordered score vector can be attached
to a report through `chipprs_forge.compiler.attach_external_comparator`; no
third-party implementation is vendored or re-created.
