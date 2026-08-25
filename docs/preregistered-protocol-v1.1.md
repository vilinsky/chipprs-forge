# chipprs-forge preregistered development protocol v1.1

Frozen before the first v3.1 real-data invocation. This supersedes v1 for
future development runs but leaves v1 and all prior ArrayPGS results immutable.

## Scientific claim and prior-art boundary

The candidate claim is narrowly:

> Array-specific constrained sparsification of an LD-imputed PGS can preserve
> score fidelity with substantially fewer deployed variants.

PGS-impute (Lin et al., Genome Medicine 2026, DOI
10.1186/s13073-026-01654-6) is acknowledged as closest prior art for dense
weight redistribution. A dense score-transfer estimator that is numerically
equivalent to PGS-impute is prior art, not a novel contribution. Candidate
novelty is limited to the frozen minimal-support Pareto compiler, strict array
interface and later robust multi-ancestry validation.

## v3.1 pilot scope

- Retained block-restricted 1KG chr22 derivatives only.
- Six frozen PGS, six frozen blocks, and stride-4/stride-8 in-silico arrays.
- Existing 800-person production reference.
- Prior P3 calibration targets become `train`; prior P3 evaluation targets
  become `validation`. Both are development data and neither is a locked test.
- HGDP/merged HGDP, external data and any locked-test path remain inaccessible.
- No new genotype imputation is run; only retained full800 Minimac4 output is
  used as a comparator.
- The run is a falsification pilot and cannot support a publication-level
  performance claim.

## Inputs and harmonization

Variant identity is `chromosome:position:REF:ALT` on GRCh38. Candidate array
SNPs and PGS SNPs are restricted to biallelic, allele-compatible variants in
the six fixed blocks. A/T and C/G ambiguous sites, multiallelic sites,
incompatible alleles, missing dosages and build mismatches are rejected. No
validation outcome may change the PGS set, block set, masks or candidate set.

Person/family partitions are content-addressed and disjoint. In the retained
1KG pilot `family_id = sample_id`; this is an operational family guard, not a
pedigree analysis.

## Frozen compiler

For each PGS×array×block:

1. Preserve the original contribution of directly represented PGS variants.
2. Define the target as the contribution of compatible PGS variants absent
   from the array.
3. Rank array candidates using reference+train only by absolute Pearson
   correlation with that missing-score target, with ascending variant ID as
   the exact tie-break. Retain at most 128 candidates per block.
4. Center and scale candidate dosages using reference+train means and
   population standard deviations only; a near-constant scale is replaced by
   1. Apply the frozen transform to validation.
5. Select dense ridge alpha from exactly
   `[0.0001, 0.001, 0.01, 0.1, 1.0]` by validation NMSE; ties choose the lower
   numeric alpha under deterministic ordering.
6. With the chosen alpha, construct one deterministic OMP path. At each step
   select the remaining standardized candidate with the largest absolute
   covariance with the train residual; ties choose the earlier screened
   candidate. Stop at 32 learned proxies.
7. Select the smallest path member with
   `NMSE_sparse <= 1.02 * NMSE_dense + 1e-12`. If none exists, record BLOCKED;
   do not freeze or open a locked test.
8. Convert standardized coefficients and intercept back to ordinary array
   dosages, then emit effect-allele weights plus intercept.

The report must record pre/post-screen candidate counts, standardization,
dense/sparse learned supports, dense/sparse total deployed supports and both
sparse/dense support ratios.

## Required development comparators

- overlap-only score;
- frozen direct projection v1.2;
- dense score-transfer estimator;
- analytic PGS-impute-equivalent estimator and a numerical equivalence audit;
- sparsified PGS-impute;
- generic OMP/elastic-net-style sparse baseline at equal support;
- equal-NMSE support comparison;
- retained full800 Minimac4 score.

If an official PGS-impute implementation is unavailable, the pilot may report
only the analytic-equivalent audit and must mark official-software comparison
pending. That limitation blocks a novelty claim.

## Development gates

For each evaluable PGS×array stratum:

- dense must improve overlap-only and frozen projection NMSE by at least 10%;
- sparse NMSE must be no more than 2% above dense;
- sparse learned support must be at least 10-fold smaller than dense learned
  support;
- the sparse frontier must dominate the nearest generic sparse comparator at
  equal support or equal NMSE.

Aggregate reports include ancestry strata and person/family-cluster bootstrap.
A future publication-level run additionally requires bootstrap across PGS
families, genome-wide execution, real array data and external multi-ancestry
WGS replication.

No result from this pilot may alter the frozen projection-vs-Minimac4 RED
result (`0/24`, median loss ratio `18.5254`).

