# chipprs-forge preregistered protocol v1

Status: DRAFT-FROZEN-FOR-IMPLEMENTATION under CRITIC-PERMIT v3.0. Real-data
execution requires v3.1.

## Claim

A published PGS can be compiled to a sparse set of variants available on a
specified genotyping array so that the compiled score approximates the original
WGS score without individual-level imputation.

The claim is score-level compression, not genotype recovery and not a claim
that direct projection generally beats Minimac4.

## Estimator

For each fixed LD block, retain original weights for directly observed PGS
variants and predict the aggregate missing-score contribution from array
variants. Fit a dense ridge upper bound on reference/train data, then construct
a sparse path. Select the smallest support whose validation NMSE is no more
than 2% above the dense validation NMSE. All coefficients and choices are frozen
before locked test.

## Required splits

Four disjoint person/family partitions: LD/imputation reference, train,
validation, and locked test. The locked test contributes no allele frequency,
LD, imputation reference, hyperparameter, proxy selection, or calibration data.

## Comparators

WGS truth, overlap-only, frozen projection v1.2, per-variant best tag, dense
score-level ridge, sparse compiler, and Minimac4 plus the original PGS.

## Primary endpoint

Normalized score MSE versus WGS truth. Secondary endpoints: Pearson, Spearman,
calibration slope/intercept, percentile MAE, top-5% and top-10% reclassification,
95th-percentile individual error, worst-ancestry NMSE, support size, stability,
runtime, RAM, and input-data volume.

## Frozen development gates

STOP before locked test if validation improvement versus frozen projection is
below 10%, selected support exceeds 25% of array variants, calibration slope is
outside 0.9–1.1, worst-ancestry NMSE worsens by more than 5%, or the result is
confined to one PGS or one array.

Methods GREEN requires superiority to overlap and frozen projection in at least
75% of prespecified strata with paired 95% CI excluding zero and useful sparse
compression. High-impact GREEN additionally requires NMSE no more than 5% worse
than Minimac4 in at least 80% of strata, no worse tail classification, at least
10-fold resource advantage, no worst-ancestry degradation, and an independent
external WGS replication. Test gates cannot be retuned.

## Initial scope

The retained block-restricted 1KG chr22 material can provide only a development
falsification pilot. It cannot establish genome-wide, clinical, external, or
high-impact claims. Publication-level continuation requires genome-wide data,
at least 100 frozen PGS, at least three array manifests, multiple ancestries,
and an external WGS cohort.
