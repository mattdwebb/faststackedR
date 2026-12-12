# Prepared inference

Stacked DiD compiles weighted state-period cross-products for repeated cross
sections. Every reassignment and deletion rebuilds cohort stacks, eligible
controls, event support, and corrective weights. Near rank boundaries or when a
large outcome level dwarfs its variation, evaluation falls back to the original
observation-level QR regression. Panel data also retain the original route.
Observed public results retain the full stack; internal inference can use compact
cell-level contributions and omit native variance when it is not requested.

`prepare_stacked()` builds immutable inputs for one sample and configuration.
`evaluate_stacked()` accepts a cohort-preserving assignment and optional whole
cluster omissions. Build a new object if outcomes, covariates, sample, or options
change. Existing `fit()` calls remain compatible and use the same prepared
calculations for repeated inference. Every original cluster deletion remains
required; support and aggregation weights may change when an ATT is still estimable.

`tests/prepared.R` compares every deletion and reassignment with fresh estimation,
including missing cells, unequal weights where supported, and numerical edge cases.
