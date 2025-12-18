# correlation-viral-load-gene-expression

Template to compute **gene–viral load correlations**, overall and **stratified by group** (e.g., Control/RVA/RVC/RSV).
Produces a wide-format results table with `r`, `pval`, and `padj` per group.

## Inputs
- `data/expression.csv`: `Gene`, optional `Description`, then sample columns (normalized expression)
- `data/viral_load.csv`: `sample`, `viral_copy_number`
- `data/metadata.csv`: `sample`, `serotype` (or another group column)

## Run
```bash
Rscript scripts/run_correlations.R   --expr data/expression.csv   --viral data/viral_load.csv   --meta data/metadata.csv   --group_col serotype   --method pearson
```

## Output
- `outputs/correlation_by_group_wide.csv` with columns ordered:
  `r_<group>, pval_<group>, padj_<group>` for each group.
