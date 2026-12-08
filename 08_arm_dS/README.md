# Synonymous divergence between palindrome arms (Fig. 2b; Table S9)

Reciprocal best blastp hits between arm genes kept in the single longest inverted collinear chain (custom, >= 5 consecutive genes; not MCScanX), MAFFT v7.526 ->
PAL2NAL v14.1 -> codeml (PAML 4.10.7), 1,000 codon-resampling bootstrap replicates.

| Step | File | Content |
|---|---|---|
| 1 | `01_blastp_all_vs_all.sh` | BLAST+ 2.14.1 all-vs-all of the arm proteins, tabular output (options beyond the defaults were not recorded). |
| 2 | `02_gene_pairs.ipynb` | Arm gene extraction, reciprocal-best-hit chain and codeml inputs (cluster) |
| 3 | `03_codeml_pair.sh` | One gene pair: MAFFT v7.526 protein alignment -> PAL2NAL v14.1 codon alignment (gapped codons removed) -> codeml (PAML 4.10.7) pairwise ML. |
| 4 | `04_bootstrap_dS.ipynb` | Bootstrap dS (1,000 codon-resampling replicates per pair; cluster) |
| 5 | `05_fig2b_dS.ipynb` | Fig. 2b - dS along the left arm with bootstrap CIs |

## Outputs (executed notebooks)
Notebooks were executed with their outputs embedded (open them on GitHub to see printed summaries and figures inline): [`02_gene_pairs.ipynb`](02_gene_pairs.ipynb), [`04_bootstrap_dS.ipynb`](04_bootstrap_dS.ipynb), [`05_fig2b_dS.ipynb`](05_fig2b_dS.ipynb).

### Figures

**Y_palindrome_dS_leftarm_bootstrap**

![Y_palindrome_dS_leftarm_bootstrap](figures/Y_palindrome_dS_leftarm_bootstrap.png)

### Tables

- [`results_rbh_dS_bootstrap.tsv`](tables/results_rbh_dS_bootstrap.tsv)
