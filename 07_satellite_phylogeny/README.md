# Phylogenies of satellite monomers (Supplementary Fig. 8)

Reference-anchored projection of TCAST, Cast7 and SAT310 monomers (edlib 1.3.9), balanced tree input (identical rows collapsed; 300 distinct per chromosome
incl. Y + all Y border-spacer groups), FastTree 2.1.11 -nt -gtr -gamma, half-circle trees.

| Step | File | Content |
|---|---|---|
| 1 | `01_monomer_projection.ipynb` | Monomer projection onto the reference monomers |
| 2 | `02_tree_input.ipynb` | Balanced tree alignments |
| 3 | `03_fasttree.sh` | FastTree 2.1.11 (GTR + gamma) on the balanced alignments. |
| 4 | `04_suppfig8_trees.ipynb` | Supplementary Fig. 8 - half-circle trees |

## Outputs (executed notebooks)
Notebooks were executed with their outputs embedded (open them on GitHub to see printed summaries and figures inline): [`01_monomer_projection.ipynb`](01_monomer_projection.ipynb), [`02_tree_input.ipynb`](02_tree_input.ipynb), [`04_suppfig8_trees.ipynb`](04_suppfig8_trees.ipynb).

### Figures

**tree_Cast7_balanced_half_circle_v2**

![tree_Cast7_balanced_half_circle_v2](figures/tree_Cast7_balanced_half_circle_v2.png)

**tree_SAT310_balanced_half_circle_v2**

![tree_SAT310_balanced_half_circle_v2](figures/tree_SAT310_balanced_half_circle_v2.png)

**tree_TCAST_Cast7_SAT310_balanced_half_circle_merged_noMiddleRing**

![tree_TCAST_Cast7_SAT310_balanced_half_circle_merged_noMiddleRing](figures/tree_TCAST_Cast7_SAT310_balanced_half_circle_merged_noMiddleRing.png)

**tree_TCAST_balanced_half_circle_v2**

![tree_TCAST_balanced_half_circle_v2](figures/tree_TCAST_balanced_half_circle_v2.png)

### Tables

- [`tree_Cast7_balanced_v2.meta.tsv`](tables/tree_Cast7_balanced_v2.meta.tsv)
- [`tree_SAT310_balanced_v2.meta.tsv`](tables/tree_SAT310_balanced_v2.meta.tsv)
- [`tree_TCAST_balanced_v2.meta.tsv`](tables/tree_TCAST_balanced_v2.meta.tsv)
