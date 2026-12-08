# Source code: the palindromic Y chromosome of *Tribolium castaneum*

Code for the analyses in the manuscript (Beetle_Y_manuscriptV2), the supplementary figures (BeetleY_Supplementray_fig_v2) and Supplementary Tables S1–S13.
Each folder is one analysis. Inside it, files are numbered in run order:

* `*.sh` – commands for external software (assembly, mapping, variant calling, repeat annotation and so on), with the parameters used. Cluster logistics
  (job scheduling, file transfer) are removed.
* `*.ipynb` – the Python analyses as Jupyter notebooks. Each notebook contains the final analysis scripts verbatim, split into cells. The first code cell
  of every step sets the working directory, `sys.argv` and environment variables exactly as the step was run.
* `lib/` – helper scripts called by the `.sh` files, and original scripts kept for reference.
* `README.md` in each folder – the run order and what each file does.

## Folders

| Folder | Analysis |
|---|---|
| `01_Y_graph_identification` | Assembly graphs, Y-mers, Y-read scan, unitig Y-linkage levels, Y subgraph, male- vs female-specific 31-mers |
| `02_relative_depth` | Male / female mapping, 10-kb depth, relative depth and log2 male : female ratio |
| `03_Y_reconstruction` | GraphAligner read paths, telomeres (tidk), Y-read re-assembly, haplotig purging, FC reference |
| `04_repeat_annotation` | TRASH2, RepeatMasker satellite library, unified satellites, SAT310, EDTA and TE cleaning, satellite figures, cassettes |
| `05_gene_annotation` | RNA-seq trimming and alignment, EGAPx, cross-arm Liftoff |
| `06_structural_regions` | Self-alignment, arm-to-arm identity and strata, ModDotPlot, Fig. 1, half-vs-half synteny, border / middle spacers |
| `07_satellite_phylogeny` | Monomer projection, balanced alignments, FastTree, half-circle trees |
| `08_arm_dS` | Reciprocal-best-hit gene pairs, codeml dS and bootstrap |
| `09_assembly_dS_WGDI` | FC vs icTriCast1.1 Ks (WGDI) |
| `10_variant_calling` | Per-pool mapping, freebayes, cuteSV, SNP / SV sets, TCAST-associated SVs, Fig. 4 |
| `11_gene_conversion` | Collapsed reference, ASVs, detectability, tracts, null model, GC bias |
| `12_HVB_haplotypes` | Hypervariable blocks, local haplotypes, split unitigs |

## Figures and tables

| Item | Notebook / script (inputs come from earlier steps of the same or listed folders) |
|---|---|
| Fig. 1 | `06_structural_regions/05_fig1_overview.ipynb` (depth: `02_relative_depth/05`; genes: `05_gene_annotation`; TEs / satellites: `04_repeat_annotation`; ModDotPlot: `06/03_moddotplot.sh`) |
| Fig. 2a, 2c | `06_structural_regions/07_fig2a_c_half_synteny.ipynb` |
| Fig. 2b | `08_arm_dS/05_fig2b_dS.ipynb` |
| Fig. 3c–d | `11_gene_conversion/06_fig3_suppfig14_15.ipynb` (steps 03–05 first) |
| Fig. 4 | `10_variant_calling/06_fig4.ipynb` (04, 05 first) |
| Fig. 5a | `12_HVB_haplotypes/05_fig5a_block_identity.ipynb` |
| Fig. 5c–d | `12_HVB_haplotypes/06_local_haplotypes_fig5_suppfig18.ipynb` (panel d = IGV view of the pair BAMs written there) |
| Supp. Fig. 1 | `01_Y_graph_identification/04`–`06` (levels and colours; graphs drawn in BandageNG) |
| Supp. Fig. 2 | `02_relative_depth/06_suppfig2_relative_depth.ipynb` |
| Supp. Fig. 3 | BandageNG view of the Y subgraph; telomeres `03_Y_reconstruction/02_tidk_telomeres.sh` + `07_telomere_summary.ipynb` |
| Supp. Fig. 4 | `06_structural_regions/06_strata_boundary_suppfig4.ipynb` (public male: `06/04_public_male_snps.sh`) |
| Supp. Fig. 5 | `04_repeat_annotation/09_suppfig5_satellite_distribution.ipynb` |
| Supp. Figs 6, 9 | `04_repeat_annotation/10_cassettes_suppfig6_9.ipynb` |
| Supp. Fig. 7 | `04_repeat_annotation/11_suppfig7_spacer_rows.ipynb` |
| Supp. Fig. 8 | `07_satellite_phylogeny/04_suppfig8_trees.ipynb` |
| Supp. Fig. 10 | `09_assembly_dS_WGDI/03_ks_suppfig10.ipynb` |
| Supp. Fig. 11 | `06_structural_regions/08_border_spacers_suppfig11.ipynb` |
| Supp. Fig. 12 | `04_repeat_annotation/12_moddotplot_tcast_islands.sh` + `13_suppfig12_island_border_symmetry.ipynb` |
| Supp. Fig. 13 | `11_gene_conversion/04_ASVs_suppfig13.ipynb` |
| Supp. Figs 14–15 | `11_gene_conversion/06_fig3_suppfig14_15.ipynb` |
| Supp. Fig. 16 | `11_gene_conversion/07_null_model_suppfig16.ipynb` |
| Supp. Fig. 17 | `10_variant_calling/05_tcast_sv_suppfig17.ipynb` |
| Supp. Fig. 18 | `12_HVB_haplotypes/06_local_haplotypes_fig5_suppfig18.ipynb` |
| Supp. Figs 19–20 | `12_HVB_haplotypes/07_split_unitigs_suppfig19_20.ipynb` |
| Y-mer / female-mer counts (Results) | `01_Y_graph_identification/07_sex_specific_kmers.ipynb` |

## Software

| Software | Version |
|---|---|
| hifiasm | 0.25.0-r726 (patched copy for the Y-read scan: `01/lib/hifiasm_0.25.0_Trio.cpp`) |
| yak | 0.1-r76-dirty |
| Meryl | 1.4.2 |
| minimap2 | 2.31 (2.17-r941 for the female reads against the unitig graphs) |
| pbmm2 | 1.17.0 |
| minibwa | 0.6-r416 |
| samtools / bcftools | 1.23.1 (1.10 for the unitig-graph step) |
| mosdepth | 0.3.3 |
| GraphAligner | 1.0.17 |
| tidk | 0.2.41 |
| purge_haplotigs | 1.1.3 |
| TRASH2 | GitHub vlothec/TRASH_2, commit f290a5efe2341b5525711dcaabfbfc9087edf3cb |
| RepeatMasker | 4.1.7-p1 |
| EDTA | 2.3 |
| Trimmomatic | 0.39 (installed version; the logs do not print it) |
| HISAT2 | 2.2.1 |
| EGAPx | 1.0 |
| Liftoff | 1.6.3 |
| ModDotPlot | 1.0.0 |
| FastTree | 2.1.11 |
| BLAST+ | 2.14.1 |
| MAFFT | 7.526 (7.525 inside WGDI) |
| PAL2NAL | 14.1 |
| PAML (codeml, yn00) | 4.10.7 |
| DIAMOND | 2.1.10 |
| WGDI | 0.71 |
| freebayes | 1.3.2 |
| cuteSV | 2.1.3 |
| BandageNG | interactive visualisation (version to be added) |

Python 3.12 packages: see `environment/python_requirements.txt`.

## Notes

1. **Paths.** The scripts are kept verbatim and use the absolute paths of the original project (`PROJECT` in the first cell of each notebook). Steps marked
   *cluster* were run on the compute nodes under `/home/changfu/HIFI_DNA`. Data are not included.
2. **Executed notebooks.** The notebooks are stored with their outputs (printed summaries and figures) so they can be read on GitHub. Each folder holds
   the figures they produce as PNG files in `figures/` and the small result tables (<= 300 kB) in `tables/`; the folder README shows them. Steps that run on the
   compute cluster, and two local steps that write alignment files with external tools (`unitig_pair_igv_ga.py`, `block_unitig_pipeline2.py`), were not
   executed in this rendering and are marked in the notebook; the steps after them read their saved outputs. To rerun a notebook yourself, run its cells in
   order; most steps need the outputs of earlier steps or folders (see the table above).
3. **Reconstructed calls.** A few commands or arguments were not logged and are reconstructed from the analysis records, as stated in each file:
   - **Commands:** cross-arm Liftoff, the cuteSV loop (from the VCF headers), the Y self-alignment, the ModDotPlot runs, the blastp all-vs-all, FastTree for the balanced trees, and the male yak count.
   - **Arguments:** the paths passed to `sat_unify.py` and `te_clean.py`.
4. **Differences from the analysis records that matter for the Methods:**
   - **Fig. 1b:** the male reads are HiFi reads cut into 2 × 151-bp pseudo pairs and mapped with minibwa, like the female reads (`mf_ratio.py minibwa malesr kmer`).
   - **Female yak table:** the original Y-read scan used a female table that counted R2 only. `02_yak_kmer_counting.sh` gives the corrected whole-read command, used for the Y-mer counts.
   - **Arm re-assembly:** the FC hap1 / hap2 contigs come from the `--hom-cov 187` rerun (half of the 374× peak).
   - **Autosomal curation:** purge_haplotigs plus custom curation against icTriCast1.1; no RagTag run was found. `FC_final_ref.fa` is built from the FC primary contigs.
   - **Arm gene pairs:** the collinear chain was built with a custom script, not MCScanX.
   - **EGAPx RNA evidence:** the Y-aligned subset of the FC male and female RNA libraries (41% of the pairs from the female library).
5. **Not scripted:** BandageNG curation of the Y subgraph, IGV views (Fig. 5d, Supp. Fig. 14 layout) and final figure editing in Illustrator.

## Figure gallery
Figures produced by the executed notebooks (PNG renderings; each folder README shows them with its tables).

- **[01_Y_graph_identification](01_Y_graph_identification/README.md)**: [sex_specific_kmers_freq_FC](01_Y_graph_identification/figures/sex_specific_kmers_freq_FC.png)
- **[02_relative_depth](02_relative_depth/README.md)**: [Y_noleft_relative_depth_FC_kmer](02_relative_depth/figures/Y_noleft_relative_depth_FC_kmer.png)
- **[04_repeat_annotation](04_repeat_annotation/README.md)**: [TCAST_satellite_chrom_and_nearest](04_repeat_annotation/figures/TCAST_satellite_chrom_and_nearest.png), [Y_cassette_examples](04_repeat_annotation/figures/Y_cassette_examples.png), [Y_spacer_satellite_structure_v2](04_repeat_annotation/figures/Y_spacer_satellite_structure_v2.png), [border_mirror_scatter_moddot](04_repeat_annotation/figures/border_mirror_scatter_moddot.png), [cassette_bp_proportion](04_repeat_annotation/figures/cassette_bp_proportion.png), [cassette_class_comparison](04_repeat_annotation/figures/cassette_class_comparison.png), [tcast_density_islands](04_repeat_annotation/figures/tcast_density_islands.png)
- **[06_structural_regions](06_structural_regions/README.md)**: [Y_half_synteny_id90_nopad_merged](06_structural_regions/figures/Y_half_synteny_id90_nopad_merged.png), [Y_hap2_backbone_hap1.self_dotplot](06_structural_regions/figures/Y_hap2_backbone_hap1.self_dotplot.png), [Y_moddotplot_identity_density_70_100_theme](06_structural_regions/figures/Y_moddotplot_identity_density_70_100_theme.png), [Y_overview_v8_log2ratio_malePE_sym_theme](06_structural_regions/figures/Y_overview_v8_log2ratio_malePE_sym_theme.png), [Y_zone_violin_identity_test](06_structural_regions/figures/Y_zone_violin_identity_test.png), [Y_zone_violin_merged](06_structural_regions/figures/Y_zone_violin_merged.png), [border_spacer_compare_bothstrands](06_structural_regions/figures/border_spacer_compare_bothstrands.png), [moddot_isolation_profile](06_structural_regions/figures/moddot_isolation_profile.png), [stratum_multiscale_2kb1kb_maf_FC_NCBI_rightref](06_structural_regions/figures/stratum_multiscale_2kb1kb_maf_FC_NCBI_rightref.png), [stratum_multiscale_asm5_drop0_rightref](06_structural_regions/figures/stratum_multiscale_asm5_drop0_rightref.png)
- **[07_satellite_phylogeny](07_satellite_phylogeny/README.md)**: [tree_Cast7_balanced_half_circle_v2](07_satellite_phylogeny/figures/tree_Cast7_balanced_half_circle_v2.png), [tree_SAT310_balanced_half_circle_v2](07_satellite_phylogeny/figures/tree_SAT310_balanced_half_circle_v2.png), [tree_TCAST_Cast7_SAT310_balanced_half_circle_merged_noMiddleRing](07_satellite_phylogeny/figures/tree_TCAST_Cast7_SAT310_balanced_half_circle_merged_noMiddleRing.png), [tree_TCAST_balanced_half_circle_v2](07_satellite_phylogeny/figures/tree_TCAST_balanced_half_circle_v2.png)
- **[08_arm_dS](08_arm_dS/README.md)**: [Y_palindrome_dS_leftarm_bootstrap](08_arm_dS/figures/Y_palindrome_dS_leftarm_bootstrap.png)
- **[09_assembly_dS_WGDI](09_assembly_dS_WGDI/README.md)**: [Y_besthit_ks](09_assembly_dS_WGDI/figures/Y_besthit_ks.png), [ds_boxplot_1to1](09_assembly_dS_WGDI/figures/ds_boxplot_1to1.png), [ks_distributions](09_assembly_dS_WGDI/figures/ks_distributions.png)
- **[10_variant_calling](10_variant_calling/README.md)**: [Y_SV_tcast_by_lengthclass_spacer](10_variant_calling/figures/Y_SV_tcast_by_lengthclass_spacer.png), [Y_density_SVlength_combined](10_variant_calling/figures/Y_density_SVlength_combined.png), [Y_merged_pool_density_freebayes](10_variant_calling/figures/Y_merged_pool_density_freebayes.png)
- **[11_gene_conversion](11_gene_conversion/README.md)**: [gc_allele_bars_det80](11_gene_conversion/figures/gc_allele_bars_det80.png), [gc_bias](11_gene_conversion/figures/gc_bias.png), [gc_overview_det80](11_gene_conversion/figures/gc_overview_det80.png), [gc_panels_det80](11_gene_conversion/figures/gc_panels_det80.png), [maf_border_to_arm](11_gene_conversion/figures/maf_border_to_arm.png), [mutation_null](11_gene_conversion/figures/mutation_null.png), [mutation_null_conservative](11_gene_conversion/figures/mutation_null_conservative.png), [mutation_null_conservative_1x](11_gene_conversion/figures/mutation_null_conservative_1x.png)
- **[12_HVB_haplotypes](12_HVB_haplotypes/README.md)**: [Y_arcs_two_examples](12_HVB_haplotypes/figures/Y_arcs_two_examples.png), [Y_blocks_panel_a_v2](12_HVB_haplotypes/figures/Y_blocks_panel_a_v2.png), [Y_blocks_panel_a_v2_legend](12_HVB_haplotypes/figures/Y_blocks_panel_a_v2_legend.png), [block_identity_overview_arrow](12_HVB_haplotypes/figures/block_identity_overview_arrow.png), [hyperblocks_T15_saFilt](12_HVB_haplotypes/figures/hyperblocks_T15_saFilt.png), [split_utg_arcs](12_HVB_haplotypes/figures/split_utg_arcs.png), [split_utg_synteny](12_HVB_haplotypes/figures/split_utg_synteny.png), [unitig_identity_1kb_zoom](12_HVB_haplotypes/figures/unitig_identity_1kb_zoom.png), [unitig_identity_1kb_zoom_v2](12_HVB_haplotypes/figures/unitig_identity_1kb_zoom_v2.png)
