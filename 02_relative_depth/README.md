# Sex-specific relative read depth (Fig. 1b; Supplementary Fig. 2)

Male and female reads mapped competitively to the whole FC assembly, 10-kb depth with mosdepth, normalised by the k-mer homozygous peaks
(male 51-mer 374x, female 31-mer 245.5x base-coverage equivalent). Fig. 1b uses the male HiFi reads cut into 2 x 151-bp pseudo pairs and mapped with minibwa
like the female reads (`malesr`); Supplementary Fig. 2 uses the HiFi reads mapped with minimap2 to the one-arm Y.

| Step | File | Content |
|---|---|---|
| 1 | `01_map_male_hifi.sh` | minimap2 2.31 -ax map-hifi, competitive mapping; samtools 1.23.1; mosdepth 0.3.3 (defaults: no MAPQ filter, -F 1796), 10-kb windows. |
| 2 | `02_male_pseudo_pairs_minibwa.sh` | Male HiFi reads cut into 2 x 151-bp pseudo pairs with the female insert size (lib/hifi_to_pseudo_pe.py), mapped like the female reads. |
| 3 | `03_map_female_minibwa.sh` | Female pool (trimmed Illumina 2 x 151 bp, 417,872,514 reads) -> FC_final_ref.fa with minibwa 0.6-r416 (default preset). |
| 4 | `04_female_kmer_peak_meryl.sh` | Female 31-mer histogram (Meryl 1.4.2) -> homozygous peak 196.7 (parabolic fit) -> base-coverage equivalent 196.7 x 151 / 121 = 245.5x. |
| 5 | `05_male_female_relative_depth.ipynb` | Male : female relative depth in 10-kb windows |
| 6 | `06_suppfig2_relative_depth.ipynb` | Supplementary Fig. 2 - relative depth along the one-arm Y |

Helper / original files (`lib/`): `hifi_to_pseudo_pe.py`

## Outputs (executed notebooks)
Notebooks were executed with their outputs embedded (open them on GitHub to see printed summaries and figures inline): [`05_male_female_relative_depth.ipynb`](05_male_female_relative_depth.ipynb), [`06_suppfig2_relative_depth.ipynb`](06_suppfig2_relative_depth.ipynb).

### Figures

**Y_noleft_relative_depth_FC_kmer**

![Y_noleft_relative_depth_FC_kmer](figures/Y_noleft_relative_depth_FC_kmer.png)

### Tables

- [`Y_male_female_log10ratio_10kb_minibwa_malesr_kmer.norm.tsv`](tables/Y_male_female_log10ratio_10kb_minibwa_malesr_kmer.norm.tsv)
- [`Y_male_female_log10ratio_10kb_minibwa_malesr_kmer.tsv`](tables/Y_male_female_log10ratio_10kb_minibwa_malesr_kmer.tsv)
- [`Y_noleft_relative_depth_FC_kmer.tsv`](tables/Y_noleft_relative_depth_FC_kmer.tsv)
