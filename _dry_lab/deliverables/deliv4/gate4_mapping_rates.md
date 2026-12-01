## Reference Choice Information:


### Analysis:

When mapping Diaemus youngi to Desmodus rotundus, the primary mapping rates for both runs sit around 94%, while the total mapped reads are approximately 96%. For closely related species,
the mapping rate makes sense since human beings and chimpanzees have an approximate 95% total gene similarity when including insertion-deletion mutations. We would expect the mapping
rates for Phyllostomus discolor and Artibeus jamaicensis to be less than the values determined for Desmodus and Diaemus. The most recent evolutionary divergence occurred between Desmodus 
and Diaemus 12-13 MYA, while the divergence between Desmodus and other leaf-nosed bat genera, Artibeus and Phyllostomus, likely occurred around 30 MYA [1, 2]. 

By examining the mapping statistics, the results appear to be both conservative and divergent to some extent. The median alignment fraction shows that ~99% of the Diaemus reads were able
to map to the Desmodus reference. However, there is a ~5% sequence difference, with some substitutions contributing to divergence. Despite the overall highly conserved mapping rates,
we do believe that the observed similarities should be interpreted with caution. Potential errors introduced during wet lab preparations to pipeline construction may skew the 
estimated sequence identities. The core of this analysis involves reads successfully mapped to reference regions, so this may bias observed similarities toward more conserved 
regions in the reference genome. 


### Detailed Mapping Statistics:

**This table was created for further analysis of the mapping results.**

| Metric | Run 1 | Run 2 |
|---|---:|---:|
| Total alignment records | 1,149,148 | 72,701 |
| Unmapped records | 46,843 | 2,865 |
| Primary mapped reads | 752,692 | 47,617 |
| Secondary mapped records | 346,833 | 21,989 |
| Supplementary mapped records | 2,780 | 230 |
| Primary mapping (% of records) | 94.14% | 94.33% |
| Primary reads with NM tag | 752,692 | 47,617 |
| Median identity (%) | 94.72% | 94.57% |
| Mean identity (%) | 93.94% | 93.70% |
| Identity 25th percentile (%) | 92.89% | 92.62% |
| Identity 75th percentile (%) | 96.15% | 96.06% |
| Median alignment fraction (%) | 99.06% | 99.01% |
| Mean alignment fraction (%) | 97.64% | 97.58% |
| Reads with alignment fraction ≥90% | 95.89% | 95.88% |
| Reads with alignment fraction ≥95% | 89.34% | 89.01% |
| Median mismatch rate (%) | 3.13% | 3.18% |
| Median insertion rate (%) | 0.83% | 0.89% |
| Median deletion rate (%) | 2.04% | 2.14% |
| Median read length (bp) | 683 | 727 |
| Median aligned query length (bp) | 663 | 711 |
| Median MAPQ | 60 | 60 |


### Citations:

1. Datzmann T, von Helversen O, Mayer F. Evolution of nectarivory in phyllostomid bats (Phyllostomidae Gray, 1825, Chiroptera: Mammalia). BMC Evol Biol. 2010 Jun 4;10:165. doi: 10.1186/1471-2148-10-165. PMID: 20525339; PMCID: PMC2901259.

2. Xu, Yiran & Li, Yingcan & Hu, Huiqiao & Jiao, Hengwu & Zhao, Huabin. (2024). Genomic and functional insights into dietary diversification in New World leaf‐nosed bats (Phyllostomidae). Journal of Systematics and Evolution. 62. 928-941. 10.1111/jse.13059. 
