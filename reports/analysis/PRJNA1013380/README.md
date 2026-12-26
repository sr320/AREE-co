# PRJNA1013380: Mediterranean mussel hepatopancreas after biodegradable and conventional microparticles

Limonta et al. 2024 (J Hazard Mater 468:133819), University of Siena. Mussels from La Spezia were fed 0.1 mg/L microparticles with their algal food for 21 days, 10 per 10 L aquarium and 5 aquaria per group. Each library is RNA pooled from 3 mussels of one aquarium, so the library is the tank. NovaSeq 6000, stranded 2 x 150 bp.

Seven records, each against the shared controls (dependence group `PRJNA1013380_siena_microparticles`):

| Record | Particles | Genes at FDR < 0.05 | Higher | Lower | 20 label shuffles | Paper's DEGs |
|---|---|---:|---:|---:|---|---:|
| `MGAL_MP_PCLI_RNASEQ_PRJNA1013380` | sea-incubated polycaprolactone | 941 | 743 | 198 | 5-60 (median 13) | 731 |
| `MGAL_MP_PCLV_RNASEQ_PRJNA1013380` | virgin polycaprolactone | 207 | 72 | 135 | 13-306 (median 37) | 183 |
| `MGAL_MP_PEI_RNASEQ_PRJNA1013380` | sea-incubated polyethylene | 112 | 57 | 55 | 8-174 (median 27) | 137 |
| `MGAL_MP_MBI_RNASEQ_PRJNA1013380` | sea-incubated Mater-Bi | 78 | 50 | 28 | 2-293 (median 19) | 102 |
| `MGAL_MP_PEV_RNASEQ_PRJNA1013380` | virgin polyethylene | 59 | 21 | 38 | 1-188 (median 29) | 108 |
| `MGAL_MP_CE_RNASEQ_PRJNA1013380` | virgin cellulose (natural-polymer control) | 39 | 16 | 23 | 1-234 (median 17) | 98 |
| `MGAL_MP_MBV_RNASEQ_PRJNA1013380` | virgin Mater-Bi | 18 | 11 | 7 | 8-435 (median 27) | 49 |

All fits are 5 v 5 tanks, `~ condition` (`scripts/run_mgal_toxicant_deseq2.sh`).

- **Agreement with the paper:** the ranking of polymers matches the authors' de novo assembly analysis. Incubated polycaprolactone is by far the strongest response, and Mater-Bi and cellulose the weakest.
- **Calibration:** only incubated polycaprolactone exceeds every shuffle; leave-one-out keeps 451-1,274 genes. The other six lie within the shuffle range, and virgin Mater-Bi falls below its median.
- **Outliers:** pcli_5, ce_3, mbi_5 and mbv_4 fail AREE's outlier rule within their group, and ctrl_2 fails it over all libraries in three fits (with pev_4 in one). None is left out; leave-one-out refits keep every significant gene's direction.
- **Identity:** expressed SNPs show 40 distinct pools (`genotype_check.txt`; closest pair 0.184 against 0.037 for one RNA twice).
- **Signal:** the incubated polycaprolactone increases are mostly uncharacterized genes, with cilia and dynein genes among the strongest.

Files: `salmon_qc.tsv`, `sensitivity.txt`, `genotype_check.txt`, `refseq_gene_annotations.tsv`.
