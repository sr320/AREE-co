# Adding Species and Handling Genome Versions

To add a species:

1. Add species-specific genome and annotation metadata to study YAML files.
2. Add identifier maps under `data/mappings/`.
3. Preserve original locus, transcript, protein, and metabolite identifiers.
4. Add ortholog links only when confidence can be documented.
5. Record mapping confidence for every mapped feature.

Genome-version changes should be treated as provenance events. Do not overwrite historical standardized identifiers without recording the mapping release.

## Pacific oyster reference used by the first real-study intake

Mapping release `cgigas_cgi_to_ncbi_gene_rs2024_06_v1` translates selected
oyster_v9 (`GCA_000297895.1`) features to NCBI Gene IDs confirmed in RefSeq
assembly `GCF_963853765.1`, annotation `RS_2024_06`. The release table and its
method, source checksums, thresholds, and unresolved cases are stored together
under `data/mappings/`.

## Versioned Multi-Species Bivalve Reference Catalog & Ortholog Releases

Eleven RefSeq assemblies (nine bivalves and two sea stars) are cataloged in `config/references.yaml` and fetched/verified via `aree fetch-reference` (and Nextflow module `modules/fetch_reference.nf`):

| Code | Species | Assembly | Annotation Release | TaxID |
| :--- | :--- | :--- | :--- | :--- |
| `mgigas` | *Magallana gigas* (*Crassostrea gigas*) | `GCF_963853765.1` | `GCF_963853765.1-RS_2024_06` | 29159 |
| `cvirg` | *Crassostrea virginica* | `GCF_053477285.1` | `GCF_053477285.1-RS_2025_12` | 6565 |
| `medul` | *Mytilus edulis* | `GCF_963676685.1` | `GCF_963676685.1-RS_2025_02` | 6550 |
| `mgall` | *Mytilus galloprovincialis* | `GCF_965363235.1` | `GCF_965363235.1-RS_2025_08` | 29158 |
| `mcali` | *Mytilus californianus* | `GCF_021869535.1` | `NCBI Mytilus californianus Annotation Release 100` | 6549 |
| `mtros` | *Mytilus trossulus* | `GCF_036588685.1` | `GCF_036588685.1-RS_2024_02` | 6551 |
| `mmerc` | *Mercenaria mercenaria* | `GCF_021730395.1` | `GCF_021730395.1-RS_2023_01` | 6596 |
| `rphil` | *Ruditapes philippinarum* | `GCF_026571515.1` | `GCF_026571515.1-RS_2023_10` | 129788 |
| `airra` | *Argopecten irradians* (bay scallop) | `GCF_041381155.1` | `GCF_041381155.1-RS_2024_10` | 31199 |
| `aplan` | *Acanthaster planci* (crown-of-thorns starfish; *A.* cf. *solaris*) | `GCF_054643075.1` | `GCF_054643075.1-RS_2026_08` | 133434 |
| `aamur` | *Asterias amurensis* | `GCF_032118995.1` | `GCF_032118995.1-RS_2025_03` | 7602 |

The two sea star references support the registered Asteroidea records (`APLA_*`, `AAMU_*`), and both are in the ortholog release (v2 onward), so their gene IDs map to *Magallana gigas*. Expect sparser maps than for bivalves: about 11,000-12,000 genes per sea star map, against 17,000-23,000 per bivalve. The other registered sea stars (*Pycnopodia helianthoides* `GCA_032158295.1`, *Pisaster ochraceus* `GCA_010994315.2`, *Patiria pectinifera* `GCA_029964075.1`) have GenBank assemblies without NCBI annotation, so they are not in the RefSeq catalog.

*Pisaster ochraceus* (`POCH_*`) uses the authors' own gene models instead. Ruiz-Ramos et al. (2020, *Mol Ecol*, doi:10.1111/mec.15386) annotated `GCA_010994315.2` with BRAKER and deposited the AUGUSTUS models on Dryad (doi:10.6071/M3ND50, `augustus.hints.gff3`, sha-256 `f4dd361c…072e`; 21,777 genes, 23,951 transcripts). Dryad's file API needs a token, so the GFF is downloaded by hand from the dataset page and passed to `scripts/prepare_poch_augustus_reference.py --gff`. The script renames the HiRise scaffold names (`Sc28pcJ_*`) to GenBank accessions from the assembly report and checks every model by translating it. Twelve chromosomes translate cleanly as deposited. Chromosome XII (`CM021537.1`) does not: 1,350 of its 1,386 transcripts have internal stops, because v2 is missing 530 bp at the start of XII relative to the sequence that was annotated. A uniform -530 bp shift restores it (1,369 of 1,387 clean in every 2 Mb window), and the two genes that then fall off the chromosome ends (g7660, g8980) are dropped. After the lift, 207 of 23,949 transcripts (0.9%) carry an internal stop. AUGUSTUS models have no UTRs, so transcripts are spliced CDSs and the genome serves as Salmon decoys; expect lower mapping rates than against RefSeq transcripts with UTRs. Gene IDs are `POCH_M3ND50_g<N>`. The script also writes `proteins_longest.fa`, which `scripts/prepare_orthofinder_proteomes.py --custom-proteome poch=<path>` stages for OrthoFinder. The v4 ortholog release includes it: `poch_to_mgigas_orthofinder_v4.tsv` maps 11,732 *P. ochraceus* genes to *M. gigas*. On the 20 PRJNA357374 tube-foot libraries (stranded, 2 x 75 bp), 20.4-23.5% of fragments map to the models and another 61-64% to the genome decoys, so most reads come from UTRs, introns or unannotated loci; 5-8 million fragments per library still reach the models. `POCH_HEAT_RNASEQ_PRJNA357374` is the first *P. ochraceus* record harmonized, through `poch_to_mgigas_orthofinder_v4_unique_targets.tsv` (7,388 genes), so a little under half of its genes translate. The rate depends on tissue: across the 50 PRJNA603587 wasting libraries (2 x 151 bp) the models take 10.6-18.0% of dermis, 19.1-24.4% of tube-foot and 23.2-39.5% of pyloric-caecum fragments. The study is split into one harmonized record per tissue (`POCH_SSWD_DERMIS_*`, `POCH_SSWD_PYLORIC_*`, `POCH_SSWD_TUBEFEET_*`), which share the dependence group `PRJNA603587_animals` and are not pooled, because each tissue has only two or three symptomatic animals. The 93 PRJNA934423 epidermal biopsies (Pespeni & Lloyd 2023; 2 x 101 bp) map at 1.2-17.7% (median 10.0%), close to dermis; three nearly empty or poorly correlated libraries are left out, and `POCH_SSWD_RNASEQ_PRJNA934423` compares wasting with asymptomatic biopsies within stars (`~ individual + condition`), with labels from the paper's Table S1 because the BioSamples carry none.

The bay scallop reference is a cross-species stand-in for the Chilean scallop *Argopecten purpuratus* (`APUR_*` records), which has no assembly in INSDC or RefSeq; the two species hybridize. On 500,000 read pairs of PRJNA891447 larval library F10_T0_1, Salmon 2.3.4 maps 50.4% to the *A. irradians* transcriptome (ISR library), rising only to 53.5-54.9% at `--minScoreFraction` 0.5-0.4, so the unmapped fraction is mostly reads without an annotated counterpart (larval gut microalgae, bacteria, rRNA, unannotated transcripts) rather than sequence divergence; 14,614 genes reach TPM >= 1 in that 1% subsample.

The giant mussel *Choromytilus chorus* (`CCHO_*`) has no assembly either, and a cross-genus stand-in does not work: one PRJNA743852 larval library maps at 1.7% to the *M. edulis* RefSeq transcripts. Its reference is instead the authors' transcriptome shotgun assembly `GJJD01.1` (98,794 contigs, 64.6% of that library's reads map). `scripts/prepare_ccho_tsa_reference.py` verifies the contigs and groups them into genes by their best DIAMOND blastx hit in the *M. edulis* proteome (`GCF_963676685.1`), writing `data/mappings/ccho_gjjd01_to_medul_diamond_v1.tsv` (29,366 contigs, 17,741 *M. edulis* genes, 13,329 of them in the v4 *M. edulis* map). Gene IDs are therefore *M. edulis* GeneIDs and would reach *M. gigas* through `medul_to_mgigas_orthofinder_v4.tsv`. The record itself is not harmonized, because its replicates are not independent (see the registry record).

OrthoFinder 3.1.5 pairwise ortholog maps (`orthofinder3.1.5_9bivalves_3asteroids_2026-12-08_v4`) linking eleven partner species (eight bivalves, including the bay scallop, and three sea stars, including *P. ochraceus* from its AUGUSTUS models) to *Magallana gigas* GeneIDs live under `data/mappings/orthologs/`. Proteomes are staged by `scripts/prepare_orthofinder_proteomes.py` and the maps rebuilt by `scripts/build_multispecies_ortholog_maps.py`. The bay scallop map (`airra_to_mgigas_orthofinder_v4.tsv`, 17,187 genes) is how the `APUR_*` records reach *M. gigas* GeneIDs; *A. purpuratus* genes without an *A. irradians* model, or without an oyster ortholog, stay unresolved. The three `APLA_COLDSTARV_*_RNASEQ_PRJNA1416491` tissue records are the first echinoderm evidence harmonized: they keep *A. planci* GeneIDs and reach *M. gigas* through `aplan_to_mgigas_orthofinder_v4_unique_targets.tsv` (7,278 one-to-one and unshared one-to-many orthologs), so a little under half of each record's genes translate. `APLA_CAPTIVITY_RNASEQ_PRJNA821257` (coelomocytes, captive against wild) and `APLA_STARVATION_RNASEQ_PRJNA868810` (stomach, starved against fed) use the same map; the captivity record is CEL-Seq2 3' tag data, quantified without length correction.
