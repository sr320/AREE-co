# Multi-Species Ortholog Mapping Releases

These are versioned gene-level ortholog maps. They translate sixteen annotations (ten bivalves, four sea stars, one copepod and one branchiopod) to *Magallana gigas* (`GCF_963853765.1`, annotation `GCF_963853765.1-RS_2024_06`) GeneIDs. Thirteen are RefSeq annotations, including the brine shrimp *Artemia franciscana* (`GCF_032884065.1`), the European flat oyster *Ostrea edulis* (`GCF_947568905.1`) and the rock oyster *Saccostrea cuccullata* (`GCF_032062105.1`). The three others use gene models on GenBank assemblies: the authors' AUGUSTUS models for *Pisaster ochraceus* (`GCA_010994315.2`) and *Pycnopodia helianthoides* (`GCA_032158295.1`), and the submitter annotation distributed with the sea louse *Caligus rogercresseyi* assembly (`GCA_013387185.1`). The current release is `orthofinder3.1.5_11bivalves_4asteroids_1copepod_1branchiopod_2026-12-15_v9`. It comes from OrthoFinder 3.1.5 over the longest-isoform proteomes of all seventeen species, adding *S. cuccullata* to the v8 all-against-all searches.

## Files

- `mgigas_orthogroups_v9.tsv.gz`: an orthogroup table anchored on *M. gigas* GeneIDs, with `25,589` indexed *M. gigas* genes across the 17 species. It is gzip-compressed (12.0 MB; 84 MB uncompressed, over GitHub's 50 MB warning) with no embedded timestamp, so a rebuild reproduces it byte for byte. `pandas.read_csv(path, sep="\t")`, R's `read.delim()` and `zcat` read it directly.
- `<sp>_to_mgigas_orthofinder_v9.tsv`: one row per source gene. These tables are compatible with `aree.harmonize.identifiers.load_mapping`:

  | Table | Species | Assembly | Genes mapped |
  |---|---|---|---:|
  | `cvirg_to_mgigas_orthofinder_v9.tsv` | *Crassostrea virginica* | `GCF_053477285.1` | 23,334 |
  | `medul_to_mgigas_orthofinder_v9.tsv` | *Mytilus edulis* | `GCF_963676685.1` | 20,475 |
  | `mgall_to_mgigas_orthofinder_v9.tsv` | *Mytilus galloprovincialis* | `GCF_965363235.1` | 17,975 |
  | `mcali_to_mgigas_orthofinder_v9.tsv` | *Mytilus californianus* | `GCF_021869535.1` | 16,966 |
  | `mtros_to_mgigas_orthofinder_v9.tsv` | *Mytilus trossulus* | `GCF_036588685.1` | 20,075 |
  | `mmerc_to_mgigas_orthofinder_v9.tsv` | *Mercenaria mercenaria* | `GCF_021730395.1` | 20,002 |
  | `rphil_to_mgigas_orthofinder_v9.tsv` | *Ruditapes philippinarum* | `GCF_026571515.1` | 21,900 |
  | `airra_to_mgigas_orthofinder_v9.tsv` | *Argopecten irradians* | `GCF_041381155.1` | 17,160 |
  | `aplan_to_mgigas_orthofinder_v9.tsv` | *Acanthaster planci* | `GCF_054643075.1` | 11,665 |
  | `aamur_to_mgigas_orthofinder_v9.tsv` | *Asterias amurensis* | `GCF_032118995.1` | 10,957 |
  | `poch_to_mgigas_orthofinder_v9.tsv` | *Pisaster ochraceus* | `GCA_010994315.2` (Dryad doi:10.6071/M3ND50 models) | 11,875 |
  | `phel_to_mgigas_orthofinder_v9.tsv` | *Pycnopodia helianthoides* | `GCA_032158295.1` (Dryad doi:10.5061/dryad.51c59zwfd models) | 12,202 |
  | `crog_to_mgigas_orthofinder_v9.tsv` | *Caligus rogercresseyi* | `GCA_013387185.1` (submitter annotation, `FKW44_` locus tags) | 4,057 |
  | `afran_to_mgigas_orthofinder_v9.tsv` | *Artemia franciscana* | `GCF_032884065.1` | 9,065 |
  | `oedul_to_mgigas_orthofinder_v9.tsv` | *Ostrea edulis* | `GCF_947568905.1` | 21,279 |
  | `scucc_to_mgigas_orthofinder_v9.tsv` | *Saccostrea cuccullata* | `GCF_032062105.1` | 29,596 |

- `poch_phel_rbh_diamond.tsv`: a direct gene pairing between the two sister sea stars, *P. ochraceus* and *P. helianthoides*, outside the OrthoFinder release. `scripts/build_poch_phel_rbh.py` runs DIAMOND 2.2.9 blastp (`--sensitive`) both ways between the two `proteins_longest.fa` files and keeps reciprocal best hits by bitscore with e-value <= 1e-10 and at least 50% query coverage: 11,960 one-to-one pairs, median 86.5% identity. Of the 5,646 *P. ochraceus* genes that are also single-copy in both species within an *M. gigas*-anchored v5 orthogroup (checked at v5), 99.7% get the same partner. It is used only by `scripts/compare_sswd_records.py`, not for harmonization.
- `release_summary.tsv`: mapping counts per species, broken down by cardinality.
- `proteome_manifest.tsv`: the input checksums for the OrthoFinder FASTA files, one row per species. It gives the RefSeq `protein.faa` and `feature_table.txt` md5s, the number of genes kept and the md5 of each staged FASTA. The *A. franciscana* row is a RefSeq proteome like the other catalog species. The *P. ochraceus*, *P. helianthoides* and *C. rogercresseyi* rows have no RefSeq files: their `protein_faa_md5` and `fasta_md5` are both the md5 of `proteins_longest.fa` from `scripts/prepare_poch_augustus_reference.py`, `scripts/prepare_phel_augustus_reference.py` and `scripts/prepare_crog_reference.py`, and their gene IDs are `POCH_M3ND50_g<N>`, `PHEL_51C59ZWFD_g<N>` and `FKW44_<NNNNNN>`.

The bay scallop map is the route by which the Chilean scallop records (`APUR_*`, cross-mapped to *A. irradians*) reach *M. gigas* GeneIDs. The copepod map is sparse (4,057 of 19,128 genes): the submitter models are fragmentary (median protein 94 aa) and copepods and bivalves diverged over 500 million years ago. The brine shrimp map covers 9,065 of 15,504 *A. franciscana* genes; its unique-target map (`data/mappings/afran_to_mgigas_orthofinder_v9_unique_targets.tsv`) keeps 4,595, the route by which the `AFRA_*` records reach *M. gigas*. The flat oyster map covers 21,279 of 27,763 *O. edulis* genes (13,257 one-to-one); its unique-target map (`data/mappings/oedul_to_mgigas_orthofinder_v9_unique_targets.tsv`) keeps 14,409. It is the route by which *Ostrea* records reach *M. gigas*: `OLUR_*` (*O. lurida*, no annotated genome) quantifies against the authors' de novo transcriptome, assigns contigs to *O. edulis* genes by DIAMOND (`data/mappings/olur_gse98355_to_oedul_diamond_v1.tsv`) and then translates through this map. The rock oyster map covers 29,596 of 42,945 *S. cuccullata* genes, but this annotation has far more genes than the other oysters and 11,249 of them share their *M. gigas* target with another *S. cuccullata* gene, so only 10,541 are one-to-one and the unique-target map (`data/mappings/scucc_to_mgigas_orthofinder_v9_unique_targets.tsv`) keeps 11,470. It is the route for `SGLO_*` (*Saccostrea glomerata*, no public gene models), which is quantified against *S. cuccullata* transcripts.

## Cardinality Rules

Every `feature_id_original` appears at most once in each pairwise release table:
- `1:1` (`one-to-one ortholog`): a single source gene and a single *M. gigas* target gene.
- `M:1` (`many-to-one ortholog`): multiple source co-orthologs that map to one *M. gigas* gene.
- `1:M` (`one-to-many ortholog`): one source gene that maps to multiple *M. gigas* co-orthologs. `feature_id_standardized` takes the lowest numeric *M. gigas* GeneID, and `candidate_mgigas_gene_ids` keeps all targets.
- `M:N` (`inferred`): multiple source genes and multiple *M. gigas* co-orthologs. These rows are tagged `inferred` and record all candidate *M. gigas* GeneIDs.

`orthogroup_single_copy_all_species` flags orthogroups that are single-copy in all seventeen species (`255` orthogroups, against `324` across v8's sixteen, `331` across v7's fifteen, `467` across v6's fourteen and `2,546` across v5's thirteen; the fragmentary copepod models are missing from or duplicated in most of them). The flag does not change the cardinality labels, which come from the pairwise OrthoFinder orthologue tables.

Because `M:1` and `M:N` rows send several source genes to one *M. gigas* GeneID, a harmonized study mapped through these tables can carry more than one row per standardized feature.

## How the release was built

1. Stage the proteomes. `scripts/prepare_orthofinder_proteomes.py --output-dir proteomes --download-dir <cache>` downloads each catalog species' RefSeq `protein.faa` and `feature_table.txt` and verifies their md5s. It keeps the longest protein per NCBI GeneID, breaking ties by the lowest protein accession. It writes `<species_code>.fa` with the bare GeneID as each header. For v6, `--species` named the ten RefSeq codes above plus `mgigas`, and `--custom-proteome` added *P. ochraceus* (`poch=data/reference/GCA_010994315.2/proteins_longest.fa`, 21,775 genes), *P. helianthoides* (`phel=data/reference/GCA_032158295.1/proteins_longest.fa`, 23,464 genes) and *C. rogercresseyi* (`crog=data/reference/GCA_013387185.1/proteins_longest.fa`, 19,128 genes). For v7, `--species afran` staged *A. franciscana* alone (`GCF_032884065.1-RS_2024_06`, 15,504 genes) into a separate `new_species/` directory. For v8, all sixteen were staged again in one directory (`--species` with `mgigas` and the twelve RefSeq codes above, plus the three `--custom-proteome` files), adding *O. edulis* (`GCF_947568905.1-RS_2023_05`, 27,763 genes); the fifteen older FASTA files have the same md5s as in v7. For v9, `--species scucc` staged *S. cuccullata* alone (`GCF_032062105.1-RS_2024_01`, 42,945 genes) into a separate `new_species/` directory.
2. Run OrthoFinder. v6 ran `orthofinder -f proteomes -t 8 -a 4 -n 14sp` from the directory that holds `proteomes/`, with the defaults: DIAMOND search, MSA gene trees, and MCL inflation 1.2. v7 added *A. franciscana* to a copy of that run's `WorkingDirectory` (`orthofinder -b <copy of Results_14sp/WorkingDirectory> -f new_species -t 8 -a 4 -n 15sp`). The v7 working directory was not kept, so v8 is a full run: `orthofinder -f proteomes -t 8 -a 4 -n 16sp`. v9 added *S. cuccullata* to a copy of the v8 `WorkingDirectory` (`orthofinder -b <copy of Results_16sp/WorkingDirectory> -f new_species -t 8 -a 4 -n 17sp`).
3. Build the maps: `scripts/build_multispecies_ortholog_maps.py --orthofinder-dir <...>/Results_17sp --output-dir data/mappings/orthologs`.

Software: OrthoFinder 3.1.5 was installed from the GitHub release tarball `orthofinder-3.1.5.tar.gz`, sha256 `d292dc7ca650de6940996c980917f183366c873fe834cef81515f159e2a41bc5`. The other tools came from bioconda/conda-forge: DIAMOND 2.2.9, FAMSA 2.4.1, FastTree 2.2.0, VeryFastTree 4.0.5, MCL 22.282 and Python 3.11.18. The incremental v9 run took 2 h 18 min on 8 threads (Apple silicon, osx-arm64; the full v8 run took 4 h 44 min). OrthoFinder assigned 445,736 genes (95.0%) to 25,976 orthogroups, and 1,948 of those orthogroups contain all seventeen species; 96.3% of *S. cuccullata* genes are assigned. STRIDE again placed the root on the copepod branch, with *A. franciscana* next. *S. cuccullata* is sister to *O. edulis*, and the pair is sister to *M. gigas* and *C. virginica*.

## Changes from v8

v8 was `orthofinder3.1.5_10bivalves_4asteroids_1copepod_1branchiopod_2026-12-15_v8`, with the same species minus *Saccostrea cuccullata*. For the fifteen partner species shared with v8:
- Map sizes change by -739 to +172 genes (-3.4% to +0.9%); *O. edulis* loses most.
- 96.0-98.9% of v8 one-to-one pairs keep the same *M. gigas* target (92.5% for the copepod).

The twenty-three records harmonized through v8 unique-target maps were re-harmonized through the v9 maps. Their rows and effect sizes are unchanged, and 97.6-99.3% of the genes translated in both releases keep the same target (95.0% for `CROG_*`). Translated genes change by -0.7% to +0.7%. The unique-target maps become *A. irradians* 10,746 (from 10,727), *A. planci* 7,061 (7,102), *P. ochraceus* 6,951 (6,986), *P. helianthoides* 6,596 (6,651), *C. rogercresseyi* 2,254 (2,235), *M. edulis* 10,587 (10,624), *M. galloprovincialis* 10,723 (10,736), *A. franciscana* 4,595 (4,611) and *O. edulis* 14,409 (14,343); the new *S. cuccullata* map keeps 11,470.

## Changes from v7

v7 was `orthofinder3.1.5_9bivalves_4asteroids_1copepod_1branchiopod_2026-12-14_v7`, with the same species minus *Ostrea edulis*. For the fourteen partner species shared with v7:
- Map sizes change by -543 to +32 genes (-2.4% to +0.3%); the two clams lose most (*M. mercenaria* -2.2%, *R. philippinarum* -2.4%).
- 92.3-95.1% of genes in both releases keep the same *M. gigas* target (93.0% for the copepod).
- 92.5-98.9% of v7 one-to-one pairs keep the same target (96.0-98.9% without the copepod). *C. virginica* gains one-to-one pairs (12,588 to 13,556), probably because a third oyster species helps resolve co-orthologs.

The twenty-two records harmonized through v7 unique-target maps (three `AFRA_*`, five `APLA_*`, two `APUR_*`, five `POCH_*`, three `PHEL_*`, two `MGAL_*`, and the `CROG_*` and `MEDU_*` records) were re-harmonized through the v8 maps at the time. Their rows and effect sizes are unchanged, and 97.3-99.3% of the genes translated in both releases keep the same target (94.6% for `CROG_*`). Translated genes change by -0.5% to +0.3%. The unique-target maps become *A. irradians* 10,727 (from 10,742), *A. planci* 7,102 (7,108), *P. ochraceus* 6,986 (7,007), *P. helianthoides* 6,651 (6,602), *C. rogercresseyi* 2,235 (2,230), *M. edulis* 10,624 (10,641), *M. galloprovincialis* 10,736 (10,768) and *A. franciscana* 4,611 (4,604); the new *O. edulis* map keeps 14,343.

## Changes from v6 to v7

v6 was `orthofinder3.1.5_9bivalves_4asteroids_1copepod_2026-12-11_v6`, with the same species minus *Artemia franciscana*. For the thirteen partner species shared with v6:
- Map sizes change by -60 to +504 genes (-0.5% to +2.3%).
- 92.0-98.3% of genes in both releases keep the same *M. gigas* target (94.5-98.3% without the copepod).
- 92.0-99.4% of v6 one-to-one pairs keep the same target (96.5-99.4% without the copepod).

The eighteen records harmonized through v6 unique-target maps (five `APLA_*`, two `APUR_*`, five `POCH_*`, three `PHEL_*`, and the `CROG_*`, `MEDU_*` and `MGAL_*` records) were re-harmonized through the v7 maps. Their rows and effect sizes are unchanged, and 98.5-99.7% of the genes translated in both releases keep the same target (94.5% for `CROG_*`). Translated genes change by -1.3% to +0.2%: the `MEDU_*`, `MGAL_*` and `APUR_*` records by under 0.3%, the `APLA_*` records by about 0.3%, the `PHEL_*` records by 0.7-0.9% and the `POCH_*` and `CROG_*` records by 0.8-1.3%. The unique-target maps become *A. irradians* 10,742 (from 10,756), *A. planci* 7,108 (7,125), *P. ochraceus* 7,007 (7,093), *P. helianthoides* 6,602 (6,680), *C. rogercresseyi* 2,230 (2,248), *M. edulis* 10,641 (unchanged) and *M. galloprovincialis* 10,768 (10,773); the new *A. franciscana* map keeps 4,604.

## Changes from v5 to v6

v5 was `orthofinder3.1.5_9bivalves_4asteroids_2026-12-09_v5`, with the same species minus *Caligus rogercresseyi*. For the twelve partner species shared with v5:
- Map sizes change by -99 to +372 genes (-0.9% to +1.7%).
- 94.5-98.3% of genes in both releases keep the same *M. gigas* target.
- 94.1-99.1% of v5 one-to-one pairs keep the same target (lowest for the two *Pisaster*-*Pycnopodia* sister sea stars).

The fifteen records harmonized through v5 unique-target maps (five `APLA_*`, two `APUR_*`, five `POCH_*`, three `PHEL_*`) were re-harmonized through the v6 maps at the time. Their rows and effect sizes are unchanged, and 97.0-98.8% of the genes translated in both releases keep the same target. The `APUR_*` records translate 0.4-0.6% fewer genes, the `APLA_*` records 2.0-2.1% fewer and the `POCH_*` and `PHEL_*` records 2.7-3.8% fewer, because the copepod splits some orthogroups and leaves more sea star genes sharing an *M. gigas* target. The unique-target maps shrink accordingly: *A. irradians* 10,804 to 10,756, *A. planci* 7,270 to 7,125, *P. ochraceus* 7,266 to 7,093 and *P. helianthoides* 6,869 to 6,680; the new *C. rogercresseyi* map keeps 2,248.

## Earlier releases

v5 (`orthofinder3.1.5_9bivalves_4asteroids_2026-12-09_v5`) added *P. helianthoides* to v4 (`orthofinder3.1.5_9bivalves_3asteroids_2026-12-08_v4`); for the eleven species shared with v4, 95-97.5% of genes kept their target. v3 (`orthofinder3.1.5_9bivalves_2asteroids_2026-12-04_v3`) lacked *P. ochraceus*, which v4 added. v2 (`orthofinder3.1.5_8bivalves_2asteroids_2026-12-03_v2`) lacked *A. irradians*, which v3 added. v1 (`orthofinder3.1.5_8bivalves_2026-11-26_v1`) held the eight bivalves only; v2 added the two RefSeq sea stars.
