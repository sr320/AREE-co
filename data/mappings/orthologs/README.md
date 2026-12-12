# Multi-Species Ortholog Mapping Releases

These are versioned gene-level ortholog maps. They translate thirteen annotations (eight aquaculture bivalves, four sea stars and one copepod) to *Magallana gigas* (`GCF_963853765.1`, annotation `GCF_963853765.1-RS_2024_06`) GeneIDs. Ten are RefSeq annotations. The three others use gene models on GenBank assemblies: the authors' AUGUSTUS models for *Pisaster ochraceus* (`GCA_010994315.2`) and *Pycnopodia helianthoides* (`GCA_032158295.1`), and the submitter annotation distributed with the sea louse *Caligus rogercresseyi* assembly (`GCA_013387185.1`). The current release is `orthofinder3.1.5_9bivalves_4asteroids_1copepod_2026-12-11_v6`. It comes from one OrthoFinder 3.1.5 run over the longest-isoform proteomes of all fourteen species.

## Files

- `mgigas_orthogroups_v6.tsv.gz`: an orthogroup table anchored on *M. gigas* GeneIDs, with `25,486` indexed *M. gigas* genes across the 14 species. It is gzip-compressed (7.5 MB; 52 MB uncompressed, over GitHub's 50 MB warning) with no embedded timestamp, so a rebuild reproduces it byte for byte. `pandas.read_csv(path, sep="\t")`, R's `read.delim()` and `zcat` read it directly.
- `<sp>_to_mgigas_orthofinder_v6.tsv`: one row per source gene. These tables are compatible with `aree.harmonize.identifiers.load_mapping`:

  | Table | Species | Assembly | Genes mapped |
  |---|---|---|---:|
  | `cvirg_to_mgigas_orthofinder_v6.tsv` | *Crassostrea virginica* | `GCF_053477285.1` | 23,351 |
  | `medul_to_mgigas_orthofinder_v6.tsv` | *Mytilus edulis* | `GCF_963676685.1` | 20,813 |
  | `mgall_to_mgigas_orthofinder_v6.tsv` | *Mytilus galloprovincialis* | `GCF_965363235.1` | 18,086 |
  | `mcali_to_mgigas_orthofinder_v6.tsv` | *Mytilus californianus* | `GCF_021869535.1` | 17,180 |
  | `mtros_to_mgigas_orthofinder_v6.tsv` | *Mytilus trossulus* | `GCF_036588685.1` | 20,270 |
  | `mmerc_to_mgigas_orthofinder_v6.tsv` | *Mercenaria mercenaria* | `GCF_021730395.1` | 19,891 |
  | `rphil_to_mgigas_orthofinder_v6.tsv` | *Ruditapes philippinarum* | `GCF_026571515.1` | 21,848 |
  | `airra_to_mgigas_orthofinder_v6.tsv` | *Argopecten irradians* | `GCF_041381155.1` | 17,304 |
  | `aplan_to_mgigas_orthofinder_v6.tsv` | *Acanthaster planci* | `GCF_054643075.1` | 11,780 |
  | `aamur_to_mgigas_orthofinder_v6.tsv` | *Asterias amurensis* | `GCF_032118995.1` | 10,977 |
  | `poch_to_mgigas_orthofinder_v6.tsv` | *Pisaster ochraceus* | `GCA_010994315.2` (Dryad doi:10.6071/M3ND50 models) | 11,965 |
  | `phel_to_mgigas_orthofinder_v6.tsv` | *Pycnopodia helianthoides* | `GCA_032158295.1` (Dryad doi:10.5061/dryad.51c59zwfd models) | 12,386 |
  | `crog_to_mgigas_orthofinder_v6.tsv` | *Caligus rogercresseyi* | `GCA_013387185.1` (submitter annotation, `FKW44_` locus tags) | 4,076 |

- `poch_phel_rbh_diamond.tsv`: a direct gene pairing between the two sister sea stars, *P. ochraceus* and *P. helianthoides*, outside the OrthoFinder release. `scripts/build_poch_phel_rbh.py` runs DIAMOND 2.2.9 blastp (`--sensitive`) both ways between the two `proteins_longest.fa` files and keeps reciprocal best hits by bitscore with e-value <= 1e-10 and at least 50% query coverage: 11,960 one-to-one pairs, median 86.5% identity. Of the 5,646 *P. ochraceus* genes that are also single-copy in both species within an *M. gigas*-anchored v5 orthogroup, 99.7% get the same partner. It is used only by `scripts/compare_sswd_records.py`, not for harmonization.
- `release_summary.tsv`: mapping counts per species, broken down by cardinality.
- `proteome_manifest.tsv`: the input checksums for the OrthoFinder FASTA files, one row per species. It gives the RefSeq `protein.faa` and `feature_table.txt` md5s, the number of genes kept and the md5 of each staged FASTA. The *P. ochraceus*, *P. helianthoides* and *C. rogercresseyi* rows have no RefSeq files: their `protein_faa_md5` and `fasta_md5` are both the md5 of `proteins_longest.fa` from `scripts/prepare_poch_augustus_reference.py`, `scripts/prepare_phel_augustus_reference.py` and `scripts/prepare_crog_reference.py`, and their gene IDs are `POCH_M3ND50_g<N>`, `PHEL_51C59ZWFD_g<N>` and `FKW44_<NNNNNN>`.

The bay scallop map is the route by which the Chilean scallop records (`APUR_*`, cross-mapped to *A. irradians*) reach *M. gigas* GeneIDs. The copepod map is sparse (4,076 of 19,128 genes): the submitter models are fragmentary (median protein 94 aa) and copepods and bivalves diverged over 500 million years ago.

## Cardinality Rules

Every `feature_id_original` appears at most once in each pairwise release table:
- `1:1` (`one-to-one ortholog`): a single source gene and a single *M. gigas* target gene.
- `M:1` (`many-to-one ortholog`): multiple source co-orthologs that map to one *M. gigas* gene.
- `1:M` (`one-to-many ortholog`): one source gene that maps to multiple *M. gigas* co-orthologs. `feature_id_standardized` takes the lowest numeric *M. gigas* GeneID, and `candidate_mgigas_gene_ids` keeps all targets.
- `M:N` (`inferred`): multiple source genes and multiple *M. gigas* co-orthologs. These rows are tagged `inferred` and record all candidate *M. gigas* GeneIDs.

`orthogroup_single_copy_all_species` flags orthogroups that are single-copy in all fourteen species (`467` orthogroups, against `2,546` across v5's thirteen; the fragmentary copepod models are missing from or duplicated in most of them). The flag does not change the cardinality labels, which come from the pairwise OrthoFinder orthologue tables.

Because `M:1` and `M:N` rows send several source genes to one *M. gigas* GeneID, a harmonized study mapped through these tables can carry more than one row per standardized feature.

## How the release was built

1. Stage the proteomes. `scripts/prepare_orthofinder_proteomes.py --output-dir proteomes --download-dir <cache>` downloads each catalog species' RefSeq `protein.faa` and `feature_table.txt` and verifies their md5s. It keeps the longest protein per NCBI GeneID, breaking ties by the lowest protein accession. It writes `<species_code>.fa` with the bare GeneID as each header. For this release, `--species` named the ten RefSeq codes above plus `mgigas`, and `--custom-proteome` added *P. ochraceus* (`poch=data/reference/GCA_010994315.2/proteins_longest.fa`, 21,775 genes), *P. helianthoides* (`phel=data/reference/GCA_032158295.1/proteins_longest.fa`, 23,464 genes) and *C. rogercresseyi* (`crog=data/reference/GCA_013387185.1/proteins_longest.fa`, 19,128 genes). The thirteen older FASTA files are byte-identical to v5's (same md5s in `proteome_manifest.tsv`).
2. Run OrthoFinder from the directory that holds `proteomes/`: `orthofinder -f proteomes -t 8 -a 4 -n 14sp`. The run used the defaults: DIAMOND search, MSA gene trees, and MCL inflation 1.2.
3. Build the maps: `scripts/build_multispecies_ortholog_maps.py --orthofinder-dir proteomes/OrthoFinder/Results_14sp --output-dir data/mappings/orthologs`.

Software: OrthoFinder 3.1.5 was installed from the GitHub release tarball `orthofinder-3.1.5.tar.gz`, sha256 `d292dc7ca650de6940996c980917f183366c873fe834cef81515f159e2a41bc5`. The other tools came from bioconda/conda-forge: DIAMOND 2.2.9, FAMSA 2.4.1, FastTree 2.2.0, VeryFastTree 4.0.5, MCL 22.282 and Python 3.11.18. The run took 3 h 28 min on 8 threads (Apple silicon, osx-arm64). OrthoFinder assigned 361,692 genes (94.4%) to 25,189 orthogroups, and 2,162 of those orthogroups contain all fourteen species. STRIDE placed the root on the copepod branch; unrooted, the tree separates the sea stars from the bivalves with the copepod between them, which is consistent with the accepted grouping of copepods and bivalves as protostomes once the root is put on the sea star branch. Within the sea stars and bivalves the topology is unchanged from v5: *P. helianthoides* is sister to *P. ochraceus*, then *A. amurensis*, with *A. planci* outside them, and *A. irradians* is sister to the two oysters.

## Changes from v5

v5 was `orthofinder3.1.5_9bivalves_4asteroids_2026-12-09_v5`, with the same species minus *Caligus rogercresseyi*. For the twelve partner species shared with v5:
- Map sizes change by -99 to +372 genes (-0.9% to +1.7%).
- 94.5-98.3% of genes in both releases keep the same *M. gigas* target.
- 94.1-99.1% of v5 one-to-one pairs keep the same target (lowest for the two *Pisaster*-*Pycnopodia* sister sea stars).

The fifteen records harmonized through v5 unique-target maps (five `APLA_*`, two `APUR_*`, five `POCH_*`, three `PHEL_*`) were re-harmonized through the v6 maps. Their rows and effect sizes are unchanged, and 97.0-98.8% of the genes translated in both releases keep the same target. The `APUR_*` records translate 0.4-0.6% fewer genes, the `APLA_*` records 2.0-2.1% fewer and the `POCH_*` and `PHEL_*` records 2.7-3.8% fewer, because the copepod splits some orthogroups and leaves more sea star genes sharing an *M. gigas* target. The unique-target maps shrink accordingly: *A. irradians* 10,804 to 10,756, *A. planci* 7,270 to 7,125, *P. ochraceus* 7,266 to 7,093 and *P. helianthoides* 6,869 to 6,680; the new *C. rogercresseyi* map keeps 2,248.

## Earlier releases

v5 (`orthofinder3.1.5_9bivalves_4asteroids_2026-12-09_v5`) added *P. helianthoides* to v4 (`orthofinder3.1.5_9bivalves_3asteroids_2026-12-08_v4`); for the eleven species shared with v4, 95-97.5% of genes kept their target. v3 (`orthofinder3.1.5_9bivalves_2asteroids_2026-12-04_v3`) lacked *P. ochraceus*, which v4 added. v2 (`orthofinder3.1.5_8bivalves_2asteroids_2026-12-03_v2`) lacked *A. irradians*, which v3 added. v1 (`orthofinder3.1.5_8bivalves_2026-11-26_v1`) held the eight bivalves only; v2 added the two RefSeq sea stars.
