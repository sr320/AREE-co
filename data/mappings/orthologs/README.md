# Multi-Species Ortholog Mapping Releases

These are versioned gene-level ortholog maps. They translate eleven annotations (eight aquaculture bivalves and three sea stars) to *Magallana gigas* (`GCF_963853765.1`, annotation `GCF_963853765.1-RS_2024_06`) GeneIDs. Ten are RefSeq annotations; the eleventh, *Pisaster ochraceus*, uses the authors' AUGUSTUS gene models on GenBank assembly `GCA_010994315.2`. The current release is `orthofinder3.1.5_9bivalves_3asteroids_2026-12-08_v4`. It comes from one OrthoFinder 3.1.5 run over the longest-isoform proteomes of all twelve species.

## Files

- `mgigas_orthogroups_v4.tsv`: an orthogroup table anchored on *M. gigas* GeneIDs, with `25,434` indexed *M. gigas* genes across the 12 species.
- `<sp>_to_mgigas_orthofinder_v4.tsv`: one row per source gene. These tables are compatible with `aree.harmonize.identifiers.load_mapping`:

  | Table | Species | Assembly | Genes mapped |
  |---|---|---|---:|
  | `cvirg_to_mgigas_orthofinder_v4.tsv` | *Crassostrea virginica* | `GCF_053477285.1` | 23,067 |
  | `medul_to_mgigas_orthofinder_v4.tsv` | *Mytilus edulis* | `GCF_963676685.1` | 20,553 |
  | `mgall_to_mgigas_orthofinder_v4.tsv` | *Mytilus galloprovincialis* | `GCF_965363235.1` | 17,930 |
  | `mcali_to_mgigas_orthofinder_v4.tsv` | *Mytilus californianus* | `GCF_021869535.1` | 17,041 |
  | `mtros_to_mgigas_orthofinder_v4.tsv` | *Mytilus trossulus* | `GCF_036588685.1` | 20,019 |
  | `mmerc_to_mgigas_orthofinder_v4.tsv` | *Mercenaria mercenaria* | `GCF_021730395.1` | 19,875 |
  | `rphil_to_mgigas_orthofinder_v4.tsv` | *Ruditapes philippinarum* | `GCF_026571515.1` | 21,785 |
  | `airra_to_mgigas_orthofinder_v4.tsv` | *Argopecten irradians* | `GCF_041381155.1` | 17,187 |
  | `aplan_to_mgigas_orthofinder_v4.tsv` | *Acanthaster planci* | `GCF_054643075.1` | 11,855 |
  | `aamur_to_mgigas_orthofinder_v4.tsv` | *Asterias amurensis* | `GCF_032118995.1` | 11,147 |
  | `poch_to_mgigas_orthofinder_v4.tsv` | *Pisaster ochraceus* | `GCA_010994315.2` (Dryad doi:10.6071/M3ND50 models) | 11,732 |

- `release_summary.tsv`: mapping counts per species, broken down by cardinality.
- `proteome_manifest.tsv`: the input checksums for the OrthoFinder FASTA files, one row per species. It gives the RefSeq `protein.faa` and `feature_table.txt` md5s, the number of genes kept and the md5 of each staged FASTA. The *P. ochraceus* row has no RefSeq files: its `protein_faa_md5` and `fasta_md5` are both the md5 of `proteins_longest.fa` from `scripts/prepare_poch_augustus_reference.py`, and its gene IDs are `POCH_M3ND50_g<N>`.

The bay scallop map is the route by which the Chilean scallop records (`APUR_*`, cross-mapped to *A. irradians*) reach *M. gigas* GeneIDs.

## Cardinality Rules

Every `feature_id_original` appears at most once in each pairwise release table:
- `1:1` (`one-to-one ortholog`): a single source gene and a single *M. gigas* target gene.
- `M:1` (`many-to-one ortholog`): multiple source co-orthologs that map to one *M. gigas* gene.
- `1:M` (`one-to-many ortholog`): one source gene that maps to multiple *M. gigas* co-orthologs. `feature_id_standardized` takes the lowest numeric *M. gigas* GeneID, and `candidate_mgigas_gene_ids` keeps all targets.
- `M:N` (`inferred`): multiple source genes and multiple *M. gigas* co-orthologs. These rows are tagged `inferred` and record all candidate *M. gigas* GeneIDs.

`orthogroup_single_copy_all_species` flags orthogroups that are single-copy in all twelve species (`2,903` orthogroups, against `3,273` across v3's eleven). The flag does not change the cardinality labels, which come from the pairwise OrthoFinder orthologue tables.

Because `M:1` and `M:N` rows send several source genes to one *M. gigas* GeneID, a harmonized study mapped through these tables can carry more than one row per standardized feature.

## How the release was built

1. Stage the proteomes. `scripts/prepare_orthofinder_proteomes.py --output-dir proteomes --download-dir <cache>` downloads each catalog species' RefSeq `protein.faa` and `feature_table.txt` and verifies their md5s. It keeps the longest protein per NCBI GeneID, breaking ties by the lowest protein accession. It writes `<species_code>.fa` with the bare GeneID as each header. For this release, `--species` named the ten RefSeq codes above plus `mgigas`, and `--custom-proteome poch=data/reference/GCA_010994315.2/proteins_longest.fa` added *P. ochraceus* (21,775 genes, one protein per gene). The eleven RefSeq FASTA files are byte-identical to v3's (same md5s in `proteome_manifest.tsv`).
2. Run OrthoFinder from the directory that holds `proteomes/`: `orthofinder -f proteomes -t 8 -a 4 -n 12sp`. The run used the defaults: DIAMOND search, MSA gene trees, and MCL inflation 1.2.
3. Build the maps: `scripts/build_multispecies_ortholog_maps.py --orthofinder-dir proteomes/OrthoFinder/Results_12sp --output-dir data/mappings/orthologs`.

Software: OrthoFinder 3.1.5 was installed from the GitHub release tarball `orthofinder-3.1.5.tar.gz`, sha256 `d292dc7ca650de6940996c980917f183366c873fe834cef81515f159e2a41bc5`. The other tools came from bioconda/conda-forge: DIAMOND 2.2.9, FAMSA 2.4.1, FastTree 2.2.0, VeryFastTree 4.0.5, MCL 22.282 and Python 3.11.18. The run took 2 h 14 min on 8 threads (Apple silicon, osx-arm64). OrthoFinder assigned 324,677 genes (95.4%) to 26,562 orthogroups, and 7,206 of those orthogroups contain all twelve species. STRIDE placed the root between the three sea stars and the bivalves. The species tree puts *P. ochraceus* as sister to *A. amurensis* (both Forcipulatida), with *A. planci* (Valvatida) outside them, and keeps *A. irradians* as sister to the two oysters.

## Changes from v3

v3 was `orthofinder3.1.5_9bivalves_2asteroids_2026-12-04_v3`, with the same species minus *Pisaster ochraceus*. For the ten partner species shared with v3:
- Map sizes change by -284 to +186 genes (-1.4% to +1.2%).
- 94-97% of genes in both releases keep the same *M. gigas* target.
- 98-99% of v3 one-to-one pairs keep the same target.

The seven records harmonized through v3 unique-target maps (five `APLA_*`, two `APUR_*`) were re-harmonized through the v4 maps. Their rows and effect sizes are unchanged; each translates 0.3-1.4% fewer genes to *M. gigas*, and 99% of the genes translated in both releases keep the same target.

v2 (`orthofinder3.1.5_8bivalves_2asteroids_2026-12-03_v2`) lacked *A. irradians*, which v3 added. v1 (`orthofinder3.1.5_8bivalves_2026-11-26_v1`) held the eight bivalves only; v2 added the two RefSeq sea stars.
