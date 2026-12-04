# Multi-Species Ortholog Mapping Releases

These are versioned gene-level ortholog maps. They translate ten RefSeq annotations (eight aquaculture bivalves and two sea stars) to *Magallana gigas* (`GCF_963853765.1`, annotation `GCF_963853765.1-RS_2024_06`) GeneIDs. The current release is `orthofinder3.1.5_9bivalves_2asteroids_2026-12-04_v3`. It comes from one OrthoFinder 3.1.5 run over longest-isoform RefSeq proteomes of all eleven species.

## Files

- `mgigas_orthogroups_v3.tsv`: an orthogroup table anchored on *M. gigas* GeneIDs, with `25,426` indexed *M. gigas* genes across the 11 species.
- `<sp>_to_mgigas_orthofinder_v3.tsv`: one row per source gene. These tables are compatible with `aree.harmonize.identifiers.load_mapping`:

  | Table | Species | Assembly | Genes mapped |
  |---|---|---|---:|
  | `cvirg_to_mgigas_orthofinder_v3.tsv` | *Crassostrea virginica* | `GCF_053477285.1` | 23,204 |
  | `medul_to_mgigas_orthofinder_v3.tsv` | *Mytilus edulis* | `GCF_963676685.1` | 20,797 |
  | `mgall_to_mgigas_orthofinder_v3.tsv` | *Mytilus galloprovincialis* | `GCF_965363235.1` | 18,134 |
  | `mcali_to_mgigas_orthofinder_v3.tsv` | *Mytilus californianus* | `GCF_021869535.1` | 17,194 |
  | `mtros_to_mgigas_orthofinder_v3.tsv` | *Mytilus trossulus* | `GCF_036588685.1` | 20,303 |
  | `mmerc_to_mgigas_orthofinder_v3.tsv` | *Mercenaria mercenaria* | `GCF_021730395.1` | 20,020 |
  | `rphil_to_mgigas_orthofinder_v3.tsv` | *Ruditapes philippinarum* | `GCF_026571515.1` | 21,599 |
  | `airra_to_mgigas_orthofinder_v3.tsv` | *Argopecten irradians* | `GCF_041381155.1` | 17,254 |
  | `aplan_to_mgigas_orthofinder_v3.tsv` | *Acanthaster planci* | `GCF_054643075.1` | 11,917 |
  | `aamur_to_mgigas_orthofinder_v3.tsv` | *Asterias amurensis* | `GCF_032118995.1` | 11,016 |

- `release_summary.tsv`: mapping counts per species, broken down by cardinality.
- `proteome_manifest.tsv`: the input checksums for the OrthoFinder FASTA files, one row per species. It gives the RefSeq `protein.faa` and `feature_table.txt` md5s, the number of genes kept and the md5 of each staged FASTA.

The bay scallop map is the route by which the Chilean scallop records (`APUR_*`, cross-mapped to *A. irradians*) reach *M. gigas* GeneIDs.

## Cardinality Rules

Every `feature_id_original` appears at most once in each pairwise release table:
- `1:1` (`one-to-one ortholog`): a single source gene and a single *M. gigas* target gene.
- `M:1` (`many-to-one ortholog`): multiple source co-orthologs that map to one *M. gigas* gene.
- `1:M` (`one-to-many ortholog`): one source gene that maps to multiple *M. gigas* co-orthologs. `feature_id_standardized` takes the lowest numeric *M. gigas* GeneID, and `candidate_mgigas_gene_ids` keeps all targets.
- `M:N` (`inferred`): multiple source genes and multiple *M. gigas* co-orthologs. These rows are tagged `inferred` and record all candidate *M. gigas* GeneIDs.

`orthogroup_single_copy_all_species` flags orthogroups that are single-copy in all eleven species (`3,273` orthogroups, against `3,491` across v2's ten). The flag does not change the cardinality labels, which come from the pairwise OrthoFinder orthologue tables.

Because `M:1` and `M:N` rows send several source genes to one *M. gigas* GeneID, a harmonized study mapped through these tables can carry more than one row per standardized feature.

## How the release was built

1. Stage the proteomes. `scripts/prepare_orthofinder_proteomes.py --output-dir proteomes --download-dir <cache>` downloads each catalog species' RefSeq `protein.faa` and `feature_table.txt` and verifies their md5s. It keeps the longest protein per NCBI GeneID, breaking ties by the lowest protein accession. It writes `<species_code>.fa` with the bare GeneID as each header. For this release, `--species` named the ten codes above plus `mgigas`. The ten FASTA files shared with v2 are byte-identical to v2's (same md5s in `proteome_manifest.tsv`); `airra.fa` holds 25,634 genes.
2. Run OrthoFinder from the directory that holds `proteomes/`: `orthofinder -f proteomes -t 8 -a 4 -n 11sp`. The run used the defaults: DIAMOND search, MSA gene trees, and MCL inflation 1.2.
3. Build the maps: `scripts/build_multispecies_ortholog_maps.py --orthofinder-dir proteomes/OrthoFinder/Results_11sp --output-dir data/mappings/orthologs`.

Software: OrthoFinder 3.1.5 was installed from the GitHub release tarball `orthofinder-3.1.5.tar.gz`, sha256 `d292dc7ca650de6940996c980917f183366c873fe834cef81515f159e2a41bc5`. The other tools came from bioconda/conda-forge: DIAMOND 2.2.9, FAMSA 2.4.1, FastTree 2.2.0, VeryFastTree 4.0.5, MCL 22.282 and Python 3.11.18. The run took 2 h 2 min on 8 threads. OrthoFinder assigned 305,668 genes (95.9%) to 26,189 orthogroups, and 7,393 of those orthogroups contain all eleven species. STRIDE placed the root between the two sea stars and the bivalves, and the species tree puts *A. irradians* as sister to the two oysters.

## Changes from v2

v2 was `orthofinder3.1.5_8bivalves_2asteroids_2026-12-03_v2`, with the same species minus *Argopecten irradians*. For the nine partner species shared with v2:
- Map sizes change by -375 to +700 genes (-1.7% to +3.1%).
- 93-96% of genes in both releases keep the same *M. gigas* target.
- 99% of v2 one-to-one pairs keep the same target.

v1 (`orthofinder3.1.5_8bivalves_2026-11-26_v1`) held the eight bivalves only; v2 added the two sea stars.
