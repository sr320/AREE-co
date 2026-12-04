# Multi-Species Ortholog Mapping Releases

These are versioned gene-level ortholog maps. They translate nine RefSeq annotations (seven aquaculture bivalves and two sea stars) to *Magallana gigas* (`GCF_963853765.1`, annotation `GCF_963853765.1-RS_2024_06`) GeneIDs. The current release is `orthofinder3.1.5_8bivalves_2asteroids_2026-12-03_v2`. It comes from one OrthoFinder 3.1.5 run over longest-isoform RefSeq proteomes of all ten species.

## Files

- `mgigas_orthogroups_v2.tsv`: an orthogroup table anchored on *M. gigas* GeneIDs, with `25,412` indexed *M. gigas* genes across the 10 species.
- `<sp>_to_mgigas_orthofinder_v2.tsv`: one row per source gene. These tables are compatible with `aree.harmonize.identifiers.load_mapping`:

  | Table | Species | Assembly | Genes mapped |
  |---|---|---|---:|
  | `cvirg_to_mgigas_orthofinder_v2.tsv` | *Crassostrea virginica* | `GCF_053477285.1` | 22,504 |
  | `medul_to_mgigas_orthofinder_v2.tsv` | *Mytilus edulis* | `GCF_963676685.1` | 20,735 |
  | `mgall_to_mgigas_orthofinder_v2.tsv` | *Mytilus galloprovincialis* | `GCF_965363235.1` | 18,105 |
  | `mcali_to_mgigas_orthofinder_v2.tsv` | *Mytilus californianus* | `GCF_021869535.1` | 17,213 |
  | `mtros_to_mgigas_orthofinder_v2.tsv` | *Mytilus trossulus* | `GCF_036588685.1` | 20,088 |
  | `mmerc_to_mgigas_orthofinder_v2.tsv` | *Mercenaria mercenaria* | `GCF_021730395.1` | 20,333 |
  | `rphil_to_mgigas_orthofinder_v2.tsv` | *Ruditapes philippinarum* | `GCF_026571515.1` | 21,974 |
  | `aplan_to_mgigas_orthofinder_v2.tsv` | *Acanthaster planci* | `GCF_054643075.1` | 11,788 |
  | `aamur_to_mgigas_orthofinder_v2.tsv` | *Asterias amurensis* | `GCF_032118995.1` | 10,960 |

- `release_summary.tsv`: mapping counts per species, broken down by cardinality.
- `proteome_manifest.tsv`: the input checksums for the OrthoFinder FASTA files, one row per species. It gives the RefSeq `protein.faa` and `feature_table.txt` md5s, the number of genes kept and the md5 of each staged FASTA.

The bay scallop reference (`airra`, `GCF_041381155.1`) was added to `config/references.yaml` after this release was run, so it is not in it.

## Cardinality Rules

Every `feature_id_original` appears at most once in each pairwise release table:
- `1:1` (`one-to-one ortholog`): a single source gene and a single *M. gigas* target gene.
- `M:1` (`many-to-one ortholog`): multiple source co-orthologs that map to one *M. gigas* gene.
- `1:M` (`one-to-many ortholog`): one source gene that maps to multiple *M. gigas* co-orthologs. `feature_id_standardized` takes the lowest numeric *M. gigas* GeneID, and `candidate_mgigas_gene_ids` keeps all targets.
- `M:N` (`inferred`): multiple source genes and multiple *M. gigas* co-orthologs. These rows are tagged `inferred` and record all candidate *M. gigas* GeneIDs.

`orthogroup_single_copy_all_species` flags orthogroups that are single-copy in all ten species (`3,491` orthogroups). This criterion is stricter than v1's eight-bivalve set (`5,292`), because the two sea stars must also be single-copy. The flag does not change the cardinality labels, which come from the pairwise OrthoFinder orthologue tables.

## How the release was built

1. Stage the proteomes. `scripts/prepare_orthofinder_proteomes.py --output-dir proteomes --download-dir <cache>` downloads each catalog species' RefSeq `protein.faa` and `feature_table.txt` and verifies their md5s. It keeps the longest protein per NCBI GeneID, breaking ties by the lowest protein accession. It writes `<species_code>.fa` with the bare GeneID as each header. For this release, `--species` named the ten codes above.
2. Run OrthoFinder from the directory that holds `proteomes/`: `orthofinder -f proteomes -t 8 -a 4 -n 10sp`. The run used the defaults: DIAMOND search, MSA gene trees, and MCL inflation 1.2.
3. Build the maps: `scripts/build_multispecies_ortholog_maps.py --orthofinder-dir proteomes/OrthoFinder/Results_10sp --output-dir data/mappings/orthologs`.

Software: OrthoFinder 3.1.5 was installed from the GitHub release tarball `orthofinder-3.1.5.tar.gz`, sha256 `d292dc7ca650de6940996c980917f183366c873fe834cef81515f159e2a41bc5`. The other tools came from bioconda/conda-forge: DIAMOND 2.2.9, FAMSA 2.4.1, FastTree 2.2.0, VeryFastTree 4.0.5, MCL 22.282 and Python 3.11.18. The run took 3 h 24 min on 8 threads. OrthoFinder assigned 282,216 genes (96.3%) to 26,435 orthogroups, and 7,496 of those orthogroups contain all ten species. STRIDE placed the root between the two sea stars and the bivalves.

## Changes from v1

v1 was `orthofinder3.1.5_8bivalves_2026-11-26_v1`, with the eight bivalves only. v2 adds *Acanthaster planci* and *Asterias amurensis*. For the seven bivalves shared with v1:
- Each bivalve map gains 291-1,461 genes (1-8%).
- 90-92% of genes in both releases keep the same *M. gigas* target.
- 97-98% of v1 one-to-one pairs keep the same target.
- M:N (`inferred`) counts rise in every bivalve, by 392-882 genes.

The v1 column `orthogroup_single_copy_8sp` is now `orthogroup_single_copy_all_species`, and the summary column `single_copy_8sp_orthogroups` is now `single_copy_all_species_orthogroups`.
