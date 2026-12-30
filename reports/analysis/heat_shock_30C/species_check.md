# Species check for PRJNA954971

**Result: passed.** All six libraries are mainly *M. galloprovincialis*, so the planned tests can go ahead. This was decided before any expression result was looked at.

Each library's first 200,000 forward reads (fewer for the two Vigo libraries), cut to 100 bases, were compared with four *Mytilus* mitochondrial references and with the RefSeq transcripts of *M. galloprovincialis* and *M. edulis*. Libraries of known species were run the same way. Numbers are in `species_check.tsv`.

| Libraries | Nuclear reads closer to *M. galloprovincialis*, of those closer to one species | Mitochondrial reads fitting *M. coruscus* best |
|---|---|---|
| Known *M. galloprovincialis*, Vigo, Spain (2) | 67.1-67.9% | 0% |
| **PRJNA954971 controls (3)** | **64.8-66.2%** | **0.01% or less** |
| **PRJNA954971 heated (3)** | **61.4-64.0%** | **0.01% or less** |
| Known *M. edulis*, Greenland (1) | 35.0% | 0% |

## Limits

- **Some mixed ancestry is possible.** The study's libraries sit slightly below the Vigo mussels, and each heated library is slightly below each control. Tissue (gill here, hemocytes at Vigo) and expression also move this number, so it cannot separate ancestry from the treatment itself.
- **Mitochondrial type differs between groups.** Two of three controls carry one type; the third control and all three heated libraries carry another. With three per group this can easily be chance, but the groups are not matched for it.
- **Mitochondria cannot separate these two species.** The known Vigo mussels also carry *M. edulis*-like mitochondria, so only the nuclear comparison is used for that.
- *M. coruscus* was tested with mitochondria only. The nuclear reads match *M. galloprovincialis* transcripts at 98.0-98.2%, against 98.8% for the Vigo mussels, so a small *M. coruscus* contribution is not excluded.

## How to rerun

`scripts/check_mytilus_species.py`, with the first reads kept in `PRJNA954971/subsample/` and mitochondrial genomes NC_024733.1, OR453541.1, OR453540.1 (*M. coruscus*), MF407671-MF407675 (*M. galloprovincialis*), MF407666-MF407668 (*M. edulis*), NC_007687.1, GU936626.1 and DQ198225.2 (*M. trossulus*). The Vigo reads are the first 123,339 forward reads of SRR7138623 and the first 138,743 of SRR7138621 (PRJNA466718), which is where the partial downloads ended. A third Vigo library (SRR7138622) failed to download and was not used.
