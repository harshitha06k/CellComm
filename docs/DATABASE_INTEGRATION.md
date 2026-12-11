# CellPhoneDB database integration

## Scope

Stage 3 integrates and validates the official **CellPhoneDB database v2.0.0** only. No interaction scoring, permutation testing, expression analysis, or biological findings are implemented here. The original ANN/CNN task remains separate and unchanged.

## Official source, version and relationship to newer releases

The official v2 data source is [`ventolab/cellphonedb-data`](https://github.com/ventolab/cellphonedb-data), pinned to tag `v2.0.0` and immutable commit `05d95adc6ebb3546f302c8ec422d1b86594cd8df`. The release is available as the v2.0.0 tag and includes the normalized SQLite database, release metadata, and four human-readable source tables. This is distinct from the archived CellPhoneDB software repository; that software loads the database as an input resource.

The downloaded files are in `Data/database/cellphonedb_v2/`. `provenance.json` records each file's source URL, byte size and SHA-256, the version, date copied into this workspace, citation, identifier conventions, and license status. The loader checks every checksum before reading any records.

The primary methods reference is Efremova et al., *CellPhoneDB: inferring cell-cell communication from combined expression of multi-subunit ligand-receptor complexes*, *Nature Protocols* 15, 1484–1506 (2020), [doi:10.1038/s41596-020-0292-x](https://www.nature.com/articles/s41596-020-0292-x). The CellPhoneDB site distinguishes its curated database from the analysis tool and lists v2 and subsequent database generations separately.

The official data repository currently lists v5.0.0 as its latest release. Its release notes report a changed resource with more manual curation, non-protein ligands, directionality/classification annotations, and an updated interaction set; v5 states compatibility with CellPhoneDB 5.0.0 or later. V5 was inspected as an optional newer version, but **not downloaded or substituted**. It must be installed under a separate version directory if added later.

## Files and schema

The v2.0.0 source includes:

| File/table | Purpose | Validated rows |
| --- | --- | ---: |
| `interaction_input.csv` | `id_cp_interaction`, `partner_a`, `partner_b`, optional protein display names, `annotation_strategy`, and `source` | 1,396 |
| `gene_input.csv` | `gene_name`, UniProt accession, HGNC symbol, Ensembl ID | 1,252 |
| `protein_input.csv` | UniProt-keyed protein names and curated flags/annotations | 978 |
| `complex_input.csv` | Complex name, UniProt subunit slots, receptor/secretion annotations, structural and curation notes | 112 |
| `cellphone.db` | Normalized SQLite representation of interactions, genes, proteins, complexes and partner relationships | 6 relational tables inspected |

The SQLite tables use integer primary keys and foreign-key-like identifiers:

- `interaction_table`: `id_interaction`, unique `id_cp_interaction`, `multidata_1_id`, `multidata_2_id`, `source`, `annotation_strategy` (1,396 rows).
- `multidata_table`: partner `name`, `is_complex`, receptor and other biological flags (1,090 rows).
- `protein_table`: protein records connected to `multidata_table` (978 rows).
- `gene_table`: `ensembl`, `gene_name`, nullable `hgnc_symbol`, and `protein_id` (1,252 rows).
- `complex_table`: complex metadata linked by `complex_multidata_id` (112 rows).
- `complex_composition_table`: complex-to-protein subunit links and `total_protein` stoichiometry/count (230 rows).

`interaction_input.csv` stores partner identifiers in `partner_a` and `partner_b`; it does not declare that A is always ligand or B always receptor. The loader preserves those partner fields and resolves receptor annotation from CellPhoneDB partner records where present. It does not infer ligand/receptor direction solely from column order.

The source tables are loaded into pandas DataFrames. Complex partner expansion is represented as a long `complex_subunits` DataFrame with complex, subunit slot, UniProt accession, gene/protein identifiers, and mapping status. The normalized SQLite interactions are loaded separately and checked against source interaction IDs and counts.

## Complexes and gene/protein mapping

Every v2 complex definition in `complex_input.csv` has multiple UniProt subunits: 106 dimers and 6 trimers. The SQLite release records 230 complex-to-subunit relations. The parser expands each `uniprot_N` slot and joins through the official v2 gene mapping. UniProt mappings that have multiple Ensembl records are preserved as multiple candidate rows instead of choosing arbitrarily. Missing mappings remain explicitly marked and cause strict loading to fail.

CellPhoneDB is a human interaction resource. Its gene table maps among `gene_name`, `hgnc_symbol`, Ensembl stable IDs, and UniProt; `hgnc_symbol` is nullable in the actual release (the IGF2/ENSG00000284779 record has no HGNC symbol). Ensembl is therefore the primary matching key. Expression IDs in this project use a composite format such as `TNMD_ENSG00000000005`; the mapper extracts the Ensembl stable ID and uses exact matching. If an expression identifier has only a symbol, exact `gene_name`/HGNC aliases are considered and ambiguous matches remain ambiguous. No fuzzy matching or gene aliases are invented.

The project matrix has 31,764 unique gene row identifiers. A one-pass, streaming identifier-only read of its first TSV column (no count values loaded or parsed) found 955 of 1,251 distinct CellPhoneDB v2 Ensembl IDs in the dataset: **76.34% of the v2 curated Ensembl mapping set**. Conversely, 955 of 31,764 dataset gene identifiers (3.01%) map to this v2 interaction-resource gene table; these two percentages have different denominators. All 955 matched identifiers were unambiguous by Ensembl. The other dataset genes are outside this curated v2 mapping set; this does not imply they are invalid genes. The identifier scan read the 4.13 GB TSV sequentially in 8.63 seconds in this environment, storing only gene IDs in memory; no expression analysis was performed.

## Validation performed

`load_cellphonedb_database()`:

1. Checks manifest presence, version pin, file sizes, and SHA-256 checksums.
2. Checks required table columns, nonempty identifiers, unique interaction IDs, and unique complex IDs. It allows blank HGNC symbols because that occurs in the official v2 data.
3. Parses and resolves complex definitions; strict mode rejects fewer than two subunits, gaps in subunit slots, or subunits with no gene mapping.
4. Runs SQLite `PRAGMA integrity_check`, checks the expected relational tables, records table columns, and joins interaction partner IDs to partner names.
5. Confirms the SQLite interaction count/ID set and complex count agree with the CSV inputs, and ensures every interaction partner resolves to a protein, complex, or gene alias.

Validation result for the pinned release: **1,396 interactions, 1,252 gene mapping rows, 978 proteins, 112 complexes, 230 complex-subunit relations, 112 multi-subunit complexes, and zero unresolved interaction-partner rows**. One alias (IGF2) has no HGNC symbol but has a valid Ensembl and UniProt mapping.

Tests load these real official files and check source/SQLite integration, record validation, duplicate IDs, missing partner identifiers, complex parsing, missing subunit mappings, and Ensembl/symbol mapping. Test-only malformed rows are made by modifying copied in-memory rows from the official release; they are not added to the database files.

## Licensing and redistribution

The official data repository and its v2 tag expose the database files, but the inspected data repository/tag does not include an explicit database-data license. The separate CellPhoneDB software project identifies its software license as MIT; that is not taken as permission for the database contents or upstream resources. Consequently, redistribution permission for the v2 data is **not verified**. The files are retained locally in the requested version directory for this project, but this integration does not claim they may be redistributed in a public repository or application. Permission should be clarified with the rights holder before publishing the database files or a derivative bundle. `provenance.json` records this status explicitly.

The source material notes data from multiple upstream resources and manual curation. The v2 files preserve the source/annotation fields but do not resolve the license terms of every upstream component; their individual terms are not inferred from the CellPhoneDB software license.

## Reproduction

From the project root, load and validate the local v2 resource:

```python
from src.ligand_receptor.database_loader import load_cellphonedb_database

database = load_cellphonedb_database("Data/database/cellphonedb_v2")
print(database.validation)
print(database.interactions.head())
print(database.complex_subunits.head())
```

Do not use this stage's tables to report expressed, significant, or predicted biological interactions. Stage 3 ends at database integration and validation.

## Sources

- [Official CellPhoneDB data repository](https://github.com/ventolab/cellphonedb-data)
- [Official v2.0.0 release/tag](https://github.com/ventolab/cellphonedb-data/tree/v2.0.0)
- [Official v2.0.0 release list](https://github.com/ventolab/cellphonedb-data/releases)
- [Official CellPhoneDB database design documentation](https://cellphonedb.readthedocs.io/en/stable/RESULTS-DOCUMENTATION.html)
- [Official CellPhoneDB v2.0 methods paper](https://www.nature.com/articles/s41596-020-0292-x)
- [Official CellPhoneDB v5.0.0 release](https://github.com/ventolab/cellphonedb-data/releases/tag/v5.0.0)
