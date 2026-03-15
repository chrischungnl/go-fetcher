# GO Fetcher

A Python tool for fetching and enriching Gene Ontology (GO) annotations for proteins
using UniProt accessions and/or PDB IDs. Supports both a graphical (GUI) and
command-line (CLI) interface.

---

## Features

- Fetch GO annotations from **QuickGO** (EBI) for UniProt accessions
- Optional **PDB enrichment** via the RCSB PDB GraphQL API
- Resolve **taxon names** from NCBI using Entrez
- **Ancestor (parent) expansion** of GO terms using the local GO DAG (go-basic.obo),
  downloaded automatically on first use via goatools
- **Wang semantic similarity / DAG distance** computation between child and parent terms
- Outputs two CSVs: a full annotations table and a per-protein summary
- GUI and CLI modes available from a single entry point

---

## Requirements

Python 3.8+ and the following packages:

```
requests
pandas
biopython
goatools
```

Install with:

```bash
pip install -r requirements.txt
```

---

## Usage

### Launch GUI (default)

```bash
python main.py
python main.py gui
```

### Run CLI

```bash
python main.py cli --file ids.txt --output-dir ./results
python main.py cli --ids P04637 Q9Y261 --output-name tp53_run
python main.py cli --file ids.txt --pdb-enrichment
python main.py cli --file ids.txt --fetch-parents
python main.py cli --file ids.txt --fetch-parents --compute-distance
python main.py cli --help
```

### CLI Arguments

| Argument | Short | Description |
|---|---|---|
| `--file FILE` | `-f` | Path to a .txt file with one ID per line |
| `--ids ID [ID ...]` | `-i` | One or more IDs provided directly |
| `--output-dir DIR` | `-o` | Output directory (default: current directory) |
| `--output-name NAME` | `-n` | Base name for output CSVs (default: `go_results`) |
| `--pdb-enrichment` | | Enable PDB GO enrichment via RCSB; allows PDB IDs in input |
| `--fetch-parents` | | Expand each GO term with all ancestor terms from the GO DAG |
| `--compute-distance` | | Compute Wang DAG distance for parent terms (requires `--fetch-parents`) |

---

## Input ID Formats

| Format | Example | Description |
|---|---|---|
| UniProt accession | `P04637` | Standard UniProt ID |
| PDB entry | `3JCM` | PDB code (requires `--pdb-enrichment`) |
| PDB + chain | `3JCM:B` | Specific chain within a PDB entry |
| PDB + chain + UniProt | `3JCM:B+Q12330` | PDB entry with an explicit UniProt mapping |

---

## Output

Two CSV files are written per run:

- `<name>_annotations.csv` — full GO annotation table with columns:
  `Queried_ID`, `UniProt_ID`, `Protein_Name`, `GO_ID`, `GO_Name`, `GO_Aspect`,
  `Source`, `Assigned_By`, `Reference`, `Taxon_ID`, `Taxon_Name`
  (+ `Term_Type` and `DAG_Distance` when `--fetch-parents` is used)

- `<name>_summary.csv` — per-protein counts of GO terms by aspect:
  `n_biological_process`, `n_molecular_function`, `n_cellular_component`, `n_total_GO_terms`

---

## Notes

- The `go-basic.obo` ontology file is downloaded automatically to the working directory
  on first use of `--fetch-parents`. Subsequent runs reuse the cached file.
- Entrez requires a valid email address. Update the `Entrez.email` field in `core.py`
  before use.
- API calls include polite rate-limiting delays to avoid overloading EBI and NCBI services.
