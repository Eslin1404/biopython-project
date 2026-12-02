# Functional Sequence Characterization Pipeline

A Python/Biopython workflow for basic DNA or mRNA sequence quality control, forward-strand ORF prediction, protein translation, and optional NCBI BLASTp similarity search.

## What it does

1. Reads one or more nucleotide records from a FASTA file.
2. Normalizes RNA `U` to DNA `T` for codon analysis and checks IUPAC nucleotide symbols.
3. Reports sequence length, GC percentage, and A/C/G/T/N counts.
4. Searches the three forward reading frames for complete `ATG`-to-stop-codon ORFs and selects the longest predicted peptide.
5. Writes translated peptide sequences in FASTA format.
6. Optionally submits each peptide to NCBI BLASTp and reports accession, identity, query coverage, E-value, alignment length, and bit score.

> **Scientific limitation:** This is a basic ORF-prediction workflow, not a complete eukaryotic gene predictor. It searches only the three forward frames, assumes the standard genetic code and `ATG` start codons, and does not model splice sites, alternative genetic codes, UTRs, or transcript annotation. The longest complete ORF is a candidate, not proof of the true coding sequence. BLAST similarity supports a functional hypothesis; it does not experimentally validate function.

## Repository structure

```text
biopython-project/
├── analysis/
│   └── final_code.py
├── data/
│   ├── rat.fasta
│   └── protein.fasta
├── results/
│   ├── blast_result.xml
│   ├── functional_annotation.txt
│   └── qc_summary.txt
├── tests/
│   └── test_pipeline.py
├── requirements.txt
└── README.md
```

The program writes fresh output files into the selected output directory. Existing example result files in the repository are reference outputs and are not automatically overwritten unless the same output directory is used.

## Requirements

- Python 3.10 or later
- Biopython
- Internet access only when using NCBI BLASTp

Install dependencies:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

On Windows, activate the environment with `.venv\\Scripts\\activate`.

## Run the pipeline

From the repository root:

```bash
python analysis/final_code.py
```

By default, the input is `data/rat.fasta` and outputs are written to `results/`.

Specify another FASTA file or output directory:

```bash
python analysis/final_code.py --input data/rat.fasta --output-dir results
```

Run online BLASTp (this contacts NCBI and may take several minutes):

```bash
python analysis/final_code.py --blast --email your.email@example.com
```

Use an email address you control for NCBI identification; do not put private credentials or API keys in the repository. The `--blast` option is intentionally opt-in so routine local testing does not submit requests to NCBI.

Useful options:

- `--min-length 100`: minimum nucleotide length considered for ORF analysis.
- `--delay 10`: pause between BLAST submissions when multiple records are supplied.
- `--help`: display all command-line options.

## Run tests

```bash
python -m unittest discover -s tests -v
```

The tests exercise sequence normalization and ORF detection locally; they do not require an internet connection or a BLAST submission.

## Outputs

- `qc_summary.txt`: input IDs, descriptions, lengths, GC content, and nucleotide counts.
- `protein.fasta`: selected translated ORFs.
- `functional_annotation.txt`: ORF details and, when requested, top BLASTp matches.
- `<sequence_id>_blast.xml`: raw NCBI BLAST XML for each query submitted.

## Reproducibility and interpretation

Record the input accession/version, date of BLAST search, database, and any parameter changes when using the results in coursework or research. Review the alignment coverage and E-value alongside identity; do not assign a protein function based only on a high percentage identity over a short region.
