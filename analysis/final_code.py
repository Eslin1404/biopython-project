#!/usr/bin/env python3
"""Functional characterization of DNA/RNA FASTA sequences.

The pipeline performs sequence QC, complete forward-strand ORF discovery,
translation, optional NCBI BLASTp, and text report generation.
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

from Bio import SeqIO
from Bio.Blast import NCBIXML, NCBIWWW
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqUtils import gc_fraction

STOP_CODONS = {"TAA", "TAG", "TGA"}
START_CODON = "ATG"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Quality-check FASTA sequences, find ORFs, translate and optionally run BLASTp."
    )
    parser.add_argument("--input", type=Path, default=Path("data/rat.fasta"),
                        help="Input DNA/RNA FASTA file (default: data/rat.fasta)")
    parser.add_argument("--output-dir", type=Path, default=Path("results"),
                        help="Directory for generated files (default: results)")
    parser.add_argument("--blast", action="store_true",
                        help="Submit translated proteins to NCBI BLASTp (requires internet).")
    parser.add_argument("--email", default=None,
                        help="Contact email for NCBI usage identification (recommended).")
    parser.add_argument("--min-length", type=int, default=100,
                        help="Minimum nucleotide length for analysis (default: 100).")
    parser.add_argument("--delay", type=float, default=10.0,
                        help="Seconds to wait between BLAST submissions (default: 10).")
    return parser.parse_args()


def clean_sequence(sequence: Seq) -> Seq:
    """Normalize DNA/RNA symbols and reject characters outside IUPAC nucleotide codes."""
    text = str(sequence).upper().replace("U", "T").replace(" ", "").replace("\n", "")
    allowed = set("ACGTRYSWKMBDHVN")
    invalid = sorted(set(text) - allowed)
    if invalid:
        raise ValueError(f"Sequence contains unsupported characters: {', '.join(invalid)}")
    if not text:
        raise ValueError("Sequence is empty.")
    return Seq(text)


def find_complete_orfs(sequence: Seq) -> list[dict]:
    """Find complete ATG-to-stop ORFs in the three forward reading frames.

    Each start codon is paired with the first in-frame stop codon downstream.
    The input project uses a transcript/mRNA sequence, so reverse-complement
    frames are intentionally not searched.
    """
    dna = str(sequence).upper().replace("U", "T")
    found: list[dict] = []

    for frame in range(3):
        for start in range(frame, len(dna) - 2, 3):
            if dna[start:start + 3] != START_CODON:
                continue
            for stop in range(start + 3, len(dna) - 2, 3):
                if dna[stop:stop + 3] in STOP_CODONS:
                    coding_dna = dna[start:stop + 3]
                    protein = str(Seq(coding_dna).translate(to_stop=True))
                    found.append({
                        "frame": frame + 1,
                        "start": start + 1,
                        "end": stop + 3,
                        "nt_length_including_stop": len(coding_dna),
                        "protein": protein,
                    })
                    break

    return sorted(found, key=lambda item: len(item["protein"]), reverse=True)


def write_qc_report(records: list[SeqRecord], cleaned: list[Seq], output: Path) -> None:
    lines = ["SEQUENCE QUALITY CONTROL REPORT", "=" * 34, ""]
    for record, sequence in zip(records, cleaned):
        gc = gc_fraction(sequence) * 100
        counts = {base: str(sequence).count(base) for base in "ACGTN"}
        lines.extend([
            f"Sequence ID : {record.id}",
            f"Description : {record.description}",
            f"Length      : {len(sequence)} bp",
            f"GC content  : {gc:.2f}%",
            "Base counts : " + ", ".join(f"{base}={count}" for base, count in counts.items()),
            "",
        ])
    output.write_text("\n".join(lines), encoding="utf-8")


def run_blast(protein: SeqRecord, output_xml: Path, email: str | None) -> list[dict]:
    """Run NCBI BLASTp and return up to five top HSP summaries."""
    kwargs = {"program": "blastp", "database": "nr", "sequence": protein.seq}
    if email:
        kwargs["email"] = email

    result_handle = NCBIWWW.qblast(**kwargs)
    try:
        output_xml.write_text(result_handle.read(), encoding="utf-8")
    finally:
        result_handle.close()

    with output_xml.open(encoding="utf-8") as handle:
        blast_record = NCBIXML.read(handle)

    hits = []
    for alignment in blast_record.alignments:
        if not alignment.hsps:
            continue
        hsp = alignment.hsps[0]
        coverage = (
            (hsp.query_end - hsp.query_start + 1)
            / max(blast_record.query_length, 1) * 100
        )
        identity = hsp.identities / max(hsp.align_length, 1) * 100
        hits.append({
            "title": alignment.title,
            "accession": alignment.accession,
            "evalue": hsp.expect,
            "identity": identity,
            "coverage": coverage,
            "alignment_length": hsp.align_length,
            "bit_score": hsp.bits,
        })
        if len(hits) == 5:
            break
    return hits


def main() -> int:
    args = parse_args()
    if args.min_length < 1:
        print("Error: --min-length must be positive.", file=sys.stderr)
        return 2
    if not args.input.is_file():
        print(f"Error: input FASTA file not found: {args.input}", file=sys.stderr)
        return 2

    try:
        records = list(SeqIO.parse(args.input, "fasta"))
        if not records:
            raise ValueError("No FASTA records were found.")
        cleaned = [clean_sequence(record.seq) for record in records]
    except (ValueError, OSError) as error:
        print(f"Input error: {error}", file=sys.stderr)
        return 2

    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_qc_report(records, cleaned, args.output_dir / "qc_summary.txt")

    protein_records: list[SeqRecord] = []
    report_lines = [
        "FUNCTIONAL ANNOTATION REPORT",
        "=" * 50,
        "",
        "ORF prediction uses complete ATG-to-stop ORFs in the three forward frames.",
        "Protein function is inferred from sequence similarity, not experimentally validated.",
        "",
    ]

    for record, sequence in zip(records, cleaned):
        report_lines.extend([f"Input sequence: {record.id}", f"Length: {len(sequence)} bp"])
        if len(sequence) < args.min_length:
            report_lines.extend([f"Skipped: shorter than {args.min_length} bp.", ""])
            continue

        orfs = find_complete_orfs(sequence)
        if not orfs:
            report_lines.extend(["No complete forward-strand ATG-to-stop ORF found.", ""])
            continue

        best = orfs[0]
        protein_record = SeqRecord(
            Seq(best["protein"]),
            id=f"{record.id}_ORF1",
            description=f"frame={best['frame']};nt={best['start']}-{best['end']}",
        )
        protein_records.append(protein_record)
        report_lines.extend([
            f"Selected ORF: frame {best['frame']}",
            f"Coordinates: {best['start']}-{best['end']} (1-based, inclusive; stop included in DNA)",
            f"Protein length: {len(best['protein'])} aa",
            f"Other complete ORFs found: {len(orfs) - 1}",
        ])

        if args.blast:
            xml_path = args.output_dir / f"{record.id}_blast.xml"
            try:
                hits = run_blast(protein_record, xml_path, args.email)
                if not hits:
                    report_lines.append("BLASTp: no alignments returned.")
                else:
                    report_lines.append("Top BLASTp hits:")
                    for index, hit in enumerate(hits, 1):
                        report_lines.extend([
                            f"{index}. {hit['title']}",
                            f"   Accession: {hit['accession']}",
                            f"   Identity: {hit['identity']:.2f}%",
                            f"   Query coverage: {hit['coverage']:.2f}%",
                            f"   E-value: {hit['evalue']:.3g}",
                            f"   Alignment length: {hit['alignment_length']} aa",
                            f"   Bit score: {hit['bit_score']:.1f}",
                        ])
            except Exception as error:
                report_lines.append(f"BLASTp failed for {record.id}: {error}")
            if args.delay > 0:
                time.sleep(args.delay)
        else:
            report_lines.append(
                "BLASTp not run. Re-run with --blast to perform online similarity search."
            )
        report_lines.append("")

    if protein_records:
        SeqIO.write(protein_records, args.output_dir / "protein.fasta", "fasta")
    else:
        report_lines.append("No protein FASTA was generated because no complete ORF was found.")

    (args.output_dir / "functional_annotation.txt").write_text(
        "\n".join(report_lines) + "\n", encoding="utf-8"
    )
    print(f"QC report: {args.output_dir / 'qc_summary.txt'}")
    print(f"Functional report: {args.output_dir / 'functional_annotation.txt'}")
    if protein_records:
        print(f"Translated proteins: {args.output_dir / 'protein.fasta'}")
    print("Analysis finished.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
