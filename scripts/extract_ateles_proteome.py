#!/usr/bin/env python3

from pathlib import Path
from collections import defaultdict
from Bio import SeqIO
from Bio.Seq import Seq


GENOME = Path("data/genomes/organized/Ateles_fusciceps/Ateles_fusciceps.fna")
GFF = Path("data/genomes/organized/Ateles_fusciceps/Ateles_fusciceps.gff")
OUTPUT = Path("data/genomes/organized/Ateles_fusciceps/Ateles_fusciceps.faa")


def parse_attributes(attribute_string):
    """Parse GFF3 attributes into a dictionary."""
    attributes = {}

    for field in attribute_string.strip().split(";"):
        if not field:
            continue

        if "=" in field:
            key, value = field.split("=", 1)
            attributes[key] = value

    return attributes


def main():
    print("Loading genome...")
    genome = SeqIO.to_dict(SeqIO.parse(GENOME, "fasta"))

    mrna_info = {}
    cds_by_mrna = defaultdict(list)

    print("Reading GFF3 annotation...")

    with GFF.open() as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue

            fields = line.rstrip("\n").split("\t")

            if len(fields) != 9:
                continue

            seqid, source, feature_type, start, end, score, strand, phase, attributes = fields

            start = int(start)
            end = int(end)

            attrs = parse_attributes(attributes)

            if feature_type == "mRNA":
                mrna_id = attrs.get("ID")

                if not mrna_id:
                    continue

                mrna_info[mrna_id] = {
                    "seqid": seqid,
                    "strand": strand,
                    "parent": attrs.get("Parent", ""),
                    "name": attrs.get("Name", mrna_id),
                }

            elif feature_type == "CDS":
                parent = attrs.get("Parent")

                if not parent:
                    continue

                cds_by_mrna[parent].append(
                    {
                        "seqid": seqid,
                        "start": start,
                        "end": end,
                        "strand": strand,
                        "phase": phase,
                    }
                )

    print(f"mRNA features found: {len(mrna_info)}")
    print(f"mRNA with CDS: {sum(1 for x in mrna_info if x in cds_by_mrna)}")

    protein_records = []

    for mrna_id, info in mrna_info.items():

        if mrna_id not in cds_by_mrna:
            continue

        cds_segments = cds_by_mrna[mrna_id]

        # CDS segments must be ordered according to transcript direction.
        if info["strand"] == "+":
            cds_segments.sort(key=lambda x: (x["start"], x["end"]))
        elif info["strand"] == "-":
            cds_segments.sort(key=lambda x: (x["start"], x["end"]), reverse=True)
        else:
            continue

        coding_sequence = []

        for cds in cds_segments:
            if cds["seqid"] not in genome:
                raise ValueError(
                    f"Sequence '{cds['seqid']}' from GFF not found in genome FASTA."
                )

            sequence = genome[cds["seqid"]].seq[
                cds["start"] - 1 : cds["end"]
            ]

            if cds["strand"] == "-":
                sequence = sequence.reverse_complement()

            coding_sequence.append(str(sequence))

        coding_sequence = "".join(coding_sequence)

        if not coding_sequence:
            continue

        # CDS should represent a complete coding sequence.
        if len(coding_sequence) % 3 != 0:
            print(
                f"WARNING: {mrna_id} CDS length is not divisible by 3 "
                f"({len(coding_sequence)} bp)."
            )

        protein = str(Seq(coding_sequence).translate())

        protein_records.append(
            (
                mrna_id,
                info["name"],
                info["parent"],
                protein,
            )
        )

    print(f"Proteins generated: {len(protein_records)}")

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)

    with OUTPUT.open("w") as out:
        for mrna_id, name, parent, protein in protein_records:
            header = f">{mrna_id}"
            if name and name != mrna_id:
                header += f" {name}"
            if parent:
                header += f" gene={parent}"

            out.write(header + "\n")

            for i in range(0, len(protein), 80):
                out.write(protein[i:i + 80] + "\n")

    print(f"Output written to: {OUTPUT}")


if __name__ == "__main__":
    main()
