from Bio import SeqIO
import os

genomes_dir = "organized"

for species in sorted(os.listdir(genomes_dir)):

    species_dir = os.path.join(genomes_dir, species)

    if not os.path.isdir(species_dir):
        continue

    gff_file = None
    fna_file = None

    for filename in os.listdir(species_dir):
        if filename.endswith(".gff3"):
            gff_file = os.path.join(species_dir, filename)

        if filename.endswith(".fna"):
            fna_file = os.path.join(species_dir, filename)

    if gff_file is None:
        print("{}: NO GFF3 (skip)".format(species))
        continue

    print("\nValidating {}".format(species))

    try:
        # Leer contigs del genoma
        fasta_ids = set()

        if fna_file:
            for record in SeqIO.parse(fna_file, "fasta"):
                fasta_ids.add(record.id)

        # Revisar estructura GFF3
        features = 0
        invalid_lines = 0

        with open(gff_file) as handle:
            for line in handle:

                if line.startswith("#"):
                    continue

                fields = line.rstrip("\n").split("\t")

                if len(fields) != 9:
                    invalid_lines += 1
                    continue

                features += 1

        print("{}: OK".format(species))
        print("  Features: {}".format(features))
        print("  Invalid lines: {}".format(invalid_lines))
        print("  Genome contigs: {}".format(len(fasta_ids)))

    except Exception as e:
        print("{}: ERROR".format(species))
        print(e)
