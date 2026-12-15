import os
import pandas as pd
import matplotlib.pyplot as plt
from Bio.Align import PairwiseAligner
def read_dna_file(filename):
    with open(filename, "r") as file:
        return file.read().strip().upper()
def validate_dna(sequence):
    return len(sequence) > 0 and all(base in "ATGC" for base in sequence)
def count_nucleotides(sequence):
    return {
        "A": sequence.count("A"),
        "T": sequence.count("T"),
        "G": sequence.count("G"),
        "C": sequence.count("C")
    }
def calculate_gc(sequence):
    return (
        (sequence.count("G") + sequence.count("C"))
        / len(sequence)
    ) * 100
def detect_mutations(reference, sample):
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -2
    aligner.extend_gap_score = -0.5
    alignment = aligner.align(reference, sample)[0]
    mutations = []
    ref_blocks, sample_blocks = alignment.aligned
    ref_position = 0
    sample_position = 0
    for i in range(len(ref_blocks)):
        ref_start, ref_end = ref_blocks[i]
        sample_start, sample_end = sample_blocks[i]
        # Detect insertion or deletion in the gap before this block
        if ref_start > ref_position and sample_start > sample_position:
            # Both sequences have unaligned regions
            ref_gap = reference[ref_position:ref_start]
            sample_gap = sample[sample_position:sample_start]
            mutations.append({
                "Position": ref_position + 1,
                "Type": "Complex",
                "Reference": ref_gap,
                "Sample": sample_gap
            })
        elif sample_start > sample_position:
            mutations.append({
                "Position": ref_position + 1,
                "Type": "Insertion",
                "Reference": "-",
                "Sample": sample[sample_position:sample_start]
            })
        elif ref_start > ref_position:
            mutations.append({
                "Position": ref_position + 1,
                "Type": "Deletion",
                "Reference": reference[ref_position:ref_start],
                "Sample": "-"
            })
        # Detect substitutions
        for offset in range(ref_end - ref_start):
            ref_base = reference[ref_start + offset]
            sample_base = sample[sample_start + offset]
            if ref_base != sample_base:
                mutations.append({
                    "Position": ref_start + offset + 1,
                    "Type": "Substitution",
                    "Reference": ref_base,
                    "Sample": sample_base
                })
        ref_position = ref_end
        sample_position = sample_end
    # Detect any remaining terminal insertion or deletion
    if ref_position < len(reference):
        mutations.append({
            "Position": ref_position + 1,
            "Type": "Deletion",
            "Reference": reference[ref_position:],
            "Sample": "-"
        })
    if sample_position < len(sample):
        mutations.append({
            "Position": ref_position + 1,
            "Type": "Insertion",
            "Reference": "-",
            "Sample": sample[sample_position:]
        })
    return mutations
# Main program
os.makedirs("results", exist_ok=True)
reference_dna = read_dna_file("data/reference.txt")
sample_dna = read_dna_file("data/sample.txt")
if not validate_dna(reference_dna) or not validate_dna(sample_dna):
    print("Error: Invalid DNA sequence. Use only A, T, G and C.")
else:
    reference_counts = count_nucleotides(reference_dna)
    sample_counts = count_nucleotides(sample_dna)
    reference_gc = calculate_gc(reference_dna)
    sample_gc = calculate_gc(sample_dna)
    mutations = detect_mutations(reference_dna, sample_dna)
    # Create mutation DataFrame
    columns = ["Position", "Type", "Reference", "Sample"]
    mutation_df = pd.DataFrame(mutations, columns=columns)
    # Mutation summary
    if not mutation_df.empty:
        summary = mutation_df["Type"].value_counts().to_dict()
    else:
        summary = {}
    # Export CSV
    mutation_df.to_csv("results/mutation_results.csv", index=False)
    # Text report
    report = f"""DNA MUTATION ANALYSIS REPORT
================================
Reference DNA: {reference_dna}
Sample DNA: {sample_dna}
Reference nucleotide counts:
{reference_counts}
Sample nucleotide counts:
{sample_counts}
Reference GC content: {reference_gc:.2f}%
Sample GC content: {sample_gc:.2f}%
Total mutations: {len(mutations)}
Mutation summary:
{summary}
Individual mutation results:
"""
    if mutations:
        for mutation in mutations:
            report += str(mutation) + "\n"
    else:
        report += "No mutations detected.\n"

    with open("results/mutation_report.txt", "w") as file:
        file.write(report)
    # Nucleotide comparison graph
    df = pd.DataFrame({
        "Reference": reference_counts,
        "Sample": sample_counts
    })
    df.plot(kind="bar", figsize=(8, 5))
    plt.title("DNA Nucleotide Comparison")
    plt.xlabel("Nucleotide")
    plt.ylabel("Count")
    plt.xticks(rotation=0)
    plt.tight_layout()
    plt.savefig("results/nucleotide_comparison.png")
    plt.close()
    # GC content graph
    plt.figure(figsize=(7, 5))
    plt.bar(
        ["Reference DNA", "Sample DNA"],
        [reference_gc, sample_gc]
    )
    plt.title("GC Content Comparison")
    plt.ylabel("GC Content (%)")
    plt.ylim(0, 100)
    plt.tight_layout()
    plt.savefig("results/gc_content_comparison.png")
    plt.close()
    print("\nDNA MUTATION ANALYSIS TOOLKIT")
    print("=" * 35)
    print("Total mutations:", len(mutations))
    print("Mutation summary:", summary)
    print("\nReport, CSV and graphs saved successfully!")
    print("Check your results folder.")
