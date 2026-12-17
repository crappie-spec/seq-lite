🧬 Seq-Lite

Lightweight, Offline-First DNA Sequence Analysis in C

Seq-Lite is a lightweight command-line bioinformatics tool written in standard C. It enables users to compare DNA sequences, identify nucleotide variations, calculate GC content, and translate coding sequences into amino acids.

Designed for offline environments and educational workshops, Seq-Lite performs basic sequence analysis without external libraries or network connectivity.

---

Features

- FASTA Parsing: Reads local FASTA files using dynamically allocated memory.
- Sequence Metrics: Calculates sequence length, nucleotide composition, and GC content.
- Variant Detection: Identifies nucleotide substitutions using 1-based positions.
- Length Comparison: Reports sequence length differences and terminal overhangs.
- Protein Translation: Translates DNA codons using the standard 64-codon genetic code.
- Mutation Classification: Identifies silent, missense, nonsense, stop-loss, and ambiguous codon changes.
- Offline Operation: Requires no internet connection or external dependencies.

Technologies

Component| Technology
Programming language| C
Standard| C11
Compiler| GCC / Clang
Input format| FASTA
Dependencies| Standard C library

Installation

Clone the repository:

git clone https://github.com/crappie-spec/seq-lite.git
cd seq-lite

Compile using GCC:

gcc -Wall -Wextra -std=c11 seq_lite.c -o seq_lite

Alternatively, use Clang:

clang -Wall -Wextra -std=c11 seq_lite.c -o seq_lite

Usage

Compare two DNA sequences:

./seq_lite reference.fasta sample.fasta

Available options:

./seq_lite --help
./seq_lite --no-protein reference.fasta sample.fasta
./seq_lite --mutations-only reference.fasta sample.fasta

Example: HBB Sickle Cell Mutation

Seq-Lite includes a demonstration of the classic sickle-cell-associated beta-globin coding sequence substitution.

Reference sequence:

ATGGTGCACCTGACTCCTGAG

Mutated sequence:

ATGGTGCACCTGACTCCTGTG

The program identifies the nucleotide substitution:

Position 20: A → T

At the codon level:

Reference: GAG → Glu
Sample:    GTG → Val

This produces a missense mutation, changing glutamic acid (Glu) to valine (Val).

This example demonstrates how a single nucleotide substitution can alter a protein's amino acid sequence.

Output Metrics

Seq-Lite reports:

- Total sequence length in base pairs.
- Individual counts of A, T, C, G, and N.
- GC content percentage.
- Nucleotide substitution positions.
- Sequence length differences.
- Translated amino acid sequences.
- Codon-level mutation classifications.

Limitations

Seq-Lite is an educational sequence-analysis tool, not a clinical diagnostic system.

Current limitations include:

- Positional comparison rather than full sequence alignment.
- Translation assumes both sequences begin in the same coding frame at nucleotide 1.
- Internal insertions and deletions are not resolved using an alignment algorithm.
- The tool does not identify introns, exons, or open reading frames.
- Ambiguous codons cannot always be assigned a definitive amino acid.

Future Development

Planned improvements include:

- Needleman-Wunsch global sequence alignment.
- More accurate internal insertion and deletion detection.
- Frameshift mutation identification.
- Improved variant annotation.
- Expanded sequence-analysis capabilities.

Project Structure

seq-lite/
│
├── seq_lite.c
├── normal_sample.fa
├── mutated_sample.fa
├── README.md
├── LICENSE
└── .gitignore

Contributing

Contributions, suggestions, and educational applications are welcome.

Ideas for improvement include sequence alignment, mutation annotation, and memory optimization.

Author

crappie-spec

Developed as an educational project exploring systems programming and computational biology.

License

This project is intended to be released under the MIT License. See "LICENSE" for details once the license file is added.

