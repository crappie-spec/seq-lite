/*
 * seq_lite.c
 *
 * A small, offline-first FASTA comparison and translation utility.
 * Build with:
 *   gcc -Wall -Wextra -std=c11 seq_lite.c -o seq_lite
 *
 * Scope and assumptions:
 *   - Each input file must contain exactly one FASTA record.
 *   - Accepted symbols are A, T, C, G, and N (ambiguous/unknown base).
 *   - Sequence comparison is positional, not alignment-based. A length
 *     difference is reported as a terminal overhang; internal insertions or
 *     deletions require a real sequence aligner to locate correctly.
 *   - Translation treats the first base as the first base of a coding
 *     sequence (CDS), in the forward reading frame. It does not find ORFs.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>

#define INITIAL_BUFFER_SIZE 128u

/* ------------------------------------------------------------------------- */
/* Data structures                                                           */
/* ------------------------------------------------------------------------- */

typedef struct {
    char *sequence;
    size_t length;
    size_t capacity;
    char *header;
} Sequence;

typedef struct {
    size_t a;
    size_t t;
    size_t c;
    size_t g;
    size_t n;
} NucleotideCounts;

typedef struct {
    const char *codon;
    const char *amino_acid;
} CodonEntry;

/* Complete standard genetic code, written as DNA codons (T, not U). */
static const CodonEntry CODON_TABLE[64] = {
    {"TTT", "Phe"}, {"TTC", "Phe"}, {"TTA", "Leu"}, {"TTG", "Leu"},
    {"TCT", "Ser"}, {"TCC", "Ser"}, {"TCA", "Ser"}, {"TCG", "Ser"},
    {"TAT", "Tyr"}, {"TAC", "Tyr"}, {"TAA", "STOP"}, {"TAG", "STOP"},
    {"TGT", "Cys"}, {"TGC", "Cys"}, {"TGA", "STOP"}, {"TGG", "Trp"},

    {"CTT", "Leu"}, {"CTC", "Leu"}, {"CTA", "Leu"}, {"CTG", "Leu"},
    {"CCT", "Pro"}, {"CCC", "Pro"}, {"CCA", "Pro"}, {"CCG", "Pro"},
    {"CAT", "His"}, {"CAC", "His"}, {"CAA", "Gln"}, {"CAG", "Gln"},
    {"CGT", "Arg"}, {"CGC", "Arg"}, {"CGA", "Arg"}, {"CGG", "Arg"},

    {"ATT", "Ile"}, {"ATC", "Ile"}, {"ATA", "Ile"}, {"ATG", "Met"},
    {"ACT", "Thr"}, {"ACC", "Thr"}, {"ACA", "Thr"}, {"ACG", "Thr"},
    {"AAT", "Asn"}, {"AAC", "Asn"}, {"AAA", "Lys"}, {"AAG", "Lys"},
    {"AGT", "Ser"}, {"AGC", "Ser"}, {"AGA", "Arg"}, {"AGG", "Arg"},

    {"GTT", "Val"}, {"GTC", "Val"}, {"GTA", "Val"}, {"GTG", "Val"},
    {"GCT", "Ala"}, {"GCC", "Ala"}, {"GCA", "Ala"}, {"GCG", "Ala"},
    {"GAT", "Asp"}, {"GAC", "Asp"}, {"GAA", "Glu"}, {"GAG", "Glu"},
    {"GGT", "Gly"}, {"GGC", "Gly"}, {"GGA", "Gly"}, {"GGG", "Gly"}
};

/* ------------------------------------------------------------------------- */
/* Memory and dynamic input helpers                                          */
/* ------------------------------------------------------------------------- */

static int ensure_capacity(char **buffer, size_t *capacity, size_t needed)
{
    size_t new_capacity;
    char *new_buffer;

    if (*capacity >= needed) {
        return 1;
    }

    new_capacity = (*capacity == 0u) ? INITIAL_BUFFER_SIZE : *capacity;
    while (new_capacity < needed) {
        if (new_capacity > (size_t)-1 / 2u) {
            new_capacity = needed;
            break;
        }
        new_capacity *= 2u;
    }

    new_buffer = (char *)realloc(*buffer, new_capacity);
    if (new_buffer == NULL) {
        return 0;
    }

    *buffer = new_buffer;
    *capacity = new_capacity;
    return 1;
}

static int append_sequence_base(Sequence *sequence, char base)
{
    size_t needed;

    if (sequence->length > (size_t)-1 - 2u) {
        return 0;
    }
    needed = sequence->length + 2u; /* New base plus terminating NUL. */

    if (!ensure_capacity(&sequence->sequence, &sequence->capacity, needed)) {
        return 0;
    }

    sequence->sequence[sequence->length] = base;
    sequence->length++;
    sequence->sequence[sequence->length] = '\0';
    return 1;
}

static char *copy_string_range(const char *start, size_t length)
{
    char *copy;

    if (length > (size_t)-1 - 1u) {
        return NULL;
    }

    copy = (char *)malloc(length + 1u);
    if (copy == NULL) {
        return NULL;
    }

    memcpy(copy, start, length);
    copy[length] = '\0';
    return copy;
}

static void free_sequence(Sequence *sequence)
{
    if (sequence == NULL) {
        return;
    }

    free(sequence->sequence);
    free(sequence->header);
    sequence->sequence = NULL;
    sequence->header = NULL;
    sequence->length = 0u;
    sequence->capacity = 0u;
}

/*
 * Read one arbitrarily long line without relying on non-standard getline().
 * Returns 1 for a line, 0 for EOF, and -1 for an allocation or I/O error.
 */
static int read_line(FILE *file, char **line, size_t *capacity)
{
    size_t length = 0u;
    int ch;
    int saw_character = 0;

    while ((ch = fgetc(file)) != EOF) {
        saw_character = 1;

        if (ch == '\n') {
            break;
        }

        if (length > (size_t)-1 - 2u ||
            !ensure_capacity(line, capacity, length + 2u)) {
            return -1;
        }

        (*line)[length] = (char)ch;
        length++;
    }

    if (ch == EOF && ferror(file)) {
        return -1;
    }

    if (!saw_character && ch == EOF) {
        return 0;
    }

    if (!ensure_capacity(line, capacity, length + 1u)) {
        return -1;
    }
    (*line)[length] = '\0';
    return 1;
}

/* ------------------------------------------------------------------------- */
/* FASTA loading and validation                                              */
/* ------------------------------------------------------------------------- */

/*
 * Load exactly one FASTA record. Sequence lines may be arbitrarily long and
 * may be wrapped across any number of lines. Whitespace is ignored.
 */
static int load_fasta(const char *path, Sequence *out)
{
    FILE *file;
    char *line = NULL;
    size_t line_capacity = 0u;
    size_t line_number = 0u;
    int header_seen = 0;
    int status;
    int success = 0;

    out->sequence = NULL;
    out->length = 0u;
    out->capacity = 0u;
    out->header = NULL;

    file = fopen(path, "r");
    if (file == NULL) {
        fprintf(stderr, "Error: cannot open '%s'.\n", path);
        return 0;
    }

    while ((status = read_line(file, &line, &line_capacity)) == 1) {
        size_t i;
        line_number++;

        /* A FASTA header must begin with '>' in column one. */
        if (line[0] == '>') {
            const char *header_start;
            const char *header_end;
            size_t header_length;

            if (header_seen) {
                fprintf(stderr,
                        "Error: '%s' contains more than one FASTA record. "
                        "Please provide one sequence per file.\n",
                        path);
                goto cleanup;
            }

            header_start = line + 1;
            while (*header_start != '\0' &&
                   isspace((unsigned char)*header_start)) {
                header_start++;
            }

            header_end = line + strlen(line);
            while (header_end > header_start &&
                   isspace((unsigned char)header_end[-1])) {
                header_end--;
            }

            header_length = (size_t)(header_end - header_start);
            out->header = copy_string_range(header_start, header_length);
            if (out->header == NULL) {
                fprintf(stderr, "Error: out of memory while reading '%s'.\n",
                        path);
                goto cleanup;
            }

            header_seen = 1;
            continue;
        }

        /* Ignore blank lines before the first header, but reject sequence. */
        if (!header_seen) {
            for (i = 0u; line[i] != '\0'; i++) {
                if (!isspace((unsigned char)line[i])) {
                    fprintf(stderr,
                            "Error: '%s' has sequence data before a FASTA "
                            "header (line %zu).\n",
                            path, line_number);
                    goto cleanup;
                }
            }
            continue;
        }

        for (i = 0u; line[i] != '\0'; i++) {
            unsigned char raw_character = (unsigned char)line[i];
            char base;

            if (isspace(raw_character)) {
                continue;
            }

            base = (char)toupper(raw_character);
            if (base != 'A' && base != 'T' && base != 'C' &&
                base != 'G' && base != 'N') {
                fprintf(stderr,
                        "Error: invalid character '%c' in '%s' at line %zu, "
                        "column %zu. Allowed characters are A, T, C, G, N.\n",
                        line[i], path, line_number, i + 1u);
                goto cleanup;
            }

            if (!append_sequence_base(out, base)) {
                fprintf(stderr, "Error: out of memory while reading '%s'.\n",
                        path);
                goto cleanup;
            }
        }
    }

    if (status < 0) {
        fprintf(stderr,
                "Error: failed while reading '%s' (I/O or memory error).\n",
                path);
        goto cleanup;
    }

    if (!header_seen) {
        fprintf(stderr, "Error: '%s' is empty or has no FASTA header.\n", path);
        goto cleanup;
    }

    /* Ensure even an empty FASTA record has a valid empty C string. */
    if (out->sequence == NULL) {
        out->sequence = (char *)malloc(1u);
        if (out->sequence == NULL) {
            fprintf(stderr, "Error: out of memory while reading '%s'.\n", path);
            goto cleanup;
        }
        out->sequence[0] = '\0';
        out->capacity = 1u;
    }

    success = 1;

cleanup:
    free(line);
    (void)fclose(file);

    if (!success) {
        free_sequence(out);
    }

    return success;
}

/* ------------------------------------------------------------------------- */
/* Sequence metrics                                                          */
/* ------------------------------------------------------------------------- */

static NucleotideCounts calculate_gc_content(const Sequence *sequence)
{
    NucleotideCounts counts = {0u, 0u, 0u, 0u, 0u};
    size_t i;

    for (i = 0u; i < sequence->length; i++) {
        switch (sequence->sequence[i]) {
            case 'A': counts.a++; break;
            case 'T': counts.t++; break;
            case 'C': counts.c++; break;
            case 'G': counts.g++; break;
            case 'N': counts.n++; break;
            default: break; /* Input validation makes this unreachable. */
        }
    }

    return counts;
}

static void print_sequence_metrics(const char *label, const Sequence *sequence)
{
    NucleotideCounts counts = calculate_gc_content(sequence);
    size_t unambiguous_bases = counts.a + counts.t + counts.c + counts.g;

    printf("%s: %s\n", label,
           (sequence->header[0] != '\0') ? sequence->header : "(unnamed FASTA record)");
    printf("  Length: %zu bp\n", sequence->length);
    printf("  A: %zu   T: %zu   C: %zu   G: %zu   N: %zu\n",
           counts.a, counts.t, counts.c, counts.g, counts.n);

    if (unambiguous_bases == 0u) {
        printf("  GC content: N/A (no unambiguous A/T/C/G bases)\n");
    } else {
        double gc_percentage =
            ((double)(counts.g + counts.c) / (double)unambiguous_bases) * 100.0;
        printf("  GC content: %.2f%% (N bases excluded)\n", gc_percentage);
    }

    if (counts.n > 0u) {
        printf("  Note: N is an ambiguous base; it is excluded from GC content "
               "and translates as Xaa in affected codons.\n");
    }
}

/* ------------------------------------------------------------------------- */
/* Positional nucleotide comparison                                          */
/* ------------------------------------------------------------------------- */

static size_t compare_sequences(const Sequence *reference,
                                const Sequence *sample)
{
    size_t shared_length = (reference->length < sample->length)
                               ? reference->length
                               : sample->length;
    size_t substitutions = 0u;
    size_t i;
    int has_length_difference = (reference->length != sample->length);

    printf("\nNUCLEOTIDE COMPARISON (1-based positions)\n");
    printf("  Reference length: %zu bp | Sample length: %zu bp\n",
           reference->length, sample->length);

    for (i = 0u; i < shared_length; i++) {
        if (reference->sequence[i] != sample->sequence[i]) {
            printf("  Pos %zu: Ref '%c' -> Sample '%c'\n",
                   i + 1u, reference->sequence[i], sample->sequence[i]);
            substitutions++;
        }
    }

    if (substitutions == 0u) {
        printf("  No substitutions in the %zu shared positions.\n", shared_length);
    }

    if (has_length_difference) {
        size_t difference = (reference->length > sample->length)
                                ? reference->length - sample->length
                                : sample->length - reference->length;

        printf("  Length difference: %zu bp.\n", difference);
        if (sample->length > reference->length) {
            printf("  Sample has a terminal insertion/extra suffix relative to "
                   "Reference at positions %zu-%zu (%zu bp):\n",
                   shared_length + 1u, sample->length, difference);
            printf("    %s\n", sample->sequence + shared_length);
        } else {
            printf("  Sample has a terminal deletion/missing suffix relative to "
                   "Reference at positions %zu-%zu (%zu bp):\n",
                   shared_length + 1u, reference->length, difference);
            printf("    %s\n", reference->sequence + shared_length);
        }
    }

    printf("  Substitution sites: %zu\n", substitutions);
    printf("  Length-difference events: %d\n", has_length_difference ? 1 : 0);
    printf("  Reported variant events: %zu\n",
           substitutions + (has_length_difference ? 1u : 0u));
    if (has_length_difference) {
        printf("  Note: the extra/missing suffix is counted as one length-difference "
               "event, regardless of its number of bases.\n");
    }

    if (substitutions == 0u && !has_length_difference) {
        printf("  Result: sequences are identical.\n");
    }

    return substitutions + (has_length_difference ? 1u : 0u);
}

/* ------------------------------------------------------------------------- */
/* Translation and codon-level mutation classification                      */
/* ------------------------------------------------------------------------- */

static const char *translate_codon(const char *codon)
{
    size_t i;

    if (codon[0] == 'N' || codon[1] == 'N' || codon[2] == 'N') {
        return "Xaa"; /* Unknown/ambiguous amino acid. */
    }

    for (i = 0u; i < 64u; i++) {
        if (codon[0] == CODON_TABLE[i].codon[0] &&
            codon[1] == CODON_TABLE[i].codon[1] &&
            codon[2] == CODON_TABLE[i].codon[2]) {
            return CODON_TABLE[i].amino_acid;
        }
    }

    return "Xaa";
}

static void print_protein_sequence(const char *label, const Sequence *sequence)
{
    size_t codon_count = sequence->length / 3u;
    size_t remainder = sequence->length % 3u;
    size_t i;

    printf("%s protein (%zu complete codons):\n  ", label, codon_count);

    if (codon_count == 0u) {
        printf("(no complete codons)");
    } else {
        for (i = 0u; i < codon_count; i++) {
            const char *amino_acid = translate_codon(sequence->sequence + (i * 3u));
            printf("%s", amino_acid);

            if (i + 1u < codon_count) {
                if ((i + 1u) % 12u == 0u) {
                    printf("\n  ");
                } else {
                    printf(" ");
                }
            }
        }
    }
    printf("\n");

    if (remainder != 0u) {
        printf("  Trailing incomplete codon: %zu base(s) '%s' not translated.\n",
               remainder, sequence->sequence + (codon_count * 3u));
    }
}

static void translate_and_classify(const Sequence *reference,
                                   const Sequence *sample)
{
    size_t reference_codons = reference->length / 3u;
    size_t sample_codons = sample->length / 3u;
    size_t shared_codons = (reference_codons < sample_codons)
                               ? reference_codons
                               : sample_codons;
    size_t codon_changes = 0u;
    size_t silent_count = 0u;
    size_t missense_count = 0u;
    size_t nonsense_count = 0u;
    size_t stop_loss_count = 0u;
    size_t ambiguous_count = 0u;
    size_t i;

    printf("\nPROTEIN TRANSLATION (forward frame, starting at base 1)\n");
    print_protein_sequence("Reference", reference);
    print_protein_sequence("Sample", sample);

    printf("\nCODON-LEVEL MUTATION CLASSIFICATION\n");
    for (i = 0u; i < shared_codons; i++) {
        const char *reference_codon = reference->sequence + (i * 3u);
        const char *sample_codon = sample->sequence + (i * 3u);
        const char *reference_aa;
        const char *sample_aa;
        const char *classification;

        if (strncmp(reference_codon, sample_codon, 3u) == 0) {
            continue;
        }

        codon_changes++;
        reference_aa = translate_codon(reference_codon);
        sample_aa = translate_codon(sample_codon);

        if (strcmp(reference_aa, "Xaa") == 0 || strcmp(sample_aa, "Xaa") == 0) {
            classification = "Ambiguous";
            ambiguous_count++;
        } else if (strcmp(reference_aa, sample_aa) == 0) {
            classification = "Silent (synonymous)";
            silent_count++;
        } else if (strcmp(sample_aa, "STOP") == 0 &&
                   strcmp(reference_aa, "STOP") != 0) {
            classification = "Nonsense (stop gained)";
            nonsense_count++;
        } else if (strcmp(reference_aa, "STOP") == 0 &&
                   strcmp(sample_aa, "STOP") != 0) {
            classification = "Stop-loss";
            stop_loss_count++;
        } else {
            classification = "Missense";
            missense_count++;
        }

        printf("  Codon %zu (nt %zu-%zu): %s; %s -> %s (%c%c%c -> %c%c%c)\n",
               i + 1u, (i * 3u) + 1u, (i * 3u) + 3u,
               classification, reference_aa, sample_aa,
               reference_codon[0], reference_codon[1], reference_codon[2],
               sample_codon[0], sample_codon[1], sample_codon[2]);
    }

    if (codon_changes == 0u) {
        printf("  No codon changes in the %zu shared complete codons.\n",
               shared_codons);
    }

    if (sample_codons > reference_codons) {
        printf("  Sample has %zu additional complete codon(s) beyond Reference.\n",
               sample_codons - reference_codons);
    } else if (reference_codons > sample_codons) {
        printf("  Sample is missing %zu complete codon(s) present in Reference.\n",
               reference_codons - sample_codons);
    }

    printf("  Codon changes examined: %zu\n", codon_changes);
    printf("  Silent: %zu | Missense: %zu | Nonsense: %zu | Stop-loss: %zu | "
           "Ambiguous: %zu\n",
           silent_count, missense_count, nonsense_count,
           stop_loss_count, ambiguous_count);

    if (reference->length % 3u != 0u || sample->length % 3u != 0u) {
        printf("  Note: incomplete trailing codons are not translated.\n");
    }
    if (reference->length != sample->length) {
        printf("  Caution: positional codon comparison after an indel may be "
               "out of frame; classifications are provisional.\n");
    }
    printf("  Assumption: both inputs begin at the same coding frame and base 1.\n");
}

/* ------------------------------------------------------------------------- */
/* Command-line interface                                                    */
/* ------------------------------------------------------------------------- */

static void print_usage(const char *program_name)
{
    printf("seq_lite - lightweight offline DNA comparison and translation\n\n");
    printf("Usage:\n");
    printf("  %s [options] <reference.fasta> <sample.fasta>\n\n", program_name);
    printf("Options:\n");
    printf("  -h, --help       Show this help message.\n");
    printf("  --no-protein     Skip protein translation and codon classification.\n");
    printf("  --mutations-only Show nucleotide differences only (no metrics/protein).\n\n");
    printf("Examples:\n");
    printf("  %s normal_sample.fa mutated_sample.fa\n", program_name);
    printf("  %s --no-protein reference.fasta sample.fasta\n\n", program_name);
    printf("Input notes:\n");
    printf("  - Each file must contain one FASTA record.\n");
    printf("  - Accepted sequence symbols: A, T, C, G, N. N is ambiguous.\n");
    printf("  - Translation assumes a coding sequence in the forward frame from base 1.\n");
    printf("  - Comparison is positional, not alignment-based; indels are shown as\n");
    printf("    terminal extra/missing suffixes.\n");
}

int main(int argc, char *argv[])
{
    const char *input_paths[2] = {NULL, NULL};
    size_t input_count = 0u;
    int no_protein = 0;
    int mutations_only = 0;
    int i;
    Sequence reference = {NULL, 0u, 0u, NULL};
    Sequence sample = {NULL, 0u, 0u, NULL};

    for (i = 1; i < argc; i++) {
        if (strcmp(argv[i], "-h") == 0 || strcmp(argv[i], "--help") == 0) {
            print_usage(argv[0]);
            return EXIT_SUCCESS;
        } else if (strcmp(argv[i], "--no-protein") == 0) {
            no_protein = 1;
        } else if (strcmp(argv[i], "--mutations-only") == 0) {
            mutations_only = 1;
            no_protein = 1;
        } else if (argv[i][0] == '-') {
            fprintf(stderr, "Error: unknown option '%s'.\n", argv[i]);
            print_usage(argv[0]);
            return EXIT_FAILURE;
        } else if (input_count < 2u) {
            input_paths[input_count] = argv[i];
            input_count++;
        } else {
            fprintf(stderr, "Error: too many input file paths.\n");
            print_usage(argv[0]);
            return EXIT_FAILURE;
        }
    }

    if (input_count != 2u) {
        fprintf(stderr, "Error: provide a reference FASTA and a sample FASTA.\n");
        print_usage(argv[0]);
        return EXIT_FAILURE;
    }

    if (!load_fasta(input_paths[0], &reference)) {
        return EXIT_FAILURE;
    }

    if (!load_fasta(input_paths[1], &sample)) {
        free_sequence(&reference);
        return EXIT_FAILURE;
    }

    printf("============================================================\n");
    printf("                         SEQ_LITE                           \n");
    printf("============================================================\n");
    printf("Reference file: %s\n", input_paths[0]);
    printf("Sample file:    %s\n", input_paths[1]);

    if (!mutations_only) {
        printf("\nSEQUENCE METRICS\n");
        print_sequence_metrics("Reference", &reference);
        printf("\n");
        print_sequence_metrics("Sample", &sample);
    }

    (void)compare_sequences(&reference, &sample);

    if (!no_protein) {
        translate_and_classify(&reference, &sample);
    }

    printf("\n============================================================\n");
    printf("Analysis complete.\n");
    printf("============================================================\n");

    free_sequence(&reference);
    free_sequence(&sample);
    return EXIT_SUCCESS;
}
