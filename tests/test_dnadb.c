/* Unit tests for dnadb. Run with `make test`. */

#include "../src/align.h"
#include "../src/dnadb.h"
#include "../src/fasta.h"
#include "../src/seq.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failures = 0;
static int checks = 0;

#define CHECK(cond) do { \
    checks++; \
    if (!(cond)) { failures++; fprintf(stderr, "FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond); } \
} while (0)

#define CHECK_STR(got, want) do { \
    const char *g_ = (got); \
    checks++; \
    if (g_ == NULL || strcmp(g_, (want)) != 0) { \
        failures++; \
        fprintf(stderr, "FAIL %s:%d: got \"%s\", want \"%s\"\n", __FILE__, __LINE__, g_ ? g_ : "(null)", (want)); \
    } \
} while (0)

static void write_file(const char *path, const char *text) {
    FILE *fp = fopen(path, "w");
    if (fp != NULL) {
        fputs(text, fp);
        fclose(fp);
    }
}

static void test_seq(void) {
    char *s;
    int *pos;
    struct BaseCounts c = count_bases("ACGTNacgtX");

    CHECK(c.a == 2 && c.c == 2 && c.g == 2 && c.t == 2 && c.n == 1 && c.other == 1);
    CHECK(gc_content("GGCC") == 1.0);
    CHECK(gc_content("ATGC") == 0.5);
    CHECK(gc_content("") == 0.0);
    CHECK(first_invalid_base("ACGTN") == -1);
    CHECK(first_invalid_base("ACXGT") == 2);

    s = reverse_complement("AACGTTT"); CHECK_STR(s, "AAACGTT"); free(s);
    s = reverse_complement("ATGR");    CHECK_STR(s, "YCAT");    free(s);
    s = transcribe("ATGT");            CHECK_STR(s, "AUGU");    free(s);

    s = translate("ATGGCCTAA", 1);     CHECK_STR(s, "MA*");     free(s);
    s = translate("CATGGCC", 2);       CHECK_STR(s, "MA");      free(s);
    s = translate("TTAGGCCAT", -1);    CHECK_STR(s, "MA*");     free(s);
    s = translate("ATGNNN", 1);        CHECK_STR(s, "MX");      free(s);
    CHECK(translate("ATG", 0) == NULL);
    CHECK(translate("ATG", 4) == NULL);

    CHECK(find_motif("AAAA", "AA", &pos) == 3); /* overlapping hits */
    CHECK(pos != NULL && pos[0] == 0 && pos[1] == 1 && pos[2] == 2);
    free(pos);
    CHECK(find_motif("GAATTCGGATCC", "GRAWYC", NULL) == 2); /* IUPAC: matches GAATTC and GGATCC */
    CHECK(find_motif("GAATTCGGATCC", "GAATTC", NULL) == 1);
    CHECK(find_motif("ACGT", "GGGGGG", NULL) == 0);
    CHECK(find_motif("ACGT", "", NULL) == 0);
}

static void test_kmers(void) {
    unsigned table[16] = {0};
    char buf[3];

    CHECK(kmer_table_size(2) == 16);
    CHECK(kmer_table_size(0) == 0);
    CHECK(kmer_table_size(KMER_MAX_K + 1) == 0);

    kmer_count("ACACNAC", 2, table); /* AC, CA, AC | AC  (window with N skipped) */
    CHECK(table[1] == 3);            /* AC = 0*4 + 1 */
    CHECK(table[4] == 1);            /* CA = 1*4 + 0 */
    kmer_decode(1, 2, buf);
    CHECK_STR(buf, "AC");
    kmer_decode(15, 2, buf);
    CHECK_STR(buf, "TT");
}

static void test_align(void) {
    struct AlignResult r;
    struct AlignScoring sc = default_scoring();

    CHECK(align_sequences("ACGT", "ACGT", ALIGN_GLOBAL, &sc, &r));
    CHECK(r.score == 4 && r.matches == 4 && r.gaps == 0);
    CHECK_STR(r.markup, "||||");
    free_alignment(&r);

    CHECK(align_sequences("ACGT", "AGT", ALIGN_GLOBAL, &sc, &r));
    CHECK_STR(r.aligned_a, "ACGT");
    CHECK_STR(r.aligned_b, "A-GT");
    CHECK(r.score == 1); /* 3 matches - 2 gap */
    free_alignment(&r);

    /* local alignment finds the shared core and reports where it starts */
    CHECK(align_sequences("TTTTGATTACATTTT", "CCGATTACACC", ALIGN_LOCAL, &sc, &r));
    CHECK_STR(r.aligned_a, "GATTACA");
    CHECK(r.score == 7 && r.start_a == 4 && r.start_b == 2);
    free_alignment(&r);

    CHECK(align_sequences("", "ACG", ALIGN_GLOBAL, &sc, &r));
    CHECK_STR(r.aligned_a, "---");
    CHECK(r.score == -6);
    free_alignment(&r);
}

static void test_database(void) {
    const char *csv = "build/test_db.csv";
    const char *fa = "build/test_db.fa";
    struct DNARecord *db;
    struct DNARecord *db2;
    int n = 0;
    int n2 = 0;
    int len = 0;
    enum DBFormat fmt;

    write_file(csv,
        "ID1,Mammal,acgtacgt\r\n"
        "\n"
        "malformed line\n"
        "ID2, Reptile ,GGCC\n"
        "ID3,Mammal,A\n");

    db = load_any(csv, &n, &fmt);
    CHECK(db != NULL && n == 3 && fmt == DB_FORMAT_CSV);
    if (db == NULL) {
        return;
    }
    CHECK_STR(db[0].sequence, "ACGTACGT"); /* upper-cased, \r stripped */
    CHECK_STR(db[1].classification, "Reptile");
    CHECK(count_by_classification(db, n, "Mammal") == 2);
    CHECK_STR(find_longest_sequence(db, n, &len), "ID1");
    CHECK(len == 8);
    CHECK(calculate_average_sequence_length(db, n) == 13.0 / 3.0);
    CHECK(find_record(db, n, "ID2") == &db[1]);
    CHECK(find_record(db, n, "nope") == NULL);

    CHECK(add_record(&db, &n, "ID4", "Bird", "ttag"));
    CHECK(n == 4);
    CHECK_STR(db[3].sequence, "TTAG");
    CHECK(!add_record(&db, &n, "ID4", "Bird", "A")); /* duplicate id rejected */

    CHECK(delete_record(&db, &n, "ID2"));
    CHECK(n == 3 && strcmp(db[1].id, "ID3") == 0);
    CHECK(!delete_record(&db, &n, "ID2"));

    /* FASTA round trip with wrapping */
    CHECK(save_fasta(fa, db, n, 3));
    db2 = load_any(fa, &n2, &fmt);
    CHECK(db2 != NULL && n2 == n && fmt == DB_FORMAT_FASTA);
    for (int i = 0; db2 != NULL && i < n && i < n2; i++) {
        CHECK_STR(db2[i].id, db[i].id);
        CHECK_STR(db2[i].classification, db[i].classification);
        CHECK_STR(db2[i].sequence, db[i].sequence);
    }
    free_database(db2, n2);

    /* CSV round trip */
    CHECK(save_database(csv, db, n));
    db2 = load_database(csv, &n2);
    CHECK(db2 != NULL && n2 == n);
    free_database(db2, n2);

    free_database(db, n);
}

static void test_fasta_parsing(void) {
    const char *fa = "build/test_parse.fa";
    struct DNARecord *db;
    int n = 0;

    write_file(fa,
        "; comment line\n"
        ">seq1 Homo sapiens chr1\n"
        "ACGT\n"
        "acgt  \n"
        "\n"
        ">seq2\n"
        "TTTT\n");
    db = load_fasta(fa, &n);
    CHECK(db != NULL && n == 2);
    if (db != NULL && n == 2) {
        CHECK_STR(db[0].id, "seq1");
        CHECK_STR(db[0].classification, "Homo sapiens chr1");
        CHECK_STR(db[0].sequence, "ACGTACGT");
        CHECK_STR(db[1].classification, "Unknown");
        CHECK_STR(db[1].sequence, "TTTT");
    }
    free_database(db, n);

    CHECK(load_any("build/does_not_exist.csv", &n, NULL) == NULL && n == 0);
}

int main(void) {
    test_seq();
    test_kmers();
    test_align();
    test_database();
    test_fasta_parsing();

    if (failures == 0) {
        printf("All %d checks passed.\n", checks);
        return 0;
    }
    printf("%d of %d checks FAILED.\n", failures, checks);
    return 1;
}
