/* Part alphabet_bg: alph-in.c alphabet.c fasta-get-markov.c hash_table.c regex-utils.c */
#include "meme-ut.h"
#include <errno.h>
#include <inttypes.h>
#include <limits.h>
#include <regex.h>
#include <sys/stat.h>
#include <dirent.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include "alph-in.h"
#include "alphabet.h"
#include "array.h"
#include "hash_table.h"
#include "json-writer.h"
#include "regex-utils.h"
#include "string-builder.h"
#include "string-list.h"

extern volatile bool update_status;
void status_update_alarm(int signum);

/* ---------------------------------------------------------------- helpers */

static const char *UT_IN = "ut_alphabet_bg_in.txt";
static const char *UT_OUT = "ut_alphabet_bg_out.txt";
static const char *UT_ALPH = "ut_alphabet_bg_alph.txt";

static void write_file(const char *path, const char *text) {
	FILE *fp = fopen(path, "w");
	ck_assert_msg(fp != NULL, "cannot write %s", path);
	fputs(text, fp);
	fclose(fp);
}

/* Returns the whole file as a malloc'd string. */
static char *read_file(const char *path) {
	FILE *fp = fopen(path, "r");
	char *buf;
	long n;
	ck_assert_msg(fp != NULL, "cannot read %s", path);
	fseek(fp, 0, SEEK_END);
	n = ftell(fp);
	fseek(fp, 0, SEEK_SET);
	buf = malloc(n + 1);
	ck_assert(fread(buf, 1, n, fp) == (size_t)n);
	buf[n] = '\0';
	fclose(fp);
	return buf;
}

/* Feeds a whole text to a reader and finishes it. */
static ALPH_READER_T *feed(const char *text) {
	ALPH_READER_T *r = alph_reader_create();
	alph_reader_update(r, text, strlen(text), true);
	return r;
}

/* Parses text; returns the alphabet (NULL on error) and destroys the reader. */
static ALPH_T *parse(const char *text) {
	ALPH_READER_T *r = feed(text);
	ALPH_T *a = alph_reader_alphabet(r);
	alph_reader_destroy(r);
	return a;
}

/* Drains the reader's messages: returns the count and keeps the first. */
static int drain(ALPH_READER_T *r, PARMSG_T **first) {
	int n = 0;
	*first = NULL;
	while (alph_reader_has_message(r)) {
		PARMSG_T *m = alph_reader_next_message(r);
		if (n == 0) *first = m; else parmsg_destroy(m);
		n++;
	}
	return n;
}

static char *print_to_string(ALPH_T *a, bool header) {
	FILE *fp = fopen(UT_OUT, "w+");
	char *s;
	ck_assert(fp != NULL);
	alph_print(a, header, fp);
	fclose(fp);
	s = read_file(UT_OUT);
	unlink(UT_OUT);
	return s;
}

/* Values go through "%9.3Le" (4 significant digits): compare to 1e-3 relative. */
#define NEAR_REL(got, want) MEME_UT_ASSERT_NEAR(got, want, 1e-3 * fabs((double)(want)))

/* alph_equal ignores the comprising symbols (bug 2), so also compare the printed text. */
static void assert_same_alph(ALPH_T *a, ALPH_T *b) {
	char *sa, *sb;
	ck_assert(alph_equal(a, b));
	sa = print_to_string(a, true);
	sb = print_to_string(b, true);
	ck_assert_str_eq(sa, sb);
	free(sa);
	free(sb);
}

static int starts_with(const char *s, const char *prefix) {
	return strncmp(s, prefix, strlen(prefix)) == 0;
}

static ARRAY_T *make_array(int n, const double *v) {
	int i;
	ARRAY_T *a = allocate_array(n);
	for (i = 0; i < n; i++) set_array_item(i, v[i], a);
	return a;
}

#define MINI_TEXT "ALPHABET \"Mini\"\n" \
	"A \"Alpha\" FF0000 ~ B \"Beta\" 00FF00\n" \
	"C 0000FF\n" \
	"X = AB\n" \
	"? = ABC\n" \
	"- =\n"

#define PAIRS_TEXT "ALPHABET \"Pairs\"\n" \
	"A \"Alpha\" FF0000 ~ B \"Beta\" 00FF00\n" \
	"C \"Gamma\" 0000FF ~ D FFFF00\n" \
	"X \"Either\" = AC\n"

/* Ambiguous DNA symbols and the core symbols they stand for. */
static const char *DNA_AMBIG[][2] = {
	{"N", "ACGT"}, {"V", "ACG"}, {"H", "ACT"}, {"D", "AGT"}, {"B", "CGT"},
	{"M", "AC"}, {"R", "AG"}, {"W", "AT"}, {"S", "CG"}, {"Y", "CT"}, {"K", "GT"}
};
#define NDNA_AMBIG 11

/* -------------------------------------------------- alph_sym_cmp / str_cmp */

START_TEST(test_alph_sym_cmp_classes) {
	char a = 'A', b = 'B', la = 'a', lb = 'b', z = 'z', zero = '0', nine = '9';
	char bang = '!', tilde = '~';
	ck_assert(alph_sym_cmp(&a, &b) < 0);
	ck_assert(alph_sym_cmp(&b, &a) > 0);
	ck_assert(alph_sym_cmp(&la, &lb) < 0);
	ck_assert_int_eq(alph_sym_cmp(&a, &a), 0);
	/* letters < numbers < symbols */
	ck_assert(alph_sym_cmp(&z, &zero) < 0);
	ck_assert(alph_sym_cmp(&zero, &z) > 0);
	ck_assert(alph_sym_cmp(&nine, &bang) < 0);
	ck_assert(alph_sym_cmp(&bang, &nine) > 0);
	ck_assert(alph_sym_cmp(&zero, &nine) < 0);
	ck_assert(alph_sym_cmp(&bang, &tilde) < 0);
	ck_assert(alph_sym_cmp(&z, &bang) < 0);
}
END_TEST

START_TEST(test_alph_str_cmp_order) {
	/* length 1 first, then longest to shortest, then by symbol order */
	ck_assert(alph_str_cmp("A", "BC") < 0);
	ck_assert(alph_str_cmp("BC", "A") > 0);
	ck_assert(alph_str_cmp("ABC", "AB") < 0);
	ck_assert(alph_str_cmp("AB", "ABC") > 0);
	ck_assert(alph_str_cmp("AB", "AC") < 0);
	ck_assert(alph_str_cmp("AC", "AB") > 0);
	ck_assert_int_eq(alph_str_cmp("ACG", "ACG"), 0);
	ck_assert(alph_str_cmp("A", "B") < 0);
	ck_assert(alph_str_cmp("1", "A") > 0);
	/* the empty string sorts after everything */
	ck_assert(alph_str_cmp("AB", "") < 0);
}
END_TEST

/* ------------------------------------------------------ built-in alphabets */

START_TEST(test_alph_dna_layout) {
	ALPH_T *a = alph_dna();
	int i, j;
	ck_assert_str_eq(alph_name(a), "DNA");
	ck_assert_int_eq(alph_size_core(a), 4);
	ck_assert_int_eq(alph_size_wild(a), 5);
	ck_assert_int_eq(alph_size_ambig(a), 11);
	ck_assert_int_eq(alph_size_full(a), 15);
	ck_assert_int_eq(alph_size_all(a), 15);
	ck_assert_int_eq(alph_size_pairs(a), 2);
	ck_assert(strncmp(a->symbols + 1, "ACGT", 4) == 0);
	ck_assert(alph_is_builtin(a));
	ck_assert(alph_is_builtin_dna(a));
	ck_assert(alph_extends_dna(a));
	ck_assert(!alph_extends_rna(a));
	ck_assert(!alph_is_builtin_rna(a));
	ck_assert(!alph_is_builtin_protein(a));
	ck_assert(alph_is_case_insensitive(a));
	ck_assert(alph_has_complement(a));
	ck_assert_int_eq(alph_wildcard(a), 'N');
	ck_assert_int_eq(alph_wild(a), 4);
	/* every ambiguous symbol comprises exactly the expected core symbols */
	for (i = 0; i < NDNA_AMBIG; i++) {
		int idx = alph_index(a, DNA_AMBIG[i][0][0]);
		const char *core = DNA_AMBIG[i][1];
		ck_assert_int_ge(idx, 4);
		ck_assert_int_eq(alph_ncomprise(a, idx), (int)strlen(core));
		for (j = 0; core[j]; j++) {
			ck_assert_int_eq(alph_char(a, alph_comprise(a, idx, j)), core[j]);
		}
	}
	alph_release(a);
}
END_TEST

START_TEST(test_alph_dna_encoding) {
	ALPH_T *a = alph_dna();
	ck_assert_int_eq(alph_index(a, 'A'), 0);
	ck_assert_int_eq(alph_index(a, 'T'), 3);
	ck_assert_int_eq(alph_index(a, 'a'), 0);
	ck_assert_int_eq(alph_index(a, 'U'), 3);
	ck_assert_int_eq(alph_index(a, '.'), 4);
	ck_assert_int_eq(alph_index(a, 'X'), 4);
	ck_assert_int_eq(alph_index(a, 'z'), -1);
	ck_assert_int_eq(alph_indexc(a, 'N'), -1);
	ck_assert_int_eq(alph_indexc(a, 'U'), 3);
	ck_assert_int_eq(alph_encode(a, 'z'), 4);
	ck_assert_int_eq(alph_encode(a, 'C'), 1);
	ck_assert_int_eq(alph_encodec(a, 'R'), 4);
	ck_assert_int_eq(alph_encodec(a, 'G'), 2);
	ck_assert(alph_is_known(a, 'R'));
	ck_assert(!alph_is_known(a, 'z'));
	ck_assert(alph_is_core(a, 'g'));
	ck_assert(!alph_is_core(a, 'N'));
	ck_assert(alph_is_ambiguous(a, 'R'));
	ck_assert(!alph_is_ambiguous(a, 'A'));
	ck_assert(!alph_is_ambiguous(a, 'z'));
	ck_assert(alph_is_wildcard(a, '.'));
	ck_assert(!alph_is_wildcard(a, 'R'));
	alph_release(a);
}
END_TEST

START_TEST(test_alph_dna_complements) {
	ALPH_T *a = alph_dna();
	/* A~T, C~G; ambiguous symbols complement the symbols they comprise */
	const char *pairs[][2] = {{"A", "T"}, {"C", "G"}, {"R", "Y"}, {"M", "K"},
		{"B", "V"}, {"D", "H"}, {"W", "W"}, {"S", "S"}, {"N", "N"}};
	int i;
	for (i = 0; i < 9; i++) {
		int x = alph_index(a, pairs[i][0][0]);
		int y = alph_index(a, pairs[i][1][0]);
		ck_assert_int_eq(alph_complement(a, x), y);
		ck_assert_int_eq(alph_complement(a, y), x);
	}
	ck_assert_int_eq(comp_sym(a, 'A'), 'T');
	ck_assert_int_eq(comp_sym(a, 'R'), 'Y');
	alph_release(a);
}
END_TEST

START_TEST(test_alph_dna_names_colours_aliases) {
	ALPH_T *a = alph_dna();
	int t = alph_index(a, 'T'), n = alph_index(a, 'N');
	ck_assert_str_eq(alph_sym_name(a, 0), "Adenine");
	ck_assert(alph_has_sym_name(a, 0));
	ck_assert_int_eq(alph_colour_r(a, 0), 0xCC);
	ck_assert_int_eq(alph_colour_g(a, 0), 0x00);
	ck_assert_int_eq(alph_colour_b(a, 0), 0x00);
	ck_assert_int_eq(alph_colour(a, t), 0x008000);
	ck_assert_str_eq(alph_aliases(a, t), "U");
	ck_assert_str_eq(alph_aliases(a, n), "X.");
	ck_assert_str_eq(alph_aliases(a, 0), "");
	ck_assert_int_eq(alph_colour(a, n), 0);
	alph_release(a);
}
END_TEST

START_TEST(test_alph_rna_and_protein) {
	ALPH_T *r = alph_rna(), *p = alph_protein();
	ck_assert(strncmp(r->symbols + 1, "ACGU", 4) == 0);
	ck_assert_int_eq(alph_index(r, 'T'), 3);
	ck_assert(alph_is_builtin_rna(r));
	ck_assert(!alph_has_complement(r));
	ck_assert_int_eq(alph_size_pairs(r), 0);
	ck_assert_int_eq(alph_size_full(r), 15);

	ck_assert_int_eq(alph_size_core(p), 20);
	ck_assert_int_eq(alph_size_full(p), 24);
	ck_assert_int_eq(alph_size_ambig(p), 4);
	ck_assert(strncmp(p->symbols + 1, "ACDEFGHIKLMNPQRSTVWY", 20) == 0);
	ck_assert(alph_is_builtin_protein(p));
	ck_assert(!alph_has_complement(p));
	ck_assert_int_eq(alph_wildcard(p), 'X');
	ck_assert_int_eq(alph_index(p, '*'), alph_wild(p));
	ck_assert_int_eq(alph_index(p, '.'), alph_wild(p));
	ck_assert_int_eq(alph_ncomprise(p, alph_index(p, 'B')), 2);
	ck_assert_int_eq(alph_char(p, alph_comprise(p, alph_index(p, 'B'), 0)), 'D');
	ck_assert_int_eq(alph_char(p, alph_comprise(p, alph_index(p, 'B'), 1)), 'N');
	ck_assert_int_eq(alph_ncomprise(p, alph_wild(p)), 20);
	ck_assert_int_eq(alph_index(p, 'Y'), 19);
	alph_release(r);
	alph_release(p);
}
END_TEST

START_TEST(test_alph_is_prime) {
	ALPH_T *a = alph_dna();
	ck_assert(alph_is_prime(a, 'T'));
	ck_assert(!alph_is_prime(a, 'U'));
	ck_assert(alph_is_prime(a, 'N'));
	ck_assert(!alph_is_prime(a, 'X'));
	ck_assert(!alph_is_prime(a, 'z'));
	/* DNA is upper case only, so lower case is accepted as well */
	ck_assert(alph_is_prime(a, 't'));
	ck_assert(!alph_is_prime(a, 'u'));
	alph_release(a);
}
END_TEST

START_TEST(test_alph_generic) {
	ALPH_T *g = alph_generic("xyz");
	ck_assert_int_eq(alph_size_core(g), 3);
	ck_assert_int_eq(alph_size_full(g), 4);
	ck_assert_str_eq(alph_name(g), "xyz");
	ck_assert(strncmp(g->symbols + 1, "xyz", 3) == 0);
	ck_assert_int_eq(alph_wildcard(g), '?');
	ck_assert_int_eq(alph_ncomprise(g, alph_wild(g)), 3);
	ck_assert(!alph_has_complement(g));
	ck_assert(!alph_is_builtin(g));
	ck_assert(alph_is_case_insensitive(g));
	ck_assert_int_eq(alph_index(g, 'Y'), 1);
	alph_release(g);
}
END_TEST

START_TEST(test_alph_hold_release) {
	ALPH_T *a = alph_dna();
	ck_assert_int_eq((int)a->references, 1);
	ck_assert(alph_hold(a) == a);
	ck_assert_int_eq((int)a->references, 2);
	alph_release(a);
	ck_assert_int_eq((int)a->references, 1);
	ck_assert(alph_hold(NULL) == NULL);
	alph_release(a);
}
END_TEST

/* ----------------------------------------------------- alphabet text reader */

START_TEST(test_reader_mini_alphabet) {
	ALPH_T *a = parse(MINI_TEXT);
	int x, w;
	ck_assert(a != NULL);
	ck_assert_str_eq(alph_name(a), "Mini");
	ck_assert_int_eq(alph_size_core(a), 3);
	ck_assert_int_eq(alph_size_full(a), 6);
	ck_assert_int_eq(alph_size_all(a), 5);
	ck_assert_int_eq(alph_size_ambig(a), 3);
	ck_assert_int_eq(alph_size_pairs(a), 1);
	ck_assert(strncmp(a->symbols + 1, "ABC", 3) == 0);
	ck_assert(!alph_extends(a));
	ck_assert(!alph_is_builtin(a));
	ck_assert(alph_is_case_insensitive(a));
	ck_assert_int_eq(alph_colour(a, 0), 0xFF0000);
	ck_assert_int_eq(alph_colour(a, 1), 0x00FF00);
	ck_assert_int_eq(alph_colour(a, 2), 0x0000FF);
	ck_assert_str_eq(alph_sym_name(a, 0), "Alpha");
	ck_assert(!alph_has_sym_name(a, 2));
	ck_assert_int_eq(alph_complement(a, 0), 1);
	ck_assert_int_eq(alph_complement(a, 1), 0);
	ck_assert_int_eq(alph_complement(a, 2), -1);
	/* '?' = ABC is the wildcard; X = AB is its own complement; the gap has no core symbols */
	w = alph_index(a, '?');
	x = alph_index(a, 'X');
	ck_assert_int_eq(w, alph_wild(a));
	ck_assert_int_eq(alph_ncomprise(a, w), 3);
	ck_assert_int_eq(alph_ncomprise(a, x), 2);
	ck_assert_int_eq(alph_complement(a, x), x);
	ck_assert_int_eq(alph_ncomprise(a, alph_index(a, '-')), 0);
	ck_assert_int_eq(alph_ncomprise(a, alph_size_full(a) - 1), 0);
	alph_release(a);
}
END_TEST

START_TEST(test_alph_print_header_and_body) {
	ALPH_T *a = parse(MINI_TEXT);
	char *s = print_to_string(a, true);
	ck_assert_str_eq(s,
		"ALPHABET \"Mini\"\n"
		"A \"Alpha\" FF0000 ~ B \"Beta\" 00FF00\n"
		"C 0000FF\n"
		"? = ABC\n"
		"X = AB\n"
		"- =\n");
	free(s);
	s = print_to_string(a, false);
	ck_assert(starts_with(s, "A \"Alpha\""));
	free(s);
	alph_release(a);
}
END_TEST

START_TEST(test_alph_print_header_flavours) {
	ALPH_T *d = alph_dna(), *r = alph_rna(), *p = alph_protein();
	char *s;
	s = print_to_string(d, true);
	ck_assert(starts_with(s, "ALPHABET \"DNA\" DNA-LIKE\nA \"Adenine\" CC0000 ~ T \"Thymine\" 008000\n"
		"C \"Cytosine\" 0000CC ~ G \"Guanine\" FFB300\n"));
	ck_assert(strstr(s, "N \"Any base\" = ACGT\nX = ACGT\n. = ACGT\n") != NULL);
	ck_assert(strstr(s, "\nU = T\n") != NULL);
	free(s);
	s = print_to_string(r, true);
	ck_assert(starts_with(s, "ALPHABET \"RNA\" RNA-LIKE\n"));
	free(s);
	s = print_to_string(p, true);
	ck_assert(starts_with(s, "ALPHABET \"Protein\" PROTEIN-LIKE\n"));
	free(s);
	alph_release(d);
	alph_release(r);
	alph_release(p);
}
END_TEST

START_TEST(test_alph_print_roundtrip_builtin) {
	/* printing a built-in alphabet and reading it back gives an equal built-in alphabet */
	ALPH_T *orig[3], *back;
	int i;
	orig[0] = alph_dna();
	orig[1] = alph_rna();
	orig[2] = alph_protein();
	for (i = 0; i < 3; i++) {
		char *s = print_to_string(orig[i], true);
		back = parse(s);
		ck_assert(back != NULL);
		assert_same_alph(orig[i], back);
		ck_assert(alph_is_builtin(back));
		free(s);
		alph_release(back);
		alph_release(orig[i]);
	}
}
END_TEST

START_TEST(test_alph_print_xml) {
	ALPH_T *a = parse(PAIRS_TEXT);
	char *s;
	FILE *fp = fopen(UT_OUT, "w+");
	ck_assert(a != NULL);
	alph_print_xml(a, "alphabet", "", " ", fp);
	fclose(fp);
	s = read_file(UT_OUT);
	unlink(UT_OUT);
	ck_assert_str_eq(s,
		"<alphabet name=\"Pairs\">\n"
		" <letter id=\"A\" symbol=\"A\" complement=\"B\" name=\"Alpha\" colour=\"FF0000\"/>\n"
		" <letter id=\"B\" symbol=\"B\" complement=\"A\" name=\"Beta\" colour=\"00FF00\"/>\n"
		" <letter id=\"C\" symbol=\"C\" complement=\"D\" name=\"Gamma\" colour=\"0000FF\"/>\n"
		" <letter id=\"D\" symbol=\"D\" complement=\"C\" colour=\"FFFF00\"/>\n"
		" <letter id=\"x3F\" symbol=\"?\" equals=\"ABCD\"/>\n"
		" <letter id=\"X\" symbol=\"X\" equals=\"AC\" name=\"Either\"/>\n"
		"</alphabet>\n");
	free(s);
	alph_release(a);
}
END_TEST

START_TEST(test_alph_print_xml_like_and_pad) {
	ALPH_T *a = alph_dna();
	char *s;
	FILE *fp = fopen(UT_OUT, "w+");
	alph_print_xml(a, "alph", "\t", "  ", fp);
	fclose(fp);
	s = read_file(UT_OUT);
	unlink(UT_OUT);
	ck_assert(starts_with(s, "\t<alph name=\"DNA\" like=\"dna\">\n\t  <letter id=\"A\" symbol=\"A\" complement=\"T\""));
	ck_assert(strstr(s, "<letter id=\"T\" symbol=\"T\" aliases=\"U\" complement=\"A\"") != NULL);
	ck_assert(strstr(s, "<letter id=\"N\" symbol=\"N\" aliases=\"X.\" equals=\"ACGT\" name=\"Any base\"/>") != NULL);
	ck_assert(strstr(s, "\n\t</alph>\n") != NULL);
	free(s);
	alph_release(a);
}
END_TEST

START_TEST(test_alph_print_json_minimised) {
	ALPH_T *a = parse("ALPHABET \"J\"\nA \"Alpha\" FF0000 ~ B \"Beta\" 00FF00\n");
	FILE *fp = fopen(UT_OUT, "w+");
	JSONWR_T *w;
	char *s;
	ck_assert(a != NULL);
	w = jsonwr_open(fp, true, 0, 0, 0);
	jsonwr_property(w, "alph");
	alph_print_json(a, w);
	jsonwr_close(w);
	fclose(fp);
	s = read_file(UT_OUT);
	unlink(UT_OUT);
	ck_assert_str_eq(s, "{\"alph\":{\"name\":\"J\",\"ncore\":2,\"symbols\":["
		"{\"symbol\":\"A\",\"name\":\"Alpha\",\"colour\":\"FF0000\",\"complement\":\"B\"},"
		"{\"symbol\":\"B\",\"name\":\"Beta\",\"colour\":\"00FF00\",\"complement\":\"A\"},"
		"{\"symbol\":\"?\",\"equals\":\"AB\"}]}}");
	free(s);
	alph_release(a);
}
END_TEST

START_TEST(test_alph_print_json_like_and_aliases) {
	ALPH_T *a = alph_dna();
	FILE *fp = fopen(UT_OUT, "w+");
	JSONWR_T *w = jsonwr_open(fp, true, 0, 0, 0);
	char *s;
	jsonwr_property(w, "alph");
	alph_print_json(a, w);
	jsonwr_close(w);
	fclose(fp);
	s = read_file(UT_OUT);
	unlink(UT_OUT);
	ck_assert(starts_with(s, "{\"alph\":{\"name\":\"DNA\",\"like\":\"dna\",\"ncore\":4,\"symbols\":["));
	ck_assert(strstr(s, "{\"symbol\":\"T\",\"aliases\":\"U\",\"name\":\"Thymine\",\"colour\":\"008000\",\"complement\":\"A\"}") != NULL);
	ck_assert(strstr(s, "{\"symbol\":\"N\",\"aliases\":\"X.\",\"name\":\"Any base\",\"equals\":\"ACGT\"}") != NULL);
	free(s);
	alph_release(a);
}
END_TEST

START_TEST(test_alph_print_xml_like_rna_protein) {
	ALPH_T *r = alph_rna(), *p = alph_protein();
	char *s;
	FILE *fp = fopen(UT_OUT, "w+");
	alph_print_xml(r, "a", "", "", fp);
	fclose(fp);
	s = read_file(UT_OUT);
	ck_assert(starts_with(s, "<a name=\"RNA\" like=\"rna\">\n"));
	/* no complement attribute for an alphabet without complements */
	ck_assert(strstr(s, "complement") == NULL);
	free(s);
	fp = fopen(UT_OUT, "w+");
	alph_print_xml(p, "a", "", "", fp);
	fclose(fp);
	s = read_file(UT_OUT);
	unlink(UT_OUT);
	ck_assert(starts_with(s, "<a name=\"Protein\" like=\"protein\">\n"));
	ck_assert(strstr(s, "<letter id=\"X\" symbol=\"X\" aliases=\"*.\" equals=\"ACDEFGHIKLMNPQRSTVWY\" name=\"Any amino acid\"/>") != NULL);
	free(s);
	alph_release(r);
	alph_release(p);
}
END_TEST

START_TEST(test_alph_print_gap_aliases) {
	ALPH_T *a = parse("ALPHABET \"G\"\nA FF0000\nB 00FF00\n- =\n. =\n");
	char *s;
	int gap;
	ck_assert(a != NULL);
	/* the two gap symbols are one entry: the first in symbol order is the symbol */
	ck_assert_int_eq(alph_size_full(a), 4);
	gap = alph_size_full(a) - 1;
	ck_assert_int_eq(alph_ncomprise(a, gap), 0);
	ck_assert_int_eq(alph_char(a, gap), '-');
	ck_assert_str_eq(alph_aliases(a, gap), ".");
	ck_assert_int_eq(alph_index(a, '.'), gap);
	s = print_to_string(a, true);
	ck_assert_str_eq(s, "ALPHABET \"G\"\nA FF0000\nB 00FF00\n? = AB\n- =\n. =\n");
	free(s);
	alph_release(a);
}
END_TEST

START_TEST(test_reader_ambiguous_symbols_with_same_comprise_merge) {
	ALPH_T *a = parse("ALPHABET \"M\"\nA\nB\nY = AB\nX \"Either\" = AB\n");
	int x;
	ck_assert(a != NULL);
	/* one entry for both; the earlier symbol is primary, the other an alias; the name is kept */
	ck_assert_int_eq(alph_size_ambig(a), 1);
	x = alph_index(a, 'X');
	ck_assert_int_eq(alph_index(a, 'Y'), x);
	ck_assert_int_eq(alph_char(a, x), 'X');
	ck_assert_str_eq(alph_aliases(a, x), "Y");
	ck_assert_str_eq(alph_sym_name(a, x), "Either");
	alph_release(a);
}
END_TEST

START_TEST(test_reader_header_name_warnings) {
	ALPH_READER_T *r;
	PARMSG_T *m;
	ALPH_T *a;
	r = feed("ALPHABET \"0123456789012345678901234567890123456789XYZ\"\nA\n");
	ck_assert_int_eq(drain(r, &m), 1);
	ck_assert_str_eq(m->message, "name of alphabet was too long");
	parmsg_destroy(m);
	a = alph_reader_alphabet(r);
	ck_assert_str_eq(alph_name(a), "0123456789012345678901234567890123456789");
	alph_release(a);
	alph_reader_destroy(r);
	r = feed("ALPHABET \"a\001b\"\nA\n");
	ck_assert_int_eq(drain(r, &m), 1);
	ck_assert_str_eq(m->message, "name of alphabet contained disallowed characters");
	parmsg_destroy(m);
	alph_reader_destroy(r);
	r = feed("ALPHABET \"a\001b0123456789012345678901234567890123456789\"\nA\n");
	ck_assert_int_eq(drain(r, &m), 1);
	ck_assert_str_eq(m->message, "name of alphabet contained disallowed characters and was too long");
	parmsg_destroy(m);
	alph_reader_destroy(r);
}
END_TEST

START_TEST(test_alph_pick_counts_wildcard_alias) {
	ALPH_T *two[2];
	int64_t counts[5] = {1, 1, 1, 1, 4};
	/* X is DNA's wildcard alias (not prime) and protein's prime wildcard; DNA explains the A C G T too */
	two[0] = alph_dna();
	two[1] = alph_protein();
	ck_assert_int_eq(alph_pick(2, two, "ACGTX", counts), 0);
	alph_release(two[0]);
	alph_release(two[1]);
}
END_TEST

START_TEST(test_alph_xml_id) {
	ALPH_T *a = alph_dna();
	STR_T *b = str_create(10);
	ck_assert_str_eq(alph_xml_id(a, alph_index(a, 'A'), b), "A");
	ck_assert_str_eq(alph_xml_id(a, alph_index(a, 'N'), b), "N");
	/* the stand-alone helper also works on digits and punctuation */
	{
		ALPH_T *g = alph_generic("5*");
		ck_assert_str_eq(alph_xml_id(g, 0, b), "n5");
		ck_assert_str_eq(alph_xml_id(g, 1, b), "x2A");
		ck_assert_str_eq(alph_xml_id(g, alph_wild(g), b), "x3F");
		alph_release(g);
	}
	str_destroy(b, false);
	alph_release(a);
}
END_TEST

START_TEST(test_reader_comments_and_blank_lines) {
	ALPH_T *a = parse("# leading comment\n\nALPHABET \"C\" # trailing\n  A  # first\n\n  B\n");
	ck_assert(a != NULL);
	ck_assert_str_eq(alph_name(a), "C");
	ck_assert_int_eq(alph_size_core(a), 2);
	ck_assert_int_eq(alph_size_full(a), 3);
	alph_release(a);
}
END_TEST

START_TEST(test_reader_line_api_matches_update) {
	ALPH_READER_T *r = alph_reader_create();
	ALPH_T *a, *b;
	alph_reader_line(r, "ALPHABET \"Pairs\"");
	alph_reader_line(r, "A \"Alpha\" FF0000 ~ B \"Beta\" 00FF00");
	alph_reader_line(r, "C \"Gamma\" 0000FF ~ D FFFF00");
	alph_reader_line(r, "X \"Either\" = AC");
	alph_reader_done(r);
	a = alph_reader_alphabet(r);
	alph_reader_destroy(r);
	b = parse(PAIRS_TEXT);
	ck_assert(a != NULL && b != NULL);
	assert_same_alph(a, b);
	alph_release(a);
	alph_release(b);
}
END_TEST

START_TEST(test_reader_byte_at_a_time) {
	const char *text = PAIRS_TEXT;
	size_t i, n = strlen(text);
	ALPH_READER_T *r = alph_reader_create();
	ALPH_T *a, *b;
	for (i = 0; i < n; i++) alph_reader_update(r, text + i, 1, i + 1 == n);
	a = alph_reader_alphabet(r);
	alph_reader_destroy(r);
	b = parse(text);
	ck_assert(a != NULL && b != NULL);
	assert_same_alph(a, b);
	alph_release(a);
	alph_release(b);
}
END_TEST

START_TEST(test_reader_crlf_line_endings) {
	ALPH_T *a = parse("ALPHABET \"W\"\r\nA ~ B\r\nC\r\n");
	ck_assert(a != NULL);
	ck_assert_int_eq(alph_size_core(a), 3);
	ck_assert_int_eq(alph_complement(a, 0), 1);
	alph_release(a);
}
END_TEST

START_TEST(test_reader_header_variants) {
	ALPH_T *a = parse("ALPHABET v1 \"Hdr\" PROTEIN-LIKE\n"
		"A\nC\nD\nE\nF\nG\nH\nI\nK\nL\nM\nN\nP\nQ\nR\nS\nT\nV\nW\nY\n");
	ck_assert(a != NULL);
	ck_assert(alph_extends_protein(a));
	ck_assert(!alph_is_builtin(a));
	ck_assert_str_eq(alph_name(a), "Hdr");
	alph_release(a);
	/* no name: the core symbols become the name */
	a = parse("ALPHABET\nB\nA\n");
	ck_assert(a != NULL);
	ck_assert_str_eq(alph_name(a), "AB");
	alph_release(a);
}
END_TEST

START_TEST(test_reader_case_insensitivity) {
	ALPH_T *a = parse("ALPHABET \"l\"\na ~ t\nc ~ g\n");
	ALPH_T *m = parse("ALPHABET \"m\"\nA\na\n");
	ck_assert(a != NULL && m != NULL);
	ck_assert(alph_is_case_insensitive(a));
	ck_assert_int_eq(alph_index(a, 'A'), alph_index(a, 'a'));
	ck_assert(alph_is_prime(a, 'A'));
	ck_assert(alph_is_prime(a, 'a'));
	ck_assert(!alph_is_case_insensitive(m));
	ck_assert_int_eq(alph_size_core(m), 2);
	ck_assert_int_ne(alph_index(m, 'A'), alph_index(m, 'a'));
	alph_release(a);
	alph_release(m);
}
END_TEST

START_TEST(test_reader_aliases) {
	ALPH_T *a = parse("ALPHABET \"al\"\nA ~ B\nC\nA = A\n");
	ALPH_T *b;
	/* "A = A" re-defines A as an ambiguous symbol that is already defined: an error */
	ck_assert(a == NULL);
	b = parse("ALPHABET \"al\"\nA\nB\nZ = A\n? = AB\n");
	ck_assert(b != NULL);
	/* Z is an alias of the core symbol A */
	ck_assert_int_eq(alph_index(b, 'Z'), alph_index(b, 'A'));
	ck_assert_str_eq(alph_aliases(b, 0), "Z");
	alph_release(b);
}
END_TEST

START_TEST(test_reader_missing_wildcard_created) {
	ALPH_T *a = parse("ALPHABET \"nw\"\nA\nB\nC\n");
	ck_assert(a != NULL);
	ck_assert_int_eq(alph_size_full(a), 4);
	ck_assert_int_eq(alph_wildcard(a), '?');
	ck_assert_int_eq(alph_ncomprise(a, alph_wild(a)), 3);
	alph_release(a);
}
END_TEST

START_TEST(test_reader_colours_assigned) {
	ALPH_T *a = parse("ALPHABET \"col\"\nA FF0000\nB\nC\nX = AB\n");
	ck_assert(a != NULL);
	ck_assert_int_eq(alph_colour(a, 0), 0xFF0000);
	/* the generated colours themselves are unspecified: only distinct, non-black and
	 * different from the given one is checked; ambiguous symbols are black */
	ck_assert_int_ne(alph_colour(a, 1), 0);
	ck_assert_int_ne(alph_colour(a, 2), 0);
	ck_assert_int_ne(alph_colour(a, 1), alph_colour(a, 2));
	ck_assert_int_ne(alph_colour(a, 1), 0xFF0000);
	ck_assert_int_ne(alph_colour(a, 2), 0xFF0000);
	ck_assert_int_eq(alph_colour(a, alph_index(a, 'X')), 0);
	alph_release(a);
}
END_TEST

START_TEST(test_reader_names_decoded) {
	ALPH_READER_T *r;
	PARMSG_T *m;
	ALPH_T *a;
	int n;
	/* UTF-8 text in a name is kept as it is */
	a = parse("ALPHABET \"n\"\nA \"caf\xC3\xA9\"\nB\n");
	ck_assert(a != NULL);
	ck_assert_str_eq(alph_sym_name(a, 0), "caf\xC3\xA9");
	alph_release(a);
	/* control characters are dropped with a warning */
	r = feed("ALPHABET \"n\"\nA \"a\001b\"\nB\n");
	n = drain(r, &m);
	ck_assert_int_eq(n, 1);
	ck_assert_int_eq(m->severity, SEVERITY_WARNING);
	ck_assert_str_eq(m->message, "name of A contained disallowed characters");
	parmsg_destroy(m);
	a = alph_reader_alphabet(r);
	ck_assert(a != NULL);
	ck_assert_str_eq(alph_sym_name(a, 0), "ab");
	alph_release(a);
	alph_reader_destroy(r);
	/* names are cut at 40 characters with a warning */
	r = feed("ALPHABET \"n\"\nA \"0123456789012345678901234567890123456789XYZ\"\nB\n");
	n = drain(r, &m);
	ck_assert_int_eq(n, 1);
	ck_assert_str_eq(m->message, "name of A was too long");
	parmsg_destroy(m);
	a = alph_reader_alphabet(r);
	ck_assert_str_eq(alph_sym_name(a, 0), "0123456789012345678901234567890123456789");
	alph_release(a);
	alph_reader_destroy(r);
	/* a name of 40 characters is fine */
	r = feed("ALPHABET \"n\"\nA \"0123456789012345678901234567890123456789\"\nB\n");
	ck_assert_int_eq(drain(r, &m), 0);
	alph_reader_destroy(r);
}
END_TEST

START_TEST(test_reader_error_duplicate_core) {
	ALPH_READER_T *r = feed("ALPHABET \"E\"\nA\nA\n");
	PARMSG_T *m;
	ck_assert(alph_reader_had_error(r));
	ck_assert(!alph_reader_had_warning(r));
	ck_assert(alph_reader_has_message(r));
	ck_assert_int_eq(drain(r, &m), 1);
	ck_assert_int_eq(m->severity, SEVERITY_ERROR);
	ck_assert_str_eq(m->message, "core symbol A is already defined");
	ck_assert_int_eq((int)m->line, 2);
	parmsg_destroy(m);
	ck_assert(!alph_reader_has_message(r));
	ck_assert(alph_reader_alphabet(r) == NULL);
	alph_reader_destroy(r);
}
END_TEST

START_TEST(test_reader_error_missing_header) {
	ALPH_READER_T *r = feed("A\nB\n");
	PARMSG_T *m;
	ck_assert(alph_reader_had_error(r));
	ck_assert_int_eq(drain(r, &m), 1);
	ck_assert_str_eq(m->message, "no header line");
	parmsg_destroy(m);
	ck_assert(alph_reader_alphabet(r) == NULL);
	alph_reader_destroy(r);
}
END_TEST

START_TEST(test_reader_error_undefined_comprise) {
	ALPH_READER_T *r = feed("ALPHABET \"E\"\nA\nX = AB\n");
	PARMSG_T *m;
	ck_assert(alph_reader_had_error(r));
	ck_assert_int_eq(drain(r, &m), 1);
	ck_assert_str_eq(m->message, "required core symbol B has not been defined");
	parmsg_destroy(m);
	alph_reader_destroy(r);
}
END_TEST

START_TEST(test_reader_error_reserved_wildcard) {
	ALPH_READER_T *r = feed("ALPHABET \"E\"\n?\nA\n");
	PARMSG_T *m;
	ck_assert(alph_reader_had_error(r));
	ck_assert(drain(r, &m) >= 1);
	ck_assert(strstr(m->message, "'?' is reserved as a wildcard") != NULL);
	parmsg_destroy(m);
	alph_reader_destroy(r);
	/* as an ambiguous symbol '?' must comprise all core symbols */
	r = feed("ALPHABET \"E\"\nA\nB\n? = A\n");
	ck_assert(alph_reader_had_error(r));
	ck_assert(drain(r, &m) >= 1);
	ck_assert_msg(strstr(m->message, "wildcard") != NULL, "message: %s", m->message);
	parmsg_destroy(m);
	alph_reader_destroy(r);
}
END_TEST

START_TEST(test_reader_warning_duplicate_comprise) {
	ALPH_READER_T *r = feed("ALPHABET \"W\"\nA\nB\nX = AAB\n");
	PARMSG_T *m;
	ALPH_T *a;
	ck_assert(alph_reader_had_warning(r));
	ck_assert(!alph_reader_had_error(r));
	ck_assert_int_eq(drain(r, &m), 1);
	ck_assert_int_eq(m->severity, SEVERITY_WARNING);
	ck_assert_str_eq(m->message, "ambiguous symbol X has a duplication in the comprising symbols");
	parmsg_destroy(m);
	a = alph_reader_alphabet(r);
	ck_assert(a != NULL);
	ck_assert_int_eq(alph_ncomprise(a, alph_index(a, 'X')), 2);
	alph_release(a);
	alph_reader_destroy(r);
}
END_TEST

START_TEST(test_reader_error_undefined_complement) {
	ALPH_READER_T *r = alph_reader_create();
	PARMSG_T *m;
	alph_reader_header(r, 1, "E", 0);
	alph_reader_core(r, 'A', NULL, "A", 0, 'Z');
	alph_reader_core(r, 'B', NULL, "B", 0, '\0');
	alph_reader_done(r);
	ck_assert(alph_reader_had_error(r));
	ck_assert_int_eq(drain(r, &m), 1);
	ck_assert_str_eq(m->message, "core symbol A has complement Z which has not been defined");
	parmsg_destroy(m);
	ck_assert(alph_reader_alphabet(r) == NULL);
	alph_reader_destroy(r);
}
END_TEST

START_TEST(test_reader_error_unmatched_line) {
	ALPH_READER_T *r = feed("ALPHABET \"E\"\nA\n!!! ???\n");
	PARMSG_T *m;
	ck_assert(alph_reader_had_error(r));
	ck_assert_int_eq(drain(r, &m), 1);
	ck_assert(strstr(m->message, "did not match any expected patterns") != NULL);
	ck_assert(strstr(m->message, "!!! ???") != NULL);
	parmsg_destroy(m);
	alph_reader_destroy(r);
}
END_TEST

START_TEST(test_reader_error_extension_checks) {
	ALPH_READER_T *r = feed("ALPHABET \"E\" DNA-LIKE\nA ~ T\n");
	PARMSG_T *m;
	int n;
	ck_assert(alph_reader_had_error(r));
	n = drain(r, &m);
	ck_assert(n >= 1);
	ck_assert_str_eq(m->message, "not like DNA alphabet as C is not defined");
	parmsg_destroy(m);
	alph_reader_destroy(r);
	r = feed("ALPHABET \"E\" DNA-LIKE\nA ~ C\nG ~ T\n");
	ck_assert(alph_reader_had_error(r));
	n = drain(r, &m);
	ck_assert(n >= 1);
	ck_assert_str_eq(m->message, "not like DNA alphabet as A complement rules are incorrect");
	parmsg_destroy(m);
	alph_reader_destroy(r);
}
END_TEST

START_TEST(test_reader_alphabet_not_ready_until_done) {
	ALPH_READER_T *r = alph_reader_create();
	alph_reader_line(r, "ALPHABET \"P\"");
	alph_reader_line(r, "A");
	ck_assert(alph_reader_alphabet(r) == NULL);
	alph_reader_done(r);
	{
		ALPH_T *a = alph_reader_alphabet(r);
		ck_assert(a != NULL);
		ck_assert_int_eq(alph_size_core(a), 1);
		alph_release(a);
	}
	alph_reader_destroy(r);
}
END_TEST

START_TEST(test_reader_api_builtin_style_input) {
	ALPH_READER_T *r = alph_reader_create();
	ALPH_T *a;
	alph_reader_header(r, 1, "Api", ALPH_FLAG_EXTENDS_RNA);
	alph_reader_core(r, 'A', NULL, "Adenine", 0xCC0000, '\0');
	alph_reader_core(r, 'U', "T", "Uracil", 0x008000, '\0');
	alph_reader_core(r, 'C', NULL, "Cytosine", 0x0000CC, '\0');
	alph_reader_core(r, 'G', NULL, "Guanine", 0xFFB300, '\0');
	alph_reader_ambig(r, 'N', "X", "Any", -1, "UGCA");
	alph_reader_done(r);
	ck_assert(!alph_reader_had_error(r));
	a = alph_reader_alphabet(r);
	ck_assert(a != NULL);
	/* core symbols are stored sorted; the comprise list is normalised */
	ck_assert(strncmp(a->symbols + 1, "ACGU", 4) == 0);
	ck_assert_int_eq(alph_index(a, 'T'), 3);
	ck_assert_int_eq(alph_index(a, 'X'), 4);
	ck_assert_int_eq(alph_ncomprise(a, 4), 4);
	alph_release(a);
	alph_reader_destroy(r);
}
END_TEST

START_TEST(test_alph_load_file) {
	ALPH_T *a, *p = alph_protein();
	char *s = print_to_string(p, true);
	write_file(UT_ALPH, s);
	free(s);
	/* the protein text is longer than the 100 byte read chunks of alph_load */
	a = alph_load(UT_ALPH, false);
	ck_assert(a != NULL);
	assert_same_alph(a, p);
	alph_release(a);
	alph_release(p);
	write_file(UT_ALPH, "ALPHABET \"Z\"\nA\nA\n");
	ck_assert(alph_load(UT_ALPH, false) == NULL);
	unlink(UT_ALPH);
	ck_assert(alph_load("ut_alphabet_bg_no_such_file.txt", false) == NULL);
}
END_TEST

/* ------------------------------------------- alph_equal / subset / testing */

START_TEST(test_alph_equal_cases) {
	ALPH_T *d1 = alph_dna(), *d2 = alph_dna(), *r = alph_rna();
	ck_assert(alph_equal(d1, d1));
	ck_assert(alph_equal(d1, d2));
	ck_assert(!alph_equal(d1, r));
	ck_assert(!alph_equal(d1, NULL));
	ck_assert(!alph_equal(NULL, d1));
	ck_assert(!alph_equal(NULL, NULL));
	alph_release(d1);
	alph_release(d2);
	alph_release(r);
}
END_TEST

/* A case where only the comprising symbols differ is left out: alph_equal
 * wrongly returns true for it (bug 2 in bugs-alphabet_bg.md). */
START_TEST(test_alph_equal_differs_in_fields) {
	ALPH_T *a = parse(PAIRS_TEXT);
	ALPH_T *rename = parse("ALPHABET \"Other\"\nA \"Alpha\" FF0000 ~ B \"Beta\" 00FF00\n"
		"C \"Gamma\" 0000FF ~ D FFFF00\nX \"Either\" = AC\n");
	ALPH_T *recolour = parse("ALPHABET \"Pairs\"\nA \"Alpha\" FF0001 ~ B \"Beta\" 00FF00\n"
		"C \"Gamma\" 0000FF ~ D FFFF00\nX \"Either\" = AC\n");
	ALPH_T *rename_sym = parse("ALPHABET \"Pairs\"\nA \"Alpha\" FF0000 ~ B \"Bet\" 00FF00\n"
		"C \"Gamma\" 0000FF ~ D FFFF00\nX \"Either\" = AC\n");
	ALPH_T *fewer = parse("ALPHABET \"Pairs\"\nA \"Alpha\" FF0000 ~ B \"Beta\" 00FF00\n"
		"C \"Gamma\" 0000FF ~ D FFFF00\n");
	ALPH_T *same = parse(PAIRS_TEXT);
	ck_assert(alph_equal(a, same));
	ck_assert(!alph_equal(a, rename));
	ck_assert(!alph_equal(a, recolour));
	ck_assert(!alph_equal(a, rename_sym));
	ck_assert(!alph_equal(a, fewer));
	alph_release(a);
	alph_release(rename);
	alph_release(recolour);
	alph_release(rename_sym);
	alph_release(fewer);
	alph_release(same);
}
END_TEST

START_TEST(test_alph_core_subset) {
	ALPH_T *dna = alph_dna(), *rna = alph_rna();
	ALPH_T *acg = alph_generic("ACG");
	ALPH_T *acgx = alph_generic("ACGX");
	ALPH_T *dna2 = alph_dna();
	ck_assert_int_eq(alph_core_subset(dna, dna2), 1);
	/* ACG without complements inside DNA which has them */
	ck_assert_int_eq(alph_core_subset(acg, dna), -1);
	/* X is not a core symbol of DNA */
	ck_assert_int_eq(alph_core_subset(acgx, dna), 0);
	/* DNA's T is an alias of RNA's U: subset but RNA has no complement */
	ck_assert_int_eq(alph_core_subset(dna, rna), -1);
	ck_assert_int_eq(alph_core_subset(rna, dna), -1);
	/* DNA is not contained in ACG */
	ck_assert_int_eq(alph_core_subset(dna, acg), 0);
	alph_release(dna);
	alph_release(dna2);
	alph_release(rna);
	alph_release(acg);
	alph_release(acgx);
}
END_TEST

START_TEST(test_alph_pick_and_guess) {
	ALPH_T *g, *d;
	ALPH_T *two[2];
	int64_t ten[4] = {10, 10, 10, 10};
	int64_t ones[20] = {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1};
	ALPH_T *rna = alph_rna(), *dna = alph_dna(), *prot = alph_protein();
	ALPH_T *three[3];
	three[0] = rna; three[1] = dna; three[2] = prot;
	/* ACGT: DNA ties RNA on score but has more prime symbols */
	ck_assert_int_eq(alph_pick(3, three, "ACGT", ten), 1);
	/* ACGU: RNA wins and the rest score lower */
	ck_assert_int_eq(alph_pick(3, three, "ACGU", ten), 0);
	ck_assert_int_eq(alph_pick(3, three, "ACDEFGHIKLMNPQRSTVWY", ones), 2);
	/* lower case DNA symbols */
	ck_assert_int_eq(alph_pick(3, three, "acgt", ten), 1);
	alph_release(rna);
	alph_release(dna);
	alph_release(prot);
	/* a two letter alphabet explains only a quarter of the symbols */
	two[0] = alph_generic("AB");
	two[1] = alph_dna();
	ck_assert_int_eq(alph_pick(2, two, "ACGT", ten), 1);
	alph_release(two[0]);
	alph_release(two[1]);
	g = alph_guess("ACGT", ten);
	ck_assert(alph_is_builtin_dna(g));
	alph_release(g);
	g = alph_guess("ACGU", ten);
	ck_assert(alph_is_builtin_rna(g));
	alph_release(g);
	d = alph_guess("ACDEFGHIKLMNPQRSTVWY", ones);
	ck_assert(alph_is_builtin_protein(d));
	alph_release(d);
}
END_TEST

START_TEST(test_alph_test_progressive_guess) {
	ALPH_T *a = NULL;
	ck_assert(alph_test(&a, 0, 'a'));
	ck_assert(!alph_test(&a, 0, 'x'));
	ck_assert(alph_test(&a, 1, 'C'));
	ck_assert(!alph_test(&a, 1, 'D'));
	ck_assert(alph_test(&a, 2, 'G'));
	ck_assert(a == NULL);
	ck_assert(!alph_test(&a, 2, 'T'));
	ck_assert(alph_test(&a, 3, 'T'));
	ck_assert(alph_is_builtin_dna(a));
	alph_release(a);
	a = NULL;
	ck_assert(alph_test(&a, 3, 'u'));
	ck_assert(alph_is_builtin_rna(a));
	alph_release(a);
	a = NULL;
	ck_assert(!alph_test(&a, 3, 'x'));
	ck_assert(a == NULL);
	ck_assert(alph_test(&a, 2, 'd'));
	ck_assert(alph_is_builtin_protein(a));
	alph_release(a);
}
END_TEST

START_TEST(test_alph_test_with_known_alphabet) {
	ALPH_T *a = alph_dna();
	ck_assert(alph_test(&a, 0, 'A'));
	ck_assert(alph_test(&a, 3, 'T'));
	ck_assert(!alph_test(&a, 3, 'A'));
	ck_assert(alph_test(&a, 2, 'g'));
	/* position 4 is past the last core symbol */
	ck_assert(!alph_test(&a, 4, 'N'));
	alph_release(a);
}
END_TEST

START_TEST(test_alph_type_strings) {
	ALPH_T *a;
	a = alph_type("ACGT", 100);
	ck_assert(a != NULL && alph_is_builtin_dna(a));
	alph_release(a);
	a = alph_type("acgu", 100);
	ck_assert(a != NULL && alph_is_builtin_rna(a));
	alph_release(a);
	a = alph_type("ACDEFGHIKLMNPQRSTVWY", 100);
	ck_assert(a != NULL && alph_is_builtin_protein(a));
	alph_release(a);
	ck_assert(alph_type("ACGTA", 100) == NULL);
	ck_assert(alph_type("ACG", 100) == NULL);
	ck_assert(alph_type("ACTG", 100) == NULL);
	ck_assert(alph_type("", 100) == NULL);
	/* max cuts the string short: three letters never identify DNA */
	ck_assert(alph_type("ACGT", 3) == NULL);
	ck_assert(alph_type("ACDEFGHIKLMNPQRSTVW", 100) == NULL);
}
END_TEST

START_TEST(test_alph_check_symbols) {
	ALPH_T *a = alph_dna();
	ck_assert(alph_check(a, "ACGT"));
	ck_assert(!alph_check(a, "ACG"));
	ck_assert(!alph_check(a, "ACTG"));
	ck_assert(!alph_check(a, "ACGTN"));
	alph_release(a);
}
END_TEST

/* ------------------------------------------------------- sequence helpers */

START_TEST(test_alph_string_and_ambiguous_count) {
	ALPH_T *a = alph_dna();
	STR_T *b = str_create(10);
	ck_assert_str_eq(alph_string(a, b), "ACGT");
	str_destroy(b, false);
	/* N, R, '.' and x (alias of N) are ambiguous; ? and z are unknown */
	ck_assert_int_eq(get_num_ambiguous_letters(a, "ACNRT.xz?", 9), 4);
	ck_assert_int_eq(get_num_ambiguous_letters(a, "ACNRT.xz?", 3), 1);
	ck_assert_int_eq(get_num_ambiguous_letters(a, "ACGT", 4), 0);
	alph_release(a);
}
END_TEST

START_TEST(test_translate_seq_flags) {
	ALPH_T *a = alph_dna();
	char s1[] = "acgtnuX.?z-", s2[] = "acgtnuX.?z-", s3[] = "acgtnuX.?z-", s4[] = "acgtnuX.?z-";
	char s0[] = "acgtnuX.?z-";
	translate_seq(a, s0, 0);
	ck_assert_str_eq(s0, "acgtnuX.?z-");
	translate_seq(a, s1, ALPH_NO_ALIASES);
	ck_assert_str_eq(s1, "ACGTNTNN?z-");
	translate_seq(a, s2, ALPH_NO_AMBIGS);
	ck_assert_str_eq(s2, "acgtNuNN?z-");
	translate_seq(a, s3, ALPH_NO_UNKNOWN);
	ck_assert_str_eq(s3, "acgtnuX.NNN");
	translate_seq(a, s4, ALPH_NO_ALIASES | ALPH_NO_AMBIGS | ALPH_NO_UNKNOWN);
	ck_assert_str_eq(s4, "ACGTNTNNNNN");
	alph_release(a);
}
END_TEST

START_TEST(test_invcomp_seq) {
	ALPH_T *a = alph_dna();
	char even[] = "AACG", odd[] = "ACG", one[] = "A", amb[] = "RYN", lower[] = "acgT", lower2[] = "acgT";
	invcomp_seq(a, even, 4, false);
	ck_assert_str_eq(even, "CGTT");
	invcomp_seq(a, odd, 3, false);
	ck_assert_str_eq(odd, "CGT");
	invcomp_seq(a, one, 1, false);
	ck_assert_str_eq(one, "T");
	invcomp_seq(a, amb, 3, false);
	ck_assert_str_eq(amb, "NRY");
	invcomp_seq(a, lower, 4, false);
	ck_assert_str_eq(lower, "ACGT");
	/* preserve_case keeps the case of the source symbol */
	invcomp_seq(a, lower2, 4, true);
	ck_assert_str_eq(lower2, "Acgt");
	alph_release(a);
}
END_TEST

START_TEST(test_invcomp_seq_is_involution) {
	ALPH_T *a = alph_dna();
	char s[] = "ACGGTTACCAGTRYNSWKMBDHV";
	char orig[sizeof(s)];
	strcpy(orig, s);
	invcomp_seq(a, s, strlen(s), false);
	ck_assert_str_ne(s, orig);
	invcomp_seq(a, s, strlen(s), false);
	ck_assert_str_eq(s, orig);
	alph_release(a);
}
END_TEST

START_TEST(test_is_palindrome) {
	ALPH_T *a = alph_dna();
	char acgt[] = "ACGT", aacg[] = "AACG", gc[] = "GC", at[] = "AT", aa[] = "AA", empty[] = "";
	char gaattc[] = "GAATTC", gaatcc[] = "GAATCC";
	ck_assert(is_palindrome(a, acgt));
	ck_assert(!is_palindrome(a, aacg));
	ck_assert(is_palindrome(a, gc));
	ck_assert(is_palindrome(a, at));
	ck_assert(!is_palindrome(a, aa));
	ck_assert(is_palindrome(a, empty));
	ck_assert(is_palindrome(a, gaattc));
	ck_assert(!is_palindrome(a, gaatcc));
	alph_release(a);
}
END_TEST

START_TEST(test_seq2r_encoding) {
	ALPH_T *a = alph_dna();
	char seq[] = "AcgTNz";
	uint8_t res[6];
	int i;
	int want[6] = {0, 1, 2, 3, 4, 4};
	seq2r(a, res, seq, 6);
	for (i = 0; i < 6; i++) ck_assert_int_eq(res[i], want[i]);
	alph_release(a);
}
END_TEST

/* ------------------------------------------------ frequency / Markov arrays */

START_TEST(test_calc_ambigs_linear) {
	ALPH_T *a = alph_dna();
	double core[4] = {0.1, 0.2, 0.3, 0.4};
	ARRAY_T *arr = make_array(4, core);
	int i, j;
	calc_ambigs(a, false, arr);
	ck_assert_int_eq(get_array_length(arr), 15);
	for (i = 0; i < 4; i++) MEME_UT_ASSERT_NEAR(get_array_item(i, arr), core[i], 1e-15);
	for (i = 0; i < NDNA_AMBIG; i++) {
		double want = 0;
		for (j = 0; DNA_AMBIG[i][1][j]; j++) want += core[alph_index(a, DNA_AMBIG[i][1][j])];
		MEME_UT_ASSERT_NEAR(get_array_item(alph_index(a, DNA_AMBIG[i][0][0]), arr), want, 1e-12);
	}
	free_array(arr);
	alph_release(a);
}
END_TEST

START_TEST(test_average_freq_with_complement) {
	ALPH_T *a = alph_dna();
	double v[4] = {0.1, 0.2, 0.3, 0.4};
	ARRAY_T *arr = make_array(4, v);
	average_freq_with_complement(a, arr);
	MEME_UT_ASSERT_NEAR(get_array_item(0, arr), 0.25, 1e-15); /* (A+T)/2 */
	MEME_UT_ASSERT_NEAR(get_array_item(3, arr), 0.25, 1e-15);
	MEME_UT_ASSERT_NEAR(get_array_item(1, arr), 0.25, 1e-15); /* (C+G)/2 */
	MEME_UT_ASSERT_NEAR(get_array_item(2, arr), 0.25, 1e-15);
	free_array(arr);
	/* asymmetric values: pair (0.1, 0.5) -> 0.3 */
	{
		double w[4] = {0.1, 0.2, 0.2, 0.5};
		arr = make_array(4, w);
		average_freq_with_complement(a, arr);
		MEME_UT_ASSERT_NEAR(get_array_item(0, arr), 0.3, 1e-15);
		MEME_UT_ASSERT_NEAR(get_array_item(3, arr), 0.3, 1e-15);
		MEME_UT_ASSERT_NEAR(get_array_item(1, arr), 0.2, 1e-15);
		free_array(arr);
	}
	/* an alphabet with no complements is left alone */
	{
		ALPH_T *r = alph_rna();
		arr = make_array(4, v);
		average_freq_with_complement(r, arr);
		MEME_UT_ASSERT_NEAR(get_array_item(0, arr), 0.1, 1e-15);
		MEME_UT_ASSERT_NEAR(get_array_item(3, arr), 0.4, 1e-15);
		free_array(arr);
		alph_release(r);
	}
	alph_release(a);
}
END_TEST

START_TEST(test_average_rc_markov_model_order0) {
	ALPH_T *a = alph_dna();
	double v[4] = {0.1, 0.2, 0.3, 0.4};
	ARRAY_T *arr = make_array(4, v);
	average_rc_markov_model(a, 0, arr);
	MEME_UT_ASSERT_NEAR(get_array_item(0, arr), 0.25, 1e-15);
	MEME_UT_ASSERT_NEAR(get_array_item(3, arr), 0.25, 1e-15);
	MEME_UT_ASSERT_NEAR(get_array_item(1, arr), 0.25, 1e-15);
	MEME_UT_ASSERT_NEAR(get_array_item(2, arr), 0.25, 1e-15);
	free_array(arr);
	alph_release(a);
}
END_TEST

START_TEST(test_average_rc_markov_model_order1) {
	ALPH_T *a = alph_dna();
	double v[20];
	double want[20];
	ARRAY_T *arr;
	int x, y, i;
	for (i = 0; i < 20; i++) v[i] = 0.01 * (i + 1);
	arr = make_array(20, v);
	average_rc_markov_model(a, 1, arr);
	/* order 0 entries: average with the complement base; indices A=0 C=1 G=2 T=3 */
	for (x = 0; x < 4; x++) want[x] = (v[x] + v[3 - x]) / 2;
	/* order 1 entries: p(xy) averaged with p(comp(y) comp(x)) */
	for (x = 0; x < 4; x++) {
		for (y = 0; y < 4; y++) {
			int rc = 4 + 4 * (3 - y) + (3 - x);
			want[4 + 4 * x + y] = (v[4 + 4 * x + y] + v[rc]) / 2;
		}
	}
	for (i = 0; i < 20; i++) MEME_UT_ASSERT_NEAR(get_array_item(i, arr), want[i], 1e-12);
	/* applying it twice changes nothing */
	average_rc_markov_model(a, 1, arr);
	for (i = 0; i < 20; i++) MEME_UT_ASSERT_NEAR(get_array_item(i, arr), want[i], 1e-12);
	free_array(arr);
	alph_release(a);
}
END_TEST

START_TEST(test_complement_swap_freqs_same_array) {
	ALPH_T *a = alph_dna();
	double v[4] = {1, 2, 3, 4};
	ARRAY_T *arr = make_array(4, v);
	complement_swap_freqs(a, arr, arr);
	MEME_UT_ASSERT_NEAR(get_array_item(0, arr), 4, 0);
	MEME_UT_ASSERT_NEAR(get_array_item(1, arr), 3, 0);
	MEME_UT_ASSERT_NEAR(get_array_item(2, arr), 2, 0);
	MEME_UT_ASSERT_NEAR(get_array_item(3, arr), 1, 0);
	free_array(arr);
	alph_release(a);
}
END_TEST

START_TEST(test_complement_swap_freqs_two_arrays) {
	ALPH_T *a = alph_dna();
	double v1[4] = {1, 2, 3, 4}, v2[4] = {5, 6, 7, 8};
	ARRAY_T *a1 = make_array(4, v1), *a2 = make_array(4, v2);
	complement_swap_freqs(a, a1, a2);
	/* each array receives the complement of the other */
	MEME_UT_ASSERT_NEAR(get_array_item(0, a1), 8, 0);
	MEME_UT_ASSERT_NEAR(get_array_item(1, a1), 7, 0);
	MEME_UT_ASSERT_NEAR(get_array_item(2, a1), 6, 0);
	MEME_UT_ASSERT_NEAR(get_array_item(3, a1), 5, 0);
	MEME_UT_ASSERT_NEAR(get_array_item(0, a2), 4, 0);
	MEME_UT_ASSERT_NEAR(get_array_item(1, a2), 3, 0);
	MEME_UT_ASSERT_NEAR(get_array_item(2, a2), 2, 0);
	MEME_UT_ASSERT_NEAR(get_array_item(3, a2), 1, 0);
	free_array(a1);
	free_array(a2);
	alph_release(a);
}
END_TEST

START_TEST(test_complement_swap_freqs_recomputes_ambigs) {
	ALPH_T *a = alph_dna();
	ARRAY_T *arr = allocate_array(15);
	int i;
	init_array(0.0, arr);
	for (i = 0; i < 4; i++) set_array_item(i, 0.1 * (i + 1), arr);
	complement_swap_freqs(a, arr, arr);
	/* after the swap A=0.4 C=0.3 G=0.2 T=0.1; R = A+G */
	MEME_UT_ASSERT_NEAR(get_array_item(alph_index(a, 'R'), arr), 0.6, 1e-12);
	MEME_UT_ASSERT_NEAR(get_array_item(alph_index(a, 'N'), arr), 1.0, 1e-12);
	free_array(arr);
	alph_release(a);
}
END_TEST

START_TEST(test_dist_ambigs) {
	ALPH_T *a = alph_dna();
	ARRAY_T *arr = allocate_array(15);
	int i;
	/* log2 counts: every core symbol has count 4 and N (all four) also has count 4 */
	for (i = 0; i < 15; i++) set_array_item(i, LOG_ZERO, arr);
	for (i = 0; i < 4; i++) set_array_item(i, 2.0, arr);
	set_array_item(alph_index(a, 'N'), 2.0, arr);
	dist_ambigs(a, arr);
	/* N's 4 counts split into 1 per core symbol: 4 + 1 = 5 */
	for (i = 0; i < 4; i++) MEME_UT_ASSERT_NEAR(get_array_item(i, arr), log(5.0) / log(2.0), 1e-9);
	for (i = 4; i < 15; i++) MEME_UT_ASSERT_NEAR(get_array_item(i, arr), LOG_ZERO, 0);
	free_array(arr);
	alph_release(a);
}
END_TEST

START_TEST(test_dist_ambigs_two_symbol_ambiguity) {
	ALPH_T *a = alph_dna();
	ARRAY_T *arr = allocate_array(15);
	int i;
	for (i = 0; i < 15; i++) set_array_item(i, LOG_ZERO, arr);
	/* R = {A,G} holds 6 counts: 3 go to each of A and G, which start empty */
	set_array_item(alph_index(a, 'R'), log(6.0) / log(2.0), arr);
	dist_ambigs(a, arr);
	MEME_UT_ASSERT_NEAR(get_array_item(alph_index(a, 'A'), arr), log(3.0) / log(2.0), 1e-9);
	MEME_UT_ASSERT_NEAR(get_array_item(alph_index(a, 'G'), arr), log(3.0) / log(2.0), 1e-9);
	ck_assert(get_array_item(alph_index(a, 'C'), arr) < LOG_ZERO / 2);
	free_array(arr);
	alph_release(a);
}
END_TEST

START_TEST(test_get_uniform_frequencies) {
	ALPH_T *a = alph_dna(), *p = alph_protein();
	ARRAY_T *f = get_uniform_frequencies(a, NULL);
	int i;
	ck_assert_int_eq(get_array_length(f), 4);
	for (i = 0; i < 4; i++) MEME_UT_ASSERT_NEAR(get_array_item(i, f), 0.25, 1e-15);
	free_array(f);
	/* an existing array that is too short is grown */
	f = allocate_array(2);
	f = get_uniform_frequencies(p, f);
	ck_assert_int_eq(get_array_length(f), 20);
	MEME_UT_ASSERT_NEAR(get_array_item(19, f), 0.05, 1e-15);
	free_array(f);
	alph_release(a);
	alph_release(p);
}
END_TEST

START_TEST(test_get_nrdb_frequencies) {
	ALPH_T *a = alph_dna(), *p = alph_protein(), *g = alph_generic("ab");
	ARRAY_T *f = get_nrdb_frequencies(a, NULL);
	double sum = 0;
	int i;
	ck_assert_int_eq(get_array_length(f), 4);
	for (i = 0; i < 4; i++) sum += get_array_item(i, f);
	MEME_UT_ASSERT_NEAR(sum, 1.0, 1e-12);
	/* A and T are the most common bases in the non-redundant database, C the least */
	ck_assert(get_array_item(0, f) > get_array_item(3, f));
	ck_assert(get_array_item(3, f) > get_array_item(2, f));
	ck_assert(get_array_item(2, f) > get_array_item(1, f));
	free_array(f);
	f = get_nrdb_frequencies(p, NULL);
	ck_assert_int_eq(get_array_length(f), 20);
	sum = 0;
	for (i = 0; i < 20; i++) sum += get_array_item(i, f);
	MEME_UT_ASSERT_NEAR(sum, 1.0, 1e-12);
	/* leucine is the most common amino acid */
	for (i = 0; i < 20; i++) ck_assert(get_array_item(i, f) <= get_array_item(alph_index(p, 'L'), f));
	free_array(f);
	/* an array that is too short is resized in place */
	f = allocate_array(1);
	f = get_nrdb_frequencies(a, f);
	ck_assert_int_eq(get_array_length(f), 4);
	free_array(f);
	ck_assert(get_nrdb_frequencies(g, NULL) == NULL);
	alph_release(a);
	alph_release(p);
	alph_release(g);
}
END_TEST

START_TEST(test_get_mast_frequencies) {
	ALPH_T *a = alph_dna(), *p = alph_protein(), *g = alph_generic("ab");
	ARRAY_T *f = get_mast_frequencies(a, false, false);
	double sum = 0;
	int i;
	ck_assert_int_eq(get_array_length(f), 4);
	for (i = 0; i < 4; i++) sum += get_array_item(i, f);
	/* the four core entries hold almost all of the probability (the sum is not 1) */
	ck_assert(sum > 0.99 && sum < 1.0);
	free_array(f);
	f = get_mast_frequencies(a, true, false);
	ck_assert_int_eq(get_array_length(f), 15);
	/* N is rare but non-zero; entries absent from the table stay zero */
	ck_assert(get_array_item(alph_index(a, 'N'), f) > 0);
	ck_assert(get_array_item(alph_index(a, 'N'), f) < 0.01);
	free_array(f);
	/* pins the current output: values copied from the table in alphabet.c */
	f = get_mast_frequencies(a, false, false);
	MEME_UT_ASSERT_NEAR(get_array_item(0, f), 0.281475655, 1e-12);
	MEME_UT_ASSERT_NEAR(get_array_item(1, f), 0.221785822, 1e-12);
	MEME_UT_ASSERT_NEAR(get_array_item(2, f), 0.228634607, 1e-12);
	MEME_UT_ASSERT_NEAR(get_array_item(3, f), 0.267048106, 1e-12);
	free_array(f);
	/* pins the table values in alphabet.c; translate selects a different protein table
	 * (X is far more common) */
	f = get_mast_frequencies(p, true, false);
	MEME_UT_ASSERT_NEAR(get_array_item(alph_index(p, 'X'), f), 0.000941980, 1e-12);
	free_array(f);
	f = get_mast_frequencies(p, true, true);
	MEME_UT_ASSERT_NEAR(get_array_item(alph_index(p, 'X'), f), 0.02720962, 1e-12);
	free_array(f);
	ck_assert(get_mast_frequencies(g, false, false) == NULL);
	alph_release(a);
	alph_release(p);
	alph_release(g);
}
END_TEST

START_TEST(test_normalize_frequencies_pseudocount) {
	ALPH_T *a = alph_dna();
	double v[4] = {1, 2, 3, 4};
	ARRAY_T *f = make_array(4, v);
	normalize_frequencies(a, f, 1.0);
	/* (v + 1) / (10 + 4) */
	MEME_UT_ASSERT_NEAR(get_array_item(0, f), 2.0 / 14, 1e-12);
	MEME_UT_ASSERT_NEAR(get_array_item(1, f), 3.0 / 14, 1e-12);
	MEME_UT_ASSERT_NEAR(get_array_item(2, f), 4.0 / 14, 1e-12);
	MEME_UT_ASSERT_NEAR(get_array_item(3, f), 5.0 / 14, 1e-12);
	free_array(f);
	/* without a pseudocount it only rescales */
	f = make_array(4, v);
	normalize_frequencies(a, f, 0.0);
	MEME_UT_ASSERT_NEAR(get_array_item(3, f), 0.4, 1e-12);
	free_array(f);
	alph_release(a);
}
END_TEST

START_TEST(test_resize_markov_model_order0) {
	double v[2] = {0.3, 0.7};
	ARRAY_T *t = make_array(2, v);
	int order = -1;
	resize_markov_model(2, 3, t, &order);
	ck_assert_int_eq(order, 0);
	ck_assert_int_eq(get_array_length(t), 3);
	MEME_UT_ASSERT_NEAR(get_array_item(0, t), 0.3, 0);
	MEME_UT_ASSERT_NEAR(get_array_item(1, t), 0.7, 0);
	MEME_UT_ASSERT_NEAR(get_array_item(2, t), 0.0, 0);
	free_array(t);
}
END_TEST

START_TEST(test_resize_markov_model_order1) {
	/* order 0 block (2) then order 1 block (4) becomes 3 then 9 entries */
	double v[6] = {0.3, 0.7, 0.11, 0.12, 0.21, 0.22};
	double want[12] = {0.3, 0.7, 0.0,
		0.11, 0.12, 0.0, 0.21, 0.22, 0.0, 0.0, 0.0, 0.0};
	ARRAY_T *t = make_array(6, v);
	int order = -1, i;
	resize_markov_model(2, 3, t, &order);
	ck_assert_int_eq(order, 1);
	ck_assert_int_eq(get_array_length(t), 12);
	for (i = 0; i < 12; i++) MEME_UT_ASSERT_NEAR(get_array_item(i, t), want[i], 0);
	free_array(t);
	/* the order argument is optional */
	t = make_array(2, v);
	resize_markov_model(2, 4, t, NULL);
	ck_assert_int_eq(get_array_length(t), 4);
	free_array(t);
}
END_TEST

START_TEST(test_extend_markov_model_order0_sums) {
	ALPH_T *a = alph_dna();
	double v[4] = {0.1, 0.2, 0.3, 0.4};
	ARRAY_T *t = make_array(4, v);
	int i, j;
	extend_markov_model(a, false, SUM_FREQS, t);
	ck_assert_int_eq(get_array_length(t), 15);
	for (i = 0; i < NDNA_AMBIG; i++) {
		double want = 0;
		for (j = 0; DNA_AMBIG[i][1][j]; j++) want += v[alph_index(a, DNA_AMBIG[i][1][j])];
		MEME_UT_ASSERT_NEAR(get_array_item(alph_index(a, DNA_AMBIG[i][0][0]), t), want, 1e-12);
	}
	free_array(t);
	alph_release(a);
}
END_TEST

START_TEST(test_extend_markov_model_order0_average_and_logs) {
	ALPH_T *a = alph_dna();
	double v[4] = {0.1, 0.2, 0.3, 0.4};
	double lv[4] = {0.5, 1.0, 1.5, 2.0};
	ARRAY_T *t = make_array(4, v);
	int i, j;
	extend_markov_model(a, false, AVG_FREQS, t);
	for (i = 0; i < NDNA_AMBIG; i++) {
		double want = 0;
		int n = (int)strlen(DNA_AMBIG[i][1]);
		for (j = 0; j < n; j++) want += v[alph_index(a, DNA_AMBIG[i][1][j])];
		MEME_UT_ASSERT_NEAR(get_array_item(alph_index(a, DNA_AMBIG[i][0][0]), t), want / n, 1e-12);
	}
	free_array(t);
	t = make_array(4, lv);
	extend_markov_model(a, false, SUM_LOGS, t);
	for (i = 0; i < NDNA_AMBIG; i++) {
		double sum = 0;
		for (j = 0; DNA_AMBIG[i][1][j]; j++) sum += pow(2.0, lv[alph_index(a, DNA_AMBIG[i][1][j])]);
		MEME_UT_ASSERT_NEAR(get_array_item(alph_index(a, DNA_AMBIG[i][0][0]), t), log(sum) / log(2.0), 1e-9);
	}
	free_array(t);
	alph_release(a);
}
END_TEST

START_TEST(test_extend_markov_model_wildcard_only_order1) {
	ALPH_T *a = alph_dna();
	double v[20], tot0 = 0, tot1 = 0;
	ARRAY_T *t;
	int x, y, i;
	for (i = 0; i < 20; i++) v[i] = 0.01 * (i + 1);
	t = make_array(20, v);
	extend_markov_model(a, true, SUM_FREQS, t);
	/* 5 + 25 entries; layout is order 0 (5) then order 1 (5 x 5) */
	ck_assert_int_eq(get_array_length(t), 30);
	for (x = 0; x < 4; x++) {
		MEME_UT_ASSERT_NEAR(get_array_item(x, t), v[x], 0);
		tot0 += v[x];
		for (y = 0; y < 4; y++) {
			MEME_UT_ASSERT_NEAR(get_array_item(5 + 5 * x + y, t), v[4 + 4 * x + y], 0);
			tot1 += v[4 + 4 * x + y];
		}
	}
	MEME_UT_ASSERT_NEAR(get_array_item(4, t), tot0, 1e-12);
	for (x = 0; x < 4; x++) {
		double row = 0, col = 0;
		for (y = 0; y < 4; y++) {
			row += v[4 + 4 * x + y];
			col += v[4 + 4 * y + x];
		}
		MEME_UT_ASSERT_NEAR(get_array_item(5 + 5 * x + 4, t), row, 1e-12); /* (x, N) */
		MEME_UT_ASSERT_NEAR(get_array_item(5 + 5 * 4 + x, t), col, 1e-12); /* (N, x) */
	}
	MEME_UT_ASSERT_NEAR(get_array_item(5 + 5 * 4 + 4, t), tot1, 1e-12);
	free_array(t);
	alph_release(a);
}
END_TEST

START_TEST(test_extrapolate_markov_model_order0) {
	double v[2] = {0.3, 0.7};
	ARRAY_T *t = make_array(2, v);
	/* ambiguous mass 0.25 is appended then everything renormalised: [0.3, 0.7, 0.25] / 1.25 */
	extrapolate_markov_model(2, 3, 0.25, t);
	ck_assert_int_eq(get_array_length(t), 3);
	MEME_UT_ASSERT_NEAR(get_array_item(0, t), 0.24, 1e-12);
	MEME_UT_ASSERT_NEAR(get_array_item(1, t), 0.56, 1e-12);
	MEME_UT_ASSERT_NEAR(get_array_item(2, t), 0.20, 1e-12);
	free_array(t);
	/* the ambiguous fraction is shared equally between two ambiguous symbols */
	t = make_array(2, v);
	extrapolate_markov_model(2, 4, 0.5, t);
	ck_assert_int_eq(get_array_length(t), 4);
	MEME_UT_ASSERT_NEAR(get_array_item(2, t), 0.25 / 1.5, 1e-12);
	MEME_UT_ASSERT_NEAR(get_array_item(3, t), 0.25 / 1.5, 1e-12);
	MEME_UT_ASSERT_NEAR(get_array_item(0, t), 0.3 / 1.5, 1e-12);
	free_array(t);
}
END_TEST

START_TEST(test_extrapolate_markov_model_order1_relations) {
	double v[6] = {0.3, 0.7, 0.5, 0.5, 0.2, 0.8};
	ARRAY_T *t = make_array(6, v);
	double sum = 0;
	int i;
	extrapolate_markov_model(2, 3, 0.25, t);
	ck_assert_int_eq(get_array_length(t), 12);
	for (i = 3; i < 12; i++) sum += get_array_item(i, t);
	MEME_UT_ASSERT_NEAR(sum, 1.0, 1e-12);
	/* Pr(word . ambig) = Pr(word) Pr(ambig): the (x, N) entries are in ratio Pr(A) : Pr(B) */
	MEME_UT_ASSERT_NEAR(get_array_item(5, t) / get_array_item(8, t), 0.24 / 0.56, 1e-12);
	/* and symmetric: Pr(A . N) = Pr(N . A) */
	MEME_UT_ASSERT_NEAR(get_array_item(5, t), get_array_item(9, t), 1e-15);
	MEME_UT_ASSERT_NEAR(get_array_item(8, t), get_array_item(10, t), 1e-15);
	/* the original order 1 entries keep their relative sizes */
	MEME_UT_ASSERT_NEAR(get_array_item(3, t) / get_array_item(6, t), 0.5 / 0.2, 1e-12);
	free_array(t);
}
END_TEST

/* ----------------------------------------------- background model from file */

static void check_bg_order1(ARRAY_T *a) {
	ck_assert_int_eq(get_array_length(a), 6);
	MEME_UT_ASSERT_NEAR(get_array_item(0, a), 0.6, 1e-12);
	MEME_UT_ASSERT_NEAR(get_array_item(1, a), 0.4, 1e-12);
	MEME_UT_ASSERT_NEAR(get_array_item(2, a), 0.5, 1e-12);
	MEME_UT_ASSERT_NEAR(get_array_item(3, a), 0.5, 1e-12);
	MEME_UT_ASSERT_NEAR(get_array_item(4, a), 0.2, 1e-12);
	MEME_UT_ASSERT_NEAR(get_array_item(5, a), 0.8, 1e-12);
}

START_TEST(test_load_markov_model_without_alph_order1) {
	char *syms = NULL;
	int order = INT_MAX;
	ARRAY_T *a;
	write_file(UT_IN, "A 0.6\nB 0.4\nAA 0.5\nAB 0.5\nBA 0.2\nBB 0.8\n");
	a = load_markov_model_without_alph(UT_IN, &order, &syms);
	ck_assert_int_eq(order, 1);
	ck_assert_str_eq(syms, "AB");
	check_bg_order1(a);
	free_array(a);
	free(syms);
	unlink(UT_IN);
}
END_TEST

START_TEST(test_load_markov_model_order_limit) {
	char *syms = NULL;
	int order = 0;
	ARRAY_T *a;
	write_file(UT_IN, "A 0.6\nB 0.4\nAA 0.5\nAB 0.5\nBA 0.2\nBB 0.8\n");
	a = load_markov_model_without_alph(UT_IN, &order, &syms);
	ck_assert_int_eq(order, 0);
	ck_assert_int_eq(get_array_length(a), 2);
	MEME_UT_ASSERT_NEAR(get_array_item(1, a), 0.4, 1e-12);
	free_array(a);
	free(syms);
	unlink(UT_IN);
}
END_TEST

START_TEST(test_load_markov_model_null_order) {
	char *syms = NULL;
	ARRAY_T *a;
	write_file(UT_IN, "A 0.6\nB 0.4\nAA 0.5\nAB 0.5\nBA 0.2\nBB 0.8\n");
	a = load_markov_model_without_alph(UT_IN, NULL, &syms);
	check_bg_order1(a);
	free_array(a);
	free(syms);
	unlink(UT_IN);
}
END_TEST

START_TEST(test_load_markov_model_formatting) {
	char *syms = NULL;
	int order = INT_MAX;
	ARRAY_T *a;
	/* comments, blank lines, odd spacing, exponent notation and symbols out of order */
	write_file(UT_IN, "# background\n\n  B\t  4e-1   # trailing comment\r\n"
		"A 6.0E-1\n\n# order 1\nAA 0.5\nAB  0.5\nBA 2e-1\nBB 0.8");
	a = load_markov_model_without_alph(UT_IN, &order, &syms);
	ck_assert_int_eq(order, 1);
	ck_assert_str_eq(syms, "AB");
	check_bg_order1(a);
	free_array(a);
	free(syms);
	unlink(UT_IN);
}
END_TEST

START_TEST(test_load_markov_model_with_alphabet) {
	ALPH_T *dna = alph_dna();
	int order = 5;
	ARRAY_T *a;
	write_file(UT_IN, "# 0-order\nA 0.1\nC 0.2\nG 0.3\nT 0.4\n");
	a = load_markov_model(dna, &order, UT_IN);
	ck_assert_int_eq(order, 0);
	ck_assert_int_eq(get_array_length(a), 4);
	MEME_UT_ASSERT_NEAR(get_array_item(2, a), 0.3, 1e-12);
	free_array(a);
	/* without an alphabet nothing is checked */
	a = load_markov_model(NULL, NULL, UT_IN);
	ck_assert_int_eq(get_array_length(a), 4);
	free_array(a);
	alph_release(dna);
	unlink(UT_IN);
}
END_TEST

START_TEST(test_get_file_frequencies_and_background) {
	ALPH_T *dna = alph_dna();
	ARRAY_T *f, *b;
	int i;
	write_file(UT_IN, "A 0.1\nC 0.2\nG 0.3\nT 0.4\n");
	f = get_file_frequencies(dna, (char *)UT_IN);
	ck_assert_int_eq(get_array_length(f), 4);
	MEME_UT_ASSERT_NEAR(get_array_item(3, f), 0.4, 1e-12);
	free_array(f);
	b = get_background(dna, (char *)UT_IN);
	ck_assert_int_eq(get_array_length(b), 15);
	MEME_UT_ASSERT_NEAR(get_array_item(alph_index(dna, 'N'), b), 1.0, 1e-12);
	MEME_UT_ASSERT_NEAR(get_array_item(alph_index(dna, 'R'), b), 0.4, 1e-12);
	MEME_UT_ASSERT_NEAR(get_array_item(alph_index(dna, 'K'), b), 0.7, 1e-12);
	free_array(b);
	/* NULL and "nrdb" both mean the built-in non-redundant frequencies */
	b = get_background(dna, NULL);
	ck_assert_int_eq(get_array_length(b), 15);
	MEME_UT_ASSERT_NEAR(get_array_item(alph_index(dna, 'N'), b), 1.0, 1e-9);
	f = get_background(dna, "nrdb");
	for (i = 0; i < 15; i++) MEME_UT_ASSERT_NEAR(get_array_item(i, f), get_array_item(i, b), 0);
	free_array(f);
	free_array(b);
	alph_release(dna);
	unlink(UT_IN);
}
END_TEST

/* ------------------------------------------- background from sequences */

START_TEST(test_calculate_markov_model_counts) {
	ALPH_T *a = alph_dna();
	BGCALC_T *save = NULL;
	ARRAY_T *m;
	/* ACGTACGT: order 0 A,C,G,T x2; order 1 AC 2, CG 2, GT 2, TA 1 over 7 pairs */
	ck_assert(calculate_markov_model(a, 1, 0.0, false, "ACGTACGT", &save) == NULL);
	ck_assert(save != NULL);
	m = calculate_markov_model(a, 1, 0.0, false, NULL, &save);
	ck_assert(save == NULL);
	ck_assert_int_eq(get_array_length(m), 20);
	MEME_UT_ASSERT_NEAR(get_array_item(0, m), 0.25, 1e-15);
	MEME_UT_ASSERT_NEAR(get_array_item(3, m), 0.25, 1e-15);
	MEME_UT_ASSERT_NEAR(get_array_item(4 + 0 * 4 + 1, m), 2.0 / 7, 1e-15); /* AC */
	MEME_UT_ASSERT_NEAR(get_array_item(4 + 1 * 4 + 2, m), 2.0 / 7, 1e-15); /* CG */
	MEME_UT_ASSERT_NEAR(get_array_item(4 + 2 * 4 + 3, m), 2.0 / 7, 1e-15); /* GT */
	MEME_UT_ASSERT_NEAR(get_array_item(4 + 3 * 4 + 0, m), 1.0 / 7, 1e-15); /* TA */
	MEME_UT_ASSERT_NEAR(get_array_item(4 + 0 * 4 + 0, m), 0.0, 1e-15);
	free_array(m);
	alph_release(a);
}
END_TEST

START_TEST(test_calculate_markov_model_pseudocount) {
	ALPH_T *a = alph_dna();
	BGCALC_T *save = NULL;
	ARRAY_T *m;
	calculate_markov_model(a, 1, 1.0, false, "AAAC", &save);
	m = calculate_markov_model(a, 1, 1.0, false, NULL, &save);
	/* order 0: A 3, C 1 over 4 residues plus 1 per symbol and 4 in total */
	MEME_UT_ASSERT_NEAR(get_array_item(0, m), 4.0 / 8, 1e-15);
	MEME_UT_ASSERT_NEAR(get_array_item(1, m), 2.0 / 8, 1e-15);
	MEME_UT_ASSERT_NEAR(get_array_item(2, m), 1.0 / 8, 1e-15);
	/* order 1: AA 2, AC 1 over 3 pairs plus 1 per chain and 16 in total */
	MEME_UT_ASSERT_NEAR(get_array_item(4, m), 3.0 / 19, 1e-15);
	MEME_UT_ASSERT_NEAR(get_array_item(5, m), 2.0 / 19, 1e-15);
	MEME_UT_ASSERT_NEAR(get_array_item(19, m), 1.0 / 19, 1e-15);
	free_array(m);
	alph_release(a);
}
END_TEST

START_TEST(test_calculate_markov_model_joining_sequences) {
	ALPH_T *a = alph_dna();
	BGCALC_T *save = NULL;
	ARRAY_T *m;
	/* separate sequences ACG and TAC: pairs AC, CG, TA, AC (4 in all) */
	calculate_markov_model(a, 1, 0.0, false, "ACG", &save);
	calculate_markov_model(a, 1, 0.0, false, "TAC", &save);
	m = calculate_markov_model(a, 1, 0.0, false, NULL, &save);
	MEME_UT_ASSERT_NEAR(get_array_item(4 + 1, m), 2.0 / 4, 1e-15); /* AC */
	MEME_UT_ASSERT_NEAR(get_array_item(4 + 2 * 4 + 3, m), 0.0, 1e-15); /* GT absent */
	free_array(m);
	/* joined, the pair GT across the boundary is counted too: 5 pairs */
	save = NULL;
	calculate_markov_model(a, 1, 0.0, false, "ACG", &save);
	calculate_markov_model(a, 1, 0.0, true, "TAC", &save);
	m = calculate_markov_model(a, 1, 0.0, false, NULL, &save);
	MEME_UT_ASSERT_NEAR(get_array_item(4 + 1, m), 2.0 / 5, 1e-15); /* AC */
	MEME_UT_ASSERT_NEAR(get_array_item(4 + 2 * 4 + 3, m), 1.0 / 5, 1e-15); /* GT */
	free_array(m);
	alph_release(a);
}
END_TEST

START_TEST(test_calculate_markov_model_ambiguous_breaks_chain) {
	ALPH_T *a = alph_dna();
	BGCALC_T *save = NULL;
	ARRAY_T *m;
	/* ACNgt: N interrupts the history; counts are AC and gt (lower case is accepted) */
	calculate_markov_model(a, 1, 0.0, false, "ACNgt", &save);
	m = calculate_markov_model(a, 1, 0.0, false, NULL, &save);
	MEME_UT_ASSERT_NEAR(get_array_item(0, m), 0.25, 1e-15);
	MEME_UT_ASSERT_NEAR(get_array_item(4 + 1, m), 0.5, 1e-15);
	MEME_UT_ASSERT_NEAR(get_array_item(4 + 2 * 4 + 3, m), 0.5, 1e-15);
	MEME_UT_ASSERT_NEAR(get_array_item(4 + 1 * 4 + 2, m), 0.0, 1e-15); /* CG not formed across N */
	free_array(m);
	alph_release(a);
}
END_TEST

START_TEST(test_calculate_markov_model_order0_probabilities_sum_to_one) {
	ALPH_T *a = alph_dna();
	BGCALC_T *save = NULL;
	ARRAY_T *m;
	double sum = 0;
	int i;
	calculate_markov_model(a, 2, 0.5, false, "ACGTTGCAAGGCT", &save);
	m = calculate_markov_model(a, 2, 0.5, false, NULL, &save);
	ck_assert_int_eq(get_array_length(m), 4 + 16 + 64);
	for (i = 0; i < 4; i++) sum += get_array_item(i, m);
	MEME_UT_ASSERT_NEAR(sum, 1.0, 1e-12);
	sum = 0;
	for (i = 4; i < 20; i++) sum += get_array_item(i, m);
	MEME_UT_ASSERT_NEAR(sum, 1.0, 1e-12);
	sum = 0;
	for (i = 20; i < 84; i++) sum += get_array_item(i, m);
	MEME_UT_ASSERT_NEAR(sum, 1.0, 1e-12);
	free_array(m);
	alph_release(a);
}
END_TEST

static void fill_cp_wild_order1(double *cp) {
	int i, j;
	/* order 0: A C G T and the wildcard; order 1 follows, 5 x 5 */
	cp[0] = 0.1; cp[1] = 0.2; cp[2] = 0.3; cp[3] = 0.4; cp[4] = 0.5;
	for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) cp[5 + 5 * i + j] = 0.01 * (1 + 5 * i + j);
}

START_TEST(test_log_cumulative_background_order1) {
	ALPH_T *a = alph_dna();
	double cp[30];
	ARRAY_T *arr;
	LCB_T lcb[8];
	double total, want[6];
	fill_cp_wild_order1(cp);
	arr = make_array(30, cp);
	/* ACGT: first symbol uses the order 0 value, the rest use the order 1 value of their pair */
	total = calculate_log_cumulative_background(a, true, 1, arr, "ACGT", lcb);
	want[0] = 0;
	want[1] = want[0] + log(cp[0]);
	want[2] = want[1] + log(cp[5 + 5 * 0 + 1]); /* C given A */
	want[3] = want[2] + log(cp[5 + 5 * 1 + 2]); /* G given C */
	want[4] = want[3] + log(cp[5 + 5 * 2 + 3]); /* T given G */
	MEME_UT_ASSERT_NEAR(lcb[0], 0.0, 0);
	MEME_UT_ASSERT_NEAR(lcb[1], want[1], 1e-5);
	MEME_UT_ASSERT_NEAR(lcb[2], want[2], 1e-5);
	MEME_UT_ASSERT_NEAR(lcb[3], want[3], 1e-5);
	MEME_UT_ASSERT_NEAR(lcb[4], want[4], 1e-5);
	MEME_UT_ASSERT_NEAR(total, want[4], 1e-5);
	free_array(arr);
	alph_release(a);
}
END_TEST

START_TEST(test_log_cumulative_background_unknown_resets_history) {
	ALPH_T *a = alph_dna();
	double cp[30], want[6];
	ARRAY_T *arr;
	LCB_T lcb[8];
	double total;
	fill_cp_wild_order1(cp);
	arr = make_array(30, cp);
	/* N is unknown when only core symbols are encoded: it adds 0 and restarts the context */
	total = calculate_log_cumulative_background(a, true, 1, arr, "ACNGT", lcb);
	want[1] = log(cp[0]);
	want[2] = want[1] + log(cp[5 + 1]);
	want[3] = want[2];
	want[4] = want[3] + log(cp[2]);
	want[5] = want[4] + log(cp[5 + 5 * 2 + 3]);
	MEME_UT_ASSERT_NEAR(lcb[2], want[2], 1e-5);
	MEME_UT_ASSERT_NEAR(lcb[3], want[3], 1e-5);
	MEME_UT_ASSERT_NEAR(lcb[4], want[4], 1e-5);
	MEME_UT_ASSERT_NEAR(lcb[5], want[5], 1e-5);
	MEME_UT_ASSERT_NEAR(total, want[5], 1e-5);
	/* any substring probability is a difference of two entries */
	MEME_UT_ASSERT_NEAR(lcb[5] - lcb[4], log(cp[5 + 5 * 2 + 3]), 1e-5);
	free_array(arr);
	alph_release(a);
}
END_TEST

START_TEST(test_log_cumulative_background_order0_full_alphabet) {
	ALPH_T *a = alph_dna();
	double cp[15];
	ARRAY_T *arr;
	LCB_T lcb[4];
	double total;
	int i;
	for (i = 0; i < 15; i++) cp[i] = 1.0 / 15;
	cp[0] = 0.2;
	cp[4] = 0.5; /* N */
	arr = make_array(15, cp);
	total = calculate_log_cumulative_background(a, false, 0, arr, "ANc", lcb);
	/* with the full alphabet N is a symbol of its own */
	MEME_UT_ASSERT_NEAR(lcb[1], log(0.2), 1e-5);
	MEME_UT_ASSERT_NEAR(lcb[2], log(0.2) + log(0.5), 1e-5);
	MEME_UT_ASSERT_NEAR(total, log(0.2) + log(0.5) + log(1.0 / 15), 1e-5);
	free_array(arr);
	alph_release(a);
}
END_TEST

START_TEST(test_log_cumulative_background_empty) {
	ALPH_T *a = alph_dna();
	double cp[5] = {0.1, 0.2, 0.3, 0.4, 0.5};
	ARRAY_T *arr = make_array(5, cp);
	LCB_T lcb[1];
	double total = calculate_log_cumulative_background(a, true, 0, arr, "", lcb);
	MEME_UT_ASSERT_NEAR(total, 0.0, 0);
	MEME_UT_ASSERT_NEAR(lcb[0], 0.0, 0);
	free_array(arr);
	alph_release(a);
}
END_TEST

/* -------------------------------------------------------- double hashing */

START_TEST(test_dhash_seq_core_only) {
	ALPH_T *a = alph_dna();
	char seq[] = "ACGT";
	int *h = dhash_seq(a, NULL, false, seq, 4);
	/* alphabet of 5 (core + wildcard), multiplier 6, the last symbol pairs with a blank (5) */
	ck_assert_int_eq(h[0], 0 * 6 + 1);
	ck_assert_int_eq(h[1], 1 * 6 + 2);
	ck_assert_int_eq(h[2], 2 * 6 + 3);
	ck_assert_int_eq(h[3], 3 * 6 + 5);
	free(h);
	{
		/* ambiguous and unknown symbols both become the wildcard (4) */
		char s2[] = "RzA";
		h = dhash_seq(a, NULL, false, s2, 3);
		ck_assert_int_eq(h[0], 4 * 6 + 4);
		ck_assert_int_eq(h[1], 4 * 6 + 0);
		ck_assert_int_eq(h[2], 0 * 6 + 5);
		free(h);
	}
	alph_release(a);
}
END_TEST

START_TEST(test_dhash_seq_full_alphabet) {
	ALPH_T *a = alph_dna();
	char seq[] = "ARz";
	int *h = dhash_seq(a, NULL, true, seq, 3);
	/* alphabet of 15, multiplier 16, blank 15; R is index 10, unknown maps to the wildcard N (4) */
	ck_assert_int_eq(h[0], 0 * 16 + alph_index(a, 'R'));
	ck_assert_int_eq(h[1], alph_index(a, 'R') * 16 + 4);
	ck_assert_int_eq(h[2], 4 * 16 + 15);
	free(h);
	alph_release(a);
}
END_TEST

START_TEST(test_xlate_dna2protein_and_dhash) {
	XLATE_T *t = xlate_dna2protein();
	ALPH_T *p = xlate_dest_alph(t);
	char seq[] = "ATGGCC";
	int *h;
	ck_assert_int_eq(xlate_src_nsyms(t), 3);
	ck_assert(alph_is_builtin_dna(xlate_src_alph(t)));
	ck_assert(alph_is_builtin_protein(p));
	ck_assert_int_eq(xlate_index(t, false, "ATG"), alph_index(p, 'M'));
	ck_assert_int_eq(xlate_index(t, false, "TTT"), alph_index(p, 'F'));
	ck_assert_int_eq(xlate_index(t, false, "GGC"), alph_index(p, 'G'));
	ck_assert_int_eq(xlate_index(t, false, "TGG"), alph_index(p, 'W'));
	/* on the reverse strand CAT reads ATG */
	ck_assert_int_eq(xlate_index(t, true, "CAT"), alph_index(p, 'M'));
	/* pairs of translated codons: M W G A then three blanks (21) */
	h = dhash_seq(NULL, t, false, seq, 6);
	ck_assert_int_eq(h[0], 22 * alph_index(p, 'M') + alph_index(p, 'A'));
	ck_assert_int_eq(h[1], 22 * alph_index(p, 'W') + 21);
	ck_assert_int_eq(h[2], 22 * alph_index(p, 'G') + 21);
	ck_assert_int_eq(h[3], 22 * alph_index(p, 'A') + 21);
	free(h);
	xlate_destroy(t);
}
END_TEST

START_TEST(test_xlate_print) {
	XLATE_T *t = xlate_dna2protein();
	char *s;
	FILE *fp = fopen(UT_OUT, "w+");
	xlate_print(t, fp);
	fclose(fp);
	s = read_file(UT_OUT);
	unlink(UT_OUT);
	ck_assert(strstr(s, "ATG = M\n") != NULL);
	ck_assert(strstr(s, "TTT = F\n") != NULL);
	ck_assert(strstr(s, "TGG = W\n") != NULL);
	/* stop codons are not translated */
	ck_assert(strstr(s, "TAA = ") == NULL);
	ck_assert(strstr(s, "TGA = ") == NULL);
	free(s);
	xlate_destroy(t);
}
END_TEST

/* ------------------------------------------------------ fasta-get-markov */

/* Non-comment lines of a background/count file joined with '|'. */
static char *body_lines(const char *path) {
	char *text = read_file(path), *out = malloc(strlen(text) + 1), *line, *save;
	out[0] = '\0';
	for (line = strtok_r(text, "\n", &save); line; line = strtok_r(NULL, "\n", &save)) {
		if (line[0] == '#') continue;
		if (out[0]) strcat(out, "|");
		strcat(out, line);
	}
	free(text);
	return out;
}

static double nth_value(const char *path, int n) {
	char *text = read_file(path), *line, *save;
	double v = -1;
	int k = 0;
	for (line = strtok_r(text, "\n", &save); line; line = strtok_r(NULL, "\n", &save)) {
		if (line[0] == '#') continue;
		if (k++ == n) { v = strtod(strchr(line, ' ') + 1, NULL); break; }
	}
	free(text);
	return v;
}

START_TEST(test_fgm_counts_order1) {
	char *argv[] = {"fasta-get-markov", "-m", "1", "-dna", "-counts", "-nostatus", "-nosummary",
		(char *)UT_IN, (char *)UT_OUT};
	char *body;
	write_file(UT_IN, ">s1\nAAAC\n");
	ck_assert(fasta_get_markov(9, argv, false) == NULL);
	body = body_lines(UT_OUT);
	ck_assert_str_eq(body, "A 3|C 1|AA 2|AC 1");
	free(body);
	unlink(UT_IN);
	unlink(UT_OUT);
}
END_TEST

START_TEST(test_fgm_header_comments) {
	char *argv[] = {"fasta-get-markov", "-m", "0", "-dna", "-counts", "-nostatus", "-nosummary",
		(char *)UT_IN, (char *)UT_OUT};
	char *text;
	write_file(UT_IN, ">s1\nAAAC\n>s2\nGGGGGG\n");
	fasta_get_markov(9, argv, false);
	text = read_file(UT_OUT);
	ck_assert(strstr(text, "# 0-order Markov frequencies from file ut_alphabet_bg_in.txt\n") == text);
	ck_assert(strstr(text, "# seqs: 2    min: 4    max: 6    avg: 5.0    sum: 10    alph: DNA\n") != NULL);
	ck_assert(strstr(text, "# order 0\nA 3\nC 1\nG 6\n") != NULL);
	free(text);
	unlink(UT_IN);
	unlink(UT_OUT);
}
END_TEST

START_TEST(test_fgm_frequencies_norc_nopseudo) {
	char *argv[] = {"fasta-get-markov", "-m", "0", "-dna", "-norc", "-pseudo", "0", "-nostatus",
		"-nosummary", (char *)UT_IN, (char *)UT_OUT};
	write_file(UT_IN, ">s1\nAAAC\n");
	fasta_get_markov(11, argv, false);
	NEAR_REL(nth_value(UT_OUT, 0), 0.75);
	NEAR_REL(nth_value(UT_OUT, 1), 0.25);
	MEME_UT_ASSERT_NEAR(nth_value(UT_OUT, 2), 0.0, 1e-9);
	MEME_UT_ASSERT_NEAR(nth_value(UT_OUT, 3), 0.0, 1e-9);
	unlink(UT_IN);
	unlink(UT_OUT);
}
END_TEST

START_TEST(test_fgm_frequencies_with_reverse_complement) {
	char *argv[] = {"fasta-get-markov", "-m", "0", "-dna", "-pseudo", "0", "-nostatus",
		"-nosummary", (char *)UT_IN, (char *)UT_OUT};
	write_file(UT_IN, ">s1\nAAAC\n");
	fasta_get_markov(10, argv, false);
	/* A and T share (3 + 0) / 8, C and G share (1 + 0) / 8 */
	NEAR_REL(nth_value(UT_OUT, 0), 0.375);
	NEAR_REL(nth_value(UT_OUT, 1), 0.125);
	NEAR_REL(nth_value(UT_OUT, 2), 0.125);
	NEAR_REL(nth_value(UT_OUT, 3), 0.375);
	unlink(UT_IN);
	unlink(UT_OUT);
}
END_TEST

START_TEST(test_fgm_frequencies_with_pseudocount) {
	char *argv[] = {"fasta-get-markov", "-m", "0", "-dna", "-norc", "-pseudo", "1", "-nostatus",
		"-nosummary", (char *)UT_IN, (char *)UT_OUT};
	write_file(UT_IN, ">s1\nAAAC\n");
	fasta_get_markov(11, argv, false);
	/* (count + 1/4) / (4 + 1) */
	NEAR_REL(nth_value(UT_OUT, 0), 3.25 / 5);
	NEAR_REL(nth_value(UT_OUT, 1), 1.25 / 5);
	NEAR_REL(nth_value(UT_OUT, 2), 0.25 / 5);
	NEAR_REL(nth_value(UT_OUT, 3), 0.25 / 5);
	unlink(UT_IN);
	unlink(UT_OUT);
}
END_TEST

START_TEST(test_fgm_sequences_wrap_across_lines_and_records) {
	char *argv[] = {"fasta-get-markov", "-m", "1", "-dna", "-counts", "-nostatus", "-nosummary",
		(char *)UT_IN, (char *)UT_OUT};
	char *body;
	/* acgt is one sequence across a newline; the record boundary breaks the chain */
	write_file(UT_IN, ">a\nac\ngt\n>b\nAC\n");
	fasta_get_markov(9, argv, false);
	body = body_lines(UT_OUT);
	ck_assert_str_eq(body, "A 2|C 2|G 1|T 1|AC 2|CG 1|GT 1");
	free(body);
	unlink(UT_IN);
	unlink(UT_OUT);
}
END_TEST

START_TEST(test_fgm_ambiguous_symbols_are_not_counted) {
	char *argv[] = {"fasta-get-markov", "-m", "1", "-dna", "-counts", "-nostatus", "-nosummary",
		(char *)UT_IN, (char *)UT_OUT};
	char *body;
	write_file(UT_IN, ">a\nACNGT\n");
	fasta_get_markov(9, argv, false);
	body = body_lines(UT_OUT);
	ck_assert_str_eq(body, "A 1|C 1|G 1|T 1|AC 1|GT 1");
	free(body);
	unlink(UT_IN);
	unlink(UT_OUT);
}
END_TEST

START_TEST(test_fgm_seqc_file_and_rna) {
	char *argv[] = {"fasta-get-markov", "-m", "0", "-rna", "-counts", "-seqc", "ut_alphabet_bg_seqc.txt",
		"-nostatus", "-nosummary", (char *)UT_IN, (char *)UT_OUT};
	char *body, *seqc;
	write_file(UT_IN, ">a\nACGU\n>b\nU\n>c\nA\n");
	fasta_get_markov(11, argv, false);
	body = body_lines(UT_OUT);
	ck_assert_str_eq(body, "A 2|C 1|G 1|U 2");
	free(body);
	seqc = read_file("ut_alphabet_bg_seqc.txt");
	ck_assert_str_eq(seqc, "3\n");
	free(seqc);
	unlink("ut_alphabet_bg_seqc.txt");
	unlink(UT_IN);
	unlink(UT_OUT);
}
END_TEST

START_TEST(test_fgm_protein_and_guessed_alphabet) {
	char *argv[] = {"fasta-get-markov", "-m", "0", "-protein", "-counts", "-nostatus", "-nosummary",
		(char *)UT_IN, (char *)UT_OUT};
	char *argv2[] = {"fasta-get-markov", "-m", "0", "-counts", "-nostatus", "-nosummary",
		(char *)UT_IN, (char *)UT_OUT};
	char *body, *text;
	write_file(UT_IN, ">p\nMKVLAAGIVGL\n");
	fasta_get_markov(9, argv, false);
	body = body_lines(UT_OUT);
	ck_assert_str_eq(body, "A 2|G 2|I 1|K 1|L 2|M 1|V 2");
	free(body);
	/* with no alphabet option the best standard alphabet is picked from the counts */
	write_file(UT_IN, ">p\nACDEFGHIKLMNPQRSTVWYLL\n");
	fasta_get_markov(8, argv2, false);
	text = read_file(UT_OUT);
	ck_assert(strstr(text, "alph: Protein\n") != NULL);
	free(text);
	write_file(UT_IN, ">d\nAAACGTTGCA\n");
	fasta_get_markov(8, argv2, false);
	text = read_file(UT_OUT);
	ck_assert(strstr(text, "alph: DNA\n") != NULL);
	free(text);
	unlink(UT_IN);
	unlink(UT_OUT);
}
END_TEST

START_TEST(test_fgm_custom_alphabet_and_full) {
	char *argv[] = {"fasta-get-markov", "-m", "0", "-alph", (char *)UT_ALPH, "-pseudo", "0", "-nostatus",
		"-nosummary", (char *)UT_IN, (char *)UT_OUT};
	char *argv2[] = {"fasta-get-markov", "-m", "0", "-full", "-counts", "-nostatus", "-nosummary",
		(char *)UT_IN, (char *)UT_OUT};
	char *body, *text;
	write_file(UT_ALPH, "ALPHABET \"AB\"\nA\nB\n");
	write_file(UT_IN, ">s\nAABAB\n");
	fasta_get_markov(11, argv, false);
	text = read_file(UT_OUT);
	ck_assert(strstr(text, "alph: AB\n") != NULL);
	free(text);
	/* no complement in this alphabet so no averaging: 3/5 and 2/5 */
	NEAR_REL(nth_value(UT_OUT, 0), 0.6);
	NEAR_REL(nth_value(UT_OUT, 1), 0.4);
	/* -full builds the alphabet from the symbols that were seen */
	write_file(UT_IN, ">s\nxyxz\n");
	fasta_get_markov(9, argv2, false);
	body = body_lines(UT_OUT);
	ck_assert_str_eq(body, "x 2|y 1|z 1");
	free(body);
	unlink(UT_ALPH);
	unlink(UT_IN);
	unlink(UT_OUT);
}
END_TEST

START_TEST(test_fgm_temp_file_result_loads) {
	char *argv[] = {"fasta-get-markov", "-m", "1", "-dna", "-norc", "-pseudo", "0.1", "-nostatus",
		"-nosummary", (char *)UT_IN};
	char *name;
	ALPH_T *a = alph_dna();
	ARRAY_T *m;
	int order = 1;
	write_file(UT_IN, ">s\nAAAC\n");
	name = fasta_get_markov(10, argv, true);
	ck_assert(name != NULL);
	m = load_markov_model(a, &order, name);
	ck_assert_int_eq(order, 1);
	ck_assert_int_eq(get_array_length(m), 20);
	/* every order block is a probability distribution */
	{
		double s0 = 0, s1 = 0;
		int i;
		for (i = 0; i < 4; i++) s0 += get_array_item(i, m);
		for (i = 4; i < 20; i++) s1 += get_array_item(i, m);
		MEME_UT_ASSERT_NEAR(s0, 1.0, 1e-2);
		MEME_UT_ASSERT_NEAR(s1, 1.0, 1e-2);
	}
	free_array(m);
	alph_release(a);
	unlink(name);
	free(name);
	unlink(UT_IN);
}
END_TEST

START_TEST(test_get_markov_from_sequences_no_rc) {
	ALPH_T *a = alph_dna();
	int order = 1;
	ARRAY_T *m;
	write_file(UT_IN, ">s\nAAAC\n");
	m = get_markov_from_sequences((char *)UT_IN, &order, 0.1, a, NULL, Dna, false);
	ck_assert_int_eq(order, 1);
	ck_assert_int_eq(get_array_length(m), 20);
	/* order 0: (count + 0.1/4) / (4 + 0.1) */
	NEAR_REL(get_array_item(0, m), 3.025 / 4.1);
	NEAR_REL(get_array_item(1, m), 1.025 / 4.1);
	NEAR_REL(get_array_item(2, m), 0.025 / 4.1);
	/* order 1: AA 2 and AC 1 over 3 windows, 0.1/16 each */
	NEAR_REL(get_array_item(4, m), (2 + 0.00625) / 3.1);
	NEAR_REL(get_array_item(5, m), (1 + 0.00625) / 3.1);
	NEAR_REL(get_array_item(19, m), 0.00625 / 3.1);
	free_array(m);
	alph_release(a);
	unlink(UT_IN);
}
END_TEST

START_TEST(test_get_markov_from_sequences_rc) {
	ALPH_T *a = alph_dna();
	int order = 0;
	ARRAY_T *m;
	write_file(UT_IN, ">s\nAAAC\n");
	m = get_markov_from_sequences((char *)UT_IN, &order, 0.1, a, NULL, Dna, true);
	ck_assert_int_eq(get_array_length(m), 4);
	/* A and T: (3 + 0.025) / (8 + 0.1); C and G: (1 + 0.025) / (8 + 0.1) */
	NEAR_REL(get_array_item(0, m), 3.025 / 8.1);
	NEAR_REL(get_array_item(3, m), 3.025 / 8.1);
	NEAR_REL(get_array_item(1, m), 1.025 / 8.1);
	NEAR_REL(get_array_item(2, m), 1.025 / 8.1);
	free_array(m);
	alph_release(a);
	unlink(UT_IN);
}
END_TEST

START_TEST(test_get_markov_from_sequences_custom_alphabet_file) {
	ALPH_T *a;
	int order = 0;
	ARRAY_T *m;
	write_file(UT_ALPH, "ALPHABET \"AB\"\nA\nB\n");
	write_file(UT_IN, ">s\nAABAB\n");
	a = alph_load(UT_ALPH, false);
	m = get_markov_from_sequences((char *)UT_IN, &order, 0.0, a, (char *)UT_ALPH, Custom, false);
	ck_assert_int_eq(get_array_length(m), 2);
	NEAR_REL(get_array_item(0, m), 0.6);
	NEAR_REL(get_array_item(1, m), 0.4);
	free_array(m);
	alph_release(a);
	unlink(UT_ALPH);
	unlink(UT_IN);
}
END_TEST

START_TEST(test_fgm_status_alarm_flag) {
	update_status = false;
	status_update_alarm(SIGALRM);
	ck_assert(update_status);
	update_status = false;
}
END_TEST

/* ------------------------------------------------------------ hash table */

static int freed_values;
static void count_free(void *p) { free(p); freed_values++; }

START_TEST(test_hash_str_insert_lookup) {
	HASH_TABLE ht = hash_create(8, NULL);
	char key[] = "abc";
	HASH_TABLE_ENTRY *e;
	ck_assert_int_eq(get_num_entries(ht), 0);
	ck_assert(hash_insert_str(key, ht));
	ck_assert_int_eq(get_num_entries(ht), 1);
	ck_assert(!hash_insert_str(key, ht));
	ck_assert_int_eq(get_num_entries(ht), 1);
	e = hash_lookup_str("abc", ht);
	ck_assert(e != NULL);
	ck_assert_str_eq(hash_get_entry_key(e), "abc");
	/* the table keeps its own copy of the key */
	ck_assert_ptr_ne(hash_get_entry_key(e), key);
	ck_assert(hash_lookup_str("abd", ht) == NULL);
	ck_assert(hash_lookup_str("ab", ht) == NULL);
	ck_assert(hash_get_entry_value(e) == NULL);
	hash_destroy(ht);
}
END_TEST

START_TEST(test_hash_two_part_keys) {
	HASH_TABLE ht = hash_create(8, NULL);
	ck_assert(hash_insert("k", 1, ht));
	ck_assert(hash_insert("k", 2, ht));
	ck_assert(!hash_insert("k", 1, ht));
	ck_assert(hash_lookup("k", 1, ht) != NULL);
	ck_assert(hash_lookup("k", 2, ht) != NULL);
	ck_assert(hash_lookup("k", 3, ht) == NULL);
	ck_assert(hash_lookup("j", 1, ht) == NULL);
	/* the string-only form uses integer key 0 */
	ck_assert(hash_lookup_str("k", ht) == NULL);
	ck_assert(hash_insert("k", 0, ht));
	ck_assert(hash_lookup_str("k", ht) != NULL);
	ck_assert(!hash_insert_str("k", ht));
	ck_assert_int_eq(get_num_entries(ht), 3);
	/* negative integer keys work with a string */
	ck_assert(hash_insert("k", -7, ht));
	ck_assert(hash_lookup("k", -7, ht) != NULL);
	hash_destroy(ht);
}
END_TEST

START_TEST(test_hash_values) {
	HASH_TABLE ht = hash_create(4, NULL);
	int v1 = 11, v2 = 22, v3 = 33;
	HASH_TABLE_ENTRY *e;
	ck_assert(hash_insert_str_value("a", &v1, ht));
	ck_assert(hash_insert_value("b", 5, &v2, ht));
	ck_assert(!hash_insert_value("b", 5, &v3, ht));
	ck_assert(hash_get_entry_value(hash_lookup_str("a", ht)) == &v1);
	ck_assert(hash_get_entry_value(hash_lookup("b", 5, ht)) == &v2);
	e = hash_lookup_str("a", ht);
	hash_set_entry_value(&v3, e);
	ck_assert(hash_get_entry_value(hash_lookup_str("a", ht)) == &v3);
	hash_set_entry_value(NULL, e);
	ck_assert(hash_get_entry_value(e) == NULL);
	hash_destroy(ht);
}
END_TEST

START_TEST(test_hash_remove) {
	HASH_TABLE ht = hash_create(8, NULL);
	hash_insert_str("x", ht);
	hash_insert("x", 4, ht);
	hash_insert_str("y", ht);
	ck_assert(hash_remove_str("x", ht));
	ck_assert(!hash_remove_str("x", ht));
	ck_assert(hash_lookup_str("x", ht) == NULL);
	/* the entry with the same string and a different integer is untouched */
	ck_assert(hash_lookup("x", 4, ht) != NULL);
	ck_assert_int_eq(get_num_entries(ht), 2);
	ck_assert(hash_remove("x", 4, ht));
	ck_assert(!hash_remove("x", 4, ht));
	ck_assert(!hash_remove("never", 1, ht));
	ck_assert_int_eq(get_num_entries(ht), 1);
	ck_assert(hash_lookup_str("y", ht) != NULL);
	/* a removed key can be inserted again */
	ck_assert(hash_insert_str("x", ht));
	ck_assert_int_eq(get_num_entries(ht), 2);
	hash_destroy(ht);
}
END_TEST

START_TEST(test_hash_collision_chain_removal) {
	/* one bin: every key is in the same collision list */
	const char *keys[] = {"k0", "k1", "k2", "k3", "k4"};
	int order[3][5] = {{0, 1, 2, 3, 4}, {4, 3, 2, 1, 0}, {2, 0, 4, 1, 3}};
	int r, i, j;
	for (r = 0; r < 3; r++) {
		HASH_TABLE ht = hash_create(1, NULL);
		for (i = 0; i < 5; i++) ck_assert(hash_insert_str((char *)keys[i], ht));
		for (i = 0; i < 5; i++) {
			ck_assert(hash_remove_str((char *)keys[order[r][i]], ht));
			ck_assert_int_eq(get_num_entries(ht), 4 - i);
			for (j = 0; j < 5; j++) {
				int removed = 0, k;
				for (k = 0; k <= i; k++) if (order[r][k] == j) removed = 1;
				if (removed) ck_assert(hash_lookup_str((char *)keys[j], ht) == NULL);
				else ck_assert(hash_lookup_str((char *)keys[j], ht) != NULL);
			}
		}
		hash_destroy(ht);
	}
}
END_TEST

START_TEST(test_hash_many_keys) {
	HASH_TABLE ht = hash_create(16, NULL);
	char key[40];
	int i;
	for (i = 0; i < 1000; i++) {
		sprintf(key, "a-fairly-long-key-number-%d", i);
		ck_assert(hash_insert_str(key, ht));
	}
	ck_assert_int_eq(get_num_entries(ht), 1000);
	for (i = 0; i < 1000; i++) {
		sprintf(key, "a-fairly-long-key-number-%d", i);
		ck_assert(hash_lookup_str(key, ht) != NULL);
	}
	ck_assert(hash_lookup_str("a-fairly-long-key-number-1000", ht) == NULL);
	hash_destroy(ht);
}
END_TEST

START_TEST(test_hash_destroy_frees_values) {
	HASH_TABLE ht = hash_create(4, count_free);
	int *v;
	freed_values = 0;
	v = malloc(sizeof(int));
	hash_insert_str_value("a", v, ht);
	v = malloc(sizeof(int));
	hash_insert_str_value("b", v, ht);
	/* an entry without a value is not passed to the callback */
	hash_insert_str("c", ht);
	hash_destroy(ht);
	ck_assert_int_eq(freed_values, 2);
	/* with no callback the caller keeps ownership */
	{
		int local = 3;
		ht = hash_create(4, NULL);
		hash_insert_str_value("a", &local, ht);
		hash_destroy(ht);
		ck_assert_int_eq(local, 3);
	}
}
END_TEST

START_TEST(test_hash_get_keys) {
	HASH_TABLE ht = hash_create(4, NULL);
	STRING_LIST_T *keys;
	int i, seen_a = 0, seen_b = 0, seen_c = 0;
	hash_insert_str("alpha", ht);
	hash_insert_str("beta", ht);
	hash_insert("gamma", 9, ht);
	keys = hash_get_keys(ht);
	ck_assert_int_eq(get_num_strings(keys), 3);
	for (i = 0; i < 3; i++) {
		char *k = get_nth_string(i, keys);
		if (strcmp(k, "alpha") == 0) seen_a++;
		else if (strcmp(k, "beta") == 0) seen_b++;
		else if (strcmp(k, "gamma") == 0) seen_c++;
	}
	ck_assert_int_eq(seen_a, 1);
	ck_assert_int_eq(seen_b, 1);
	ck_assert_int_eq(seen_c, 1);
	free_string_list(keys);
	hash_destroy(ht);
	ht = hash_create(4, NULL);
	keys = hash_get_keys(ht);
	ck_assert_int_eq(get_num_strings(keys), 0);
	free_string_list(keys);
	hash_destroy(ht);
}
END_TEST

START_TEST(test_hash_null_string_key) {
	HASH_TABLE ht = hash_create(4, NULL);
	HASH_TABLE_ENTRY *e;
	ck_assert(hash_insert(NULL, 5, ht));
	ck_assert(!hash_insert(NULL, 5, ht));
	e = hash_lookup(NULL, 5, ht);
	ck_assert(e != NULL);
	ck_assert(hash_get_entry_key(e) == NULL);
	ck_assert(hash_lookup(NULL, 6, ht) == NULL);
	ck_assert(hash_lookup("", 5, ht) == NULL);
	ck_assert(hash_remove(NULL, 5, ht));
	ck_assert_int_eq(get_num_entries(ht), 0);
	hash_destroy(ht);
}
END_TEST

/* ----------------------------------------------------------- regex utils */

static int match(const char *pattern, const char *str, regmatch_t *m, size_t n) {
	regex_t re;
	int hit;
	regcomp_or_die("test", &re, pattern, REG_EXTENDED);
	hit = regexec_or_die("test", &re, str, n, m, 0);
	regfree(&re);
	return hit;
}

START_TEST(test_regcomp_regexec_or_die) {
	regmatch_t m[6];
	ck_assert(match("^a(b+)c$", "abbbc", m, 2));
	ck_assert_int_eq((int)m[1].rm_so, 1);
	ck_assert_int_eq((int)m[1].rm_eo, 4);
	ck_assert(!match("^a(b+)c$", "ac", m, 2));
	ck_assert(match("x", "yxz", NULL, 0));
}
END_TEST

START_TEST(test_regex_int_with_base) {
	regmatch_t m[6];
	char big[80];
	ck_assert(match("(0x[0-9A-F]+)", "x=0x1F;", m, 2));
	ck_assert_int_eq(regex_int_with_base(&m[1], "x=0x1F;", 16, -1), 31);
	ck_assert(match("([0-9]+)", "id 42 end", m, 2));
	ck_assert_int_eq(regex_int(&m[1], "id 42 end", 0), 42);
	ck_assert_int_eq(regex_int_with_base(&m[1], "id 42 end", 8, 0), 042);
	ck_assert(match("(-[0-9]+)", "a-17b", m, 2));
	ck_assert_int_eq(regex_int(&m[1], "a-17b", 0), -17);
	/* an unmatched group gives the default */
	ck_assert(match("(a)|(b)", "b", m, 3));
	ck_assert_int_eq(regex_int(&m[1], "b", 7), 7);
	/* numbers longer than the internal 50 byte buffer */
	memset(big, '0', 59);
	strcpy(big + 59, "7");
	ck_assert(match("([0-9]+)", big, m, 2));
	ck_assert_int_eq(regex_int(&m[1], big, 0), 7);
}
END_TEST

START_TEST(test_regex_int_clamps_out_of_range) {
	regmatch_t m[6];
	ck_assert(match("([0-9]+)", "99999999999999999999", m, 2));
	errno = 0;
	ck_assert_int_eq(regex_int(&m[1], "99999999999999999999", 0), INT_MAX);
	ck_assert_int_eq(errno, ERANGE);
	ck_assert(match("(-[0-9]+)", "-99999999999999999999", m, 2));
	errno = 0;
	ck_assert_int_eq(regex_int(&m[1], "-99999999999999999999", 0), INT_MIN);
	ck_assert_int_eq(errno, ERANGE);
}
END_TEST

START_TEST(test_regex_dbl) {
	regmatch_t m[6];
	char big[80];
	ck_assert(match(NUM_RE, "v=-1.5e3;", m, 2));
	MEME_UT_ASSERT_NEAR(regex_dbl(&m[1], "v=-1.5e3;"), -1500.0, 0);
	ck_assert(match("(a)|(" NUM_RE ")", "7.25", m, 5));
	MEME_UT_ASSERT_NEAR(regex_dbl(&m[2], "7.25"), 7.25, 0);
	/* group 1 did not participate */
	MEME_UT_ASSERT_NEAR(regex_dbl(&m[1], "7.25"), 0.0, 0);
	/* longer than the internal buffer: 0.5 padded with zeros */
	strcpy(big, "0.5");
	memset(big + 3, '0', 70);
	big[73] = '\0';
	ck_assert(match("([0-9.]+)", big, m, 2));
	MEME_UT_ASSERT_NEAR(regex_dbl(&m[1], big), 0.5, 0);
}
END_TEST

START_TEST(test_regex_log10_dbl) {
	regmatch_t m[6];
	ck_assert(match("([0-9.e+-]+)", "1e-10", m, 2));
	MEME_UT_ASSERT_NEAR(regex_log10_dbl(&m[1], "1e-10"), -10.0, 1e-12);
	ck_assert(match("([0-9.e+-]+)", "2e-3", m, 2));
	MEME_UT_ASSERT_NEAR(regex_log10_dbl(&m[1], "2e-3"), log10(2.0) - 3, 1e-12);
	ck_assert(match("([0-9.e+-]+)", "1000", m, 2));
	MEME_UT_ASSERT_NEAR(regex_log10_dbl(&m[1], "1000"), 3.0, 1e-12);
	ck_assert(match("(x)|(y)", "y", m, 3));
	MEME_UT_ASSERT_NEAR(regex_log10_dbl(&m[1], "y"), 0.0, 0);
}
END_TEST

START_TEST(test_regex_chr) {
	regmatch_t m[6];
	ck_assert(match("<(.)>", "a<q>b", m, 2));
	ck_assert_int_eq(regex_chr(&m[1], "a<q>b"), 'q');
	ck_assert(match("<(.*)>", "a<qr>b", m, 2));
	ck_assert_int_eq(regex_chr(&m[1], "a<qr>b"), 0);
	ck_assert(match("<(.*)>", "<>", m, 2));
	ck_assert_int_eq(regex_chr(&m[1], "<>"), 0);
	ck_assert(match("(x)|(y)", "y", m, 3));
	ck_assert_int_eq(regex_chr(&m[1], "y"), 0);
}
END_TEST

START_TEST(test_regex_str) {
	regmatch_t m[6];
	char *s;
	ck_assert(match("(w[a-z]+)", "hello world", m, 2));
	s = regex_str(&m[1], "hello world");
	ck_assert_str_eq(s, "world");
	free(s);
	ck_assert(match("(x)|(y)", "y", m, 3));
	s = regex_str(&m[1], "y");
	ck_assert_str_eq(s, "");
	free(s);
	ck_assert(match("(x*)", "abc", m, 2));
	s = regex_str(&m[1], "abc");
	ck_assert_str_eq(s, "");
	free(s);
}
END_TEST

START_TEST(test_regex_strncpy) {
	regmatch_t m[6];
	char dest[16];
	ck_assert(match("(hel+o)", "say hello!", m, 2));
	regex_strncpy(&m[1], "say hello!", dest, sizeof(dest));
	ck_assert_str_eq(dest, "hello");
	/* truncated to leave room for the terminator */
	regex_strncpy(&m[1], "say hello!", dest, 4);
	ck_assert_str_eq(dest, "hel");
	regex_strncpy(&m[1], "say hello!", dest, 5);
	ck_assert_str_eq(dest, "hell");
	regex_strncpy(&m[1], "say hello!", dest, 6);
	ck_assert_str_eq(dest, "hello");
}
END_TEST

START_TEST(test_regex_cmp) {
	regmatch_t m[6];
	const char *str = "..abc..";
	ck_assert(match("(abc)", str, m, 2));
	ck_assert_int_eq(regex_cmp(&m[1], str, "abc"), 0);
	ck_assert(regex_cmp(&m[1], str, "abd") < 0);
	ck_assert(regex_cmp(&m[1], str, "abb") > 0);
	/* the match is longer than the comparison string */
	ck_assert(regex_cmp(&m[1], str, "ab") > 0);
	/* the match is shorter than the comparison string */
	ck_assert_int_eq(regex_cmp(&m[1], str, "abcd"), -1);
	ck_assert(regex_cmp(&m[1], str, "ABC") > 0);
}
END_TEST

START_TEST(test_regex_casecmp) {
	regmatch_t m[6];
	const char *str = "..AbC..";
	ck_assert(match("(AbC)", str, m, 2));
	ck_assert_int_eq(regex_casecmp(&m[1], str, "abc"), 0);
	ck_assert_int_eq(regex_casecmp(&m[1], str, "ABC"), 0);
	ck_assert(regex_casecmp(&m[1], str, "abd") < 0);
	ck_assert(regex_casecmp(&m[1], str, "ab") > 0);
	ck_assert_int_eq(regex_casecmp(&m[1], str, "abcd"), -1);
}
END_TEST

START_TEST(test_num_re_macros) {
	regex_t re, pre;
	regmatch_t m[6];
	regcomp_or_die("num", &re, "^" NUM_RE "$", REG_EXTENDED);
	regcomp_or_die("pos", &pre, "^" POS_NUM_RE "$", REG_EXTENDED);
	ck_assert(regexec_or_die("num", &re, "-2.5e-3", 2, m, 0));
	MEME_UT_ASSERT_NEAR(regex_dbl(&m[1], "-2.5e-3"), -0.0025, 1e-15);
	ck_assert(regexec_or_die("num", &re, ".5", 2, m, 0));
	ck_assert(regexec_or_die("num", &re, "+12", 2, m, 0));
	ck_assert(!regexec_or_die("num", &re, "abc", 2, m, 0));
	ck_assert(!regexec_or_die("num", &re, "1.2.3", 2, m, 0));
	ck_assert(regexec_or_die("pos", &pre, "3.5", 2, m, 0));
	ck_assert(regexec_or_die("pos", &pre, "+3.5", 2, m, 0));
	ck_assert(!regexec_or_die("pos", &pre, "-3.5", 2, m, 0));
	regfree(&re);
	regfree(&pre);
}
END_TEST

/* ------------------------------------------------------------------ suite */

static Suite *make_alphabet_bg_suite(void) {
	Suite *s = suite_create("alphabet_bg");
	TCase *tc;

	tc = tcase_create("compare");
	tcase_add_test(tc, test_alph_sym_cmp_classes);
	tcase_add_test(tc, test_alph_str_cmp_order);
	suite_add_tcase(s, tc);

	tc = tcase_create("builtin");
	tcase_add_test(tc, test_alph_dna_layout);
	tcase_add_test(tc, test_alph_dna_encoding);
	tcase_add_test(tc, test_alph_dna_complements);
	tcase_add_test(tc, test_alph_dna_names_colours_aliases);
	tcase_add_test(tc, test_alph_rna_and_protein);
	tcase_add_test(tc, test_alph_is_prime);
	tcase_add_test(tc, test_alph_generic);
	tcase_add_test(tc, test_alph_hold_release);
	suite_add_tcase(s, tc);

	tc = tcase_create("reader");
	tcase_add_test(tc, test_reader_mini_alphabet);
	tcase_add_test(tc, test_reader_comments_and_blank_lines);
	tcase_add_test(tc, test_reader_line_api_matches_update);
	tcase_add_test(tc, test_reader_byte_at_a_time);
	tcase_add_test(tc, test_reader_crlf_line_endings);
	tcase_add_test(tc, test_reader_header_variants);
	tcase_add_test(tc, test_reader_case_insensitivity);
	tcase_add_test(tc, test_reader_aliases);
	tcase_add_test(tc, test_reader_missing_wildcard_created);
	tcase_add_test(tc, test_reader_ambiguous_symbols_with_same_comprise_merge);
	tcase_add_test(tc, test_reader_header_name_warnings);
	tcase_add_test(tc, test_reader_colours_assigned);
	tcase_add_test(tc, test_reader_names_decoded);
	tcase_add_test(tc, test_reader_error_duplicate_core);
	tcase_add_test(tc, test_reader_error_missing_header);
	tcase_add_test(tc, test_reader_error_undefined_comprise);
	tcase_add_test(tc, test_reader_error_reserved_wildcard);
	tcase_add_test(tc, test_reader_warning_duplicate_comprise);
	tcase_add_test(tc, test_reader_error_undefined_complement);
	tcase_add_test(tc, test_reader_error_unmatched_line);
	tcase_add_test(tc, test_reader_error_extension_checks);
	tcase_add_test(tc, test_reader_alphabet_not_ready_until_done);
	tcase_add_test(tc, test_reader_api_builtin_style_input);
	tcase_add_test(tc, test_alph_load_file);
	suite_add_tcase(s, tc);

	tc = tcase_create("print");
	tcase_add_test(tc, test_alph_print_header_and_body);
	tcase_add_test(tc, test_alph_print_header_flavours);
	tcase_add_test(tc, test_alph_print_roundtrip_builtin);
	tcase_add_test(tc, test_alph_print_xml);
	tcase_add_test(tc, test_alph_print_xml_like_and_pad);
	tcase_add_test(tc, test_alph_xml_id);
	tcase_add_test(tc, test_alph_print_json_minimised);
	tcase_add_test(tc, test_alph_print_json_like_and_aliases);
	tcase_add_test(tc, test_alph_print_xml_like_rna_protein);
	tcase_add_test(tc, test_alph_print_gap_aliases);
	suite_add_tcase(s, tc);

	tc = tcase_create("compare_alphabets");
	tcase_add_test(tc, test_alph_equal_cases);
	tcase_add_test(tc, test_alph_equal_differs_in_fields);
	tcase_add_test(tc, test_alph_core_subset);
	tcase_add_test(tc, test_alph_pick_and_guess);
	tcase_add_test(tc, test_alph_pick_counts_wildcard_alias);
	tcase_add_test(tc, test_alph_test_progressive_guess);
	tcase_add_test(tc, test_alph_test_with_known_alphabet);
	tcase_add_test(tc, test_alph_type_strings);
	tcase_add_test(tc, test_alph_check_symbols);
	suite_add_tcase(s, tc);

	tc = tcase_create("sequences");
	tcase_add_test(tc, test_alph_string_and_ambiguous_count);
	tcase_add_test(tc, test_translate_seq_flags);
	tcase_add_test(tc, test_invcomp_seq);
	tcase_add_test(tc, test_invcomp_seq_is_involution);
	tcase_add_test(tc, test_is_palindrome);
	tcase_add_test(tc, test_seq2r_encoding);
	tcase_add_test(tc, test_dhash_seq_core_only);
	tcase_add_test(tc, test_dhash_seq_full_alphabet);
	tcase_add_test(tc, test_xlate_dna2protein_and_dhash);
	tcase_add_test(tc, test_xlate_print);
	suite_add_tcase(s, tc);

	tc = tcase_create("frequencies");
	tcase_add_test(tc, test_calc_ambigs_linear);
	tcase_add_test(tc, test_average_freq_with_complement);
	tcase_add_test(tc, test_average_rc_markov_model_order0);
	tcase_add_test(tc, test_average_rc_markov_model_order1);
	tcase_add_test(tc, test_complement_swap_freqs_same_array);
	tcase_add_test(tc, test_complement_swap_freqs_two_arrays);
	tcase_add_test(tc, test_complement_swap_freqs_recomputes_ambigs);
	tcase_add_test(tc, test_dist_ambigs);
	tcase_add_test(tc, test_dist_ambigs_two_symbol_ambiguity);
	tcase_add_test(tc, test_get_uniform_frequencies);
	tcase_add_test(tc, test_get_nrdb_frequencies);
	tcase_add_test(tc, test_get_mast_frequencies);
	tcase_add_test(tc, test_normalize_frequencies_pseudocount);
	suite_add_tcase(s, tc);

	tc = tcase_create("markov_models");
	tcase_add_test(tc, test_resize_markov_model_order0);
	tcase_add_test(tc, test_resize_markov_model_order1);
	tcase_add_test(tc, test_extend_markov_model_order0_sums);
	tcase_add_test(tc, test_extend_markov_model_order0_average_and_logs);
	tcase_add_test(tc, test_extend_markov_model_wildcard_only_order1);
	tcase_add_test(tc, test_extrapolate_markov_model_order0);
	tcase_add_test(tc, test_extrapolate_markov_model_order1_relations);
	tcase_add_test(tc, test_load_markov_model_without_alph_order1);
	tcase_add_test(tc, test_load_markov_model_order_limit);
	tcase_add_test(tc, test_load_markov_model_null_order);
	tcase_add_test(tc, test_load_markov_model_formatting);
	tcase_add_test(tc, test_load_markov_model_with_alphabet);
	tcase_add_test(tc, test_get_file_frequencies_and_background);
	tcase_add_test(tc, test_calculate_markov_model_counts);
	tcase_add_test(tc, test_calculate_markov_model_pseudocount);
	tcase_add_test(tc, test_calculate_markov_model_joining_sequences);
	tcase_add_test(tc, test_calculate_markov_model_ambiguous_breaks_chain);
	tcase_add_test(tc, test_calculate_markov_model_order0_probabilities_sum_to_one);
	tcase_add_test(tc, test_log_cumulative_background_order1);
	tcase_add_test(tc, test_log_cumulative_background_unknown_resets_history);
	tcase_add_test(tc, test_log_cumulative_background_order0_full_alphabet);
	tcase_add_test(tc, test_log_cumulative_background_empty);
	suite_add_tcase(s, tc);

	tc = tcase_create("fasta_get_markov");
	tcase_add_test(tc, test_fgm_counts_order1);
	tcase_add_test(tc, test_fgm_header_comments);
	tcase_add_test(tc, test_fgm_frequencies_norc_nopseudo);
	tcase_add_test(tc, test_fgm_frequencies_with_reverse_complement);
	tcase_add_test(tc, test_fgm_frequencies_with_pseudocount);
	tcase_add_test(tc, test_fgm_sequences_wrap_across_lines_and_records);
	tcase_add_test(tc, test_fgm_ambiguous_symbols_are_not_counted);
	tcase_add_test(tc, test_fgm_seqc_file_and_rna);
	tcase_add_test(tc, test_fgm_protein_and_guessed_alphabet);
	tcase_add_test(tc, test_fgm_custom_alphabet_and_full);
	tcase_add_test(tc, test_fgm_temp_file_result_loads);
	tcase_add_test(tc, test_get_markov_from_sequences_no_rc);
	tcase_add_test(tc, test_get_markov_from_sequences_rc);
	tcase_add_test(tc, test_get_markov_from_sequences_custom_alphabet_file);
	tcase_add_test(tc, test_fgm_status_alarm_flag);
	suite_add_tcase(s, tc);

	tc = tcase_create("hash_table");
	tcase_add_test(tc, test_hash_str_insert_lookup);
	tcase_add_test(tc, test_hash_two_part_keys);
	tcase_add_test(tc, test_hash_values);
	tcase_add_test(tc, test_hash_remove);
	tcase_add_test(tc, test_hash_collision_chain_removal);
	tcase_add_test(tc, test_hash_many_keys);
	tcase_add_test(tc, test_hash_destroy_frees_values);
	tcase_add_test(tc, test_hash_get_keys);
	tcase_add_test(tc, test_hash_null_string_key);
	suite_add_tcase(s, tc);

	tc = tcase_create("regex_utils");
	tcase_add_test(tc, test_regcomp_regexec_or_die);
	tcase_add_test(tc, test_regex_int_with_base);
	tcase_add_test(tc, test_regex_int_clamps_out_of_range);
	tcase_add_test(tc, test_regex_dbl);
	tcase_add_test(tc, test_regex_log10_dbl);
	tcase_add_test(tc, test_regex_chr);
	tcase_add_test(tc, test_regex_str);
	tcase_add_test(tc, test_regex_strncpy);
	tcase_add_test(tc, test_regex_cmp);
	tcase_add_test(tc, test_regex_casecmp);
	tcase_add_test(tc, test_num_re_macros);
	suite_add_tcase(s, tc);
	return s;
}

static void remove_dir(const char *dir) {
	DIR *d = opendir(dir);
	struct dirent *e;
	char path[2048];
	if (d != NULL) {
		while ((e = readdir(d)) != NULL) {
			if (strcmp(e->d_name, ".") == 0 || strcmp(e->d_name, "..") == 0) continue;
			snprintf(path, sizeof(path), "%s/%s", dir, e->d_name);
			unlink(path);
		}
		closedir(d);
	}
	rmdir(dir);
}

/* The tests write and read files by relative name: run them in a private
 * directory under TMPDIR (default /tmp), removed at the end. */
int main(void) {
	char dir[1024];
	SRunner *sr;
	int nfail;
	const char *tmp = getenv("TMPDIR");
	if (tmp == NULL || *tmp == '\0') tmp = "/tmp";
	snprintf(dir, sizeof(dir), "%s/meme_ut_alphabet_bg.XXXXXX", tmp);
	if (mkdtemp(dir) == NULL) { perror("mkdtemp"); return 2; }
	if (chdir(dir) != 0) { perror("chdir"); return 2; }
	sr = srunner_create(make_alphabet_bg_suite());
	srunner_run_all(sr, CK_NORMAL);
	nfail = srunner_ntests_failed(sr);
	srunner_free(sr);
	if (chdir("/") == 0) remove_dir(dir);
	return nfail ? 1 : 0;
}
