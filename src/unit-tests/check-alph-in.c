/****************************************************************************
 * FILE: check-alph-in.c
 * AUTHOR: James Johnson
 * PROJECT: MEME
 * DESCRIPTION: Test alph-in related code.
 * COPYRIGHT: 2015, UQ
 ****************************************************************************/
#include <stdarg.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
#include "check-alph-in.h"
#include "../alph-in.c"
#include "../motif-in.h"

#define SLOP 1e-12

const char *ALPHABET_RNA_SPEC = "data/rna_alph.txt";
const char *ALPHABET_DNA_SPEC = "data/dna_alph.txt";
const char *ALPHABET_XDNA_SPEC = "data/extended_dna_alph.txt";

/*******************************************************************
 * Compare 2 zero terminated uint8 arrays
 ********************************************************************/
int cmp_uint8_array(uint8_t* a1, uint8_t* a2) {
  int i;
  for (i = 0; a1[i] != 0 && a2[i] != 0; i++) {
    if (a1[i] != a2[i]) return a1[i] - a2[i];
  }
  if (a1[i] == 0 && a2[i] == 0) {
    return 0;
  } else if (a1[i] == 0) {
    return -1;
  } else {
    return 1;
  }
}

/*******************************************************************
 * Check that we correctly read a unusual custom alphabet from a file.
 ********************************************************************/
START_TEST(test_read_alphabet_from_file) {

  int i;
  ALPH_T* alphabet = alph_load(ALPHABET_XDNA_SPEC, true);
  fail_if(alphabet == NULL);
  // test that everything is exactly as we expect it to be
  ck_assert_str_eq("DNA with covalent modifications", alphabet->alph_name);
  ck_assert_int_eq(12, alphabet->ncore);
  ck_assert_int_eq(30, alphabet->nfull); // including the auto generated wildcard
  ck_assert_str_eq("?ACGTcfhm1234?z9NVHDBy8MRWSYKx7", alphabet->symbols);
  char* expected_aliases[31] = {
    "" /* ? */, "" /* A */, "" /* C */, "" /* G */, "" /* T */,
    "" /* c */, "" /* f */, "" /* h */, "" /* m */, "" /* 1 */,
    "" /* 2 */, "" /* 3 */, "" /* 4 */, "" /* ? */, "" /* z */, "" /* 9 */,
    "X" /* N */, "" /* V */, "" /* H */, "" /* D */, "" /* B */,
    "" /* y */, "" /* 8 */, "" /* M */, "" /* R */, "" /* W */,
    "" /* S */, "" /* Y */, "" /* K */, "" /* x */, "" /* 7 */
  };
  for (i = 0; i < 31; i++) {
    ck_assert_str_eq(expected_aliases[i], alphabet->aliases[i]);
  }
  char* expected_names[31] = {
    "Unknown" /* ? */, "Adenine" /* A */, "Cytosine" /* C */, "Guanine" /* G */, "Thymine" /* T */,
    "5-Carboxylcytosine" /* c */, "5-Formylcytosine" /* f */, "5-Hydroxymethylcytosine" /* h */, "5-Methylcytosine" /* m */, "Guanine:5-Methylcytosine" /* 1 */,
    "Guanine:5-Hydroxymethylcytosine" /* 2 */, "Guanine:5-Formylcytosine" /* 3 */, "Guanine:5-Carboxylcytosine" /* 4 */, "?" /* ? */, "z" /* z */, "9" /* 9 */,
    "N" /* N */, "V" /* V */, "H" /* H */, "D" /* D */, "B" /* B */,
    "y" /* y */, "8" /* 8 */, "M" /* M */, "R" /* R */, "W" /* W */,
    "S" /* S */, "Y" /* Y */, "K" /* K */, "x" /* x */, "7" /* 7 */
  };
  for (i = 0; i < 31; i++) {
    ck_assert_str_eq(expected_names[i], alphabet->names[i]);
  }
  uint32_t expected_colours[31] = {
    0 /* ? */, 0x8510A8 /* A */, 0xA50026 /* C */, 0x313695 /* G */, 0xA89610 /* T */,
    0xFEE090 /* c */, 0xFDAE61 /* f */, 0xF46D43 /* h */, 0xD73027 /* m */, 0x4575B4 /* 1 */,
    0x74ADD1 /* 2 */, 0xABD9E9 /* 3 */, 0xE0F3F8 /* 4 */, 0 /* ? */, 0 /* z */, 0 /* 9 */,
    0 /* N */, 0 /* V */, 0 /* H */, 0 /* D */, 0 /* B */,
    0 /* y */, 0 /* 8 */, 0 /* M */, 0 /* R */, 0 /* W */,
    0 /* S */, 0 /* Y */, 0 /* K */, 0 /* x */, 0 /* 7 */
  };
  for (i = 0; i < 31; i++) {
    ck_assert_uint_eq(expected_colours[i], alphabet->colours[i]);
  }
  uint8_t expected_ncomprise[31] = {
    0 /* ? */, 1 /* A */, 1 /* C */, 1 /* G */, 1 /* T */,
    1 /* c */, 1 /* f */, 1 /* h */, 1 /* m */, 1 /* 1 */,
    1 /* 2 */, 1 /* 3 */, 1 /* 4 */, 12 /* ? */, 5 /* z */, 5 /* 9 */,
    4 /* N */, 3 /* V */, 3 /* H */, 3 /* D */, 3 /* B */,
    3 /* y */, 3 /* 8 */, 2 /* M */, 2 /* R */, 2 /* W */,
    2 /* S */, 2 /* Y */, 2 /* K */, 2 /* x */, 2 /* 7 */
  };
  for (i = 0; i < 31; i++) {
    ck_assert_uint_eq(expected_ncomprise[i], alphabet->ncomprise[i]);
  }
  // create an array of arrays to compare with the comprise array
  uint8_t c__[1] = {0};
  uint8_t c_A[2] = {1, 0};  uint8_t c_C[2] = {2, 0};  uint8_t c_G[2] = {3, 0};
  uint8_t c_T[2] = {4, 0};  uint8_t c_c[2] = {5, 0};  uint8_t c_f[2] = {6, 0};
  uint8_t c_h[2] = {7, 0};  uint8_t c_m[2] = {8, 0};  uint8_t c_1[2] = {9, 0};
  uint8_t c_2[2] = {10, 0};  uint8_t c_3[2] = {11, 0}; uint8_t c_4[2] = {12, 0};
  uint8_t c_z[6] = {2, 5, 6, 7, 8, 0};  uint8_t c_9[6] = {3, 9, 10, 11, 12, 0};
  uint8_t c_wild[13] = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 0};
  uint8_t c_N[5] = {1, 2, 3, 4, 0};
  uint8_t c_V[4] = {1, 2, 3, 0}; uint8_t c_H[4] = {1, 2, 4, 0};
  uint8_t c_D[4] = {1, 3, 4, 0}; uint8_t c_B[4] = {2, 3, 4, 0};
  uint8_t c_y[4] = {2, 5, 6, 0}; uint8_t c_8[4] = {3, 11, 12, 0};
  uint8_t c_M[3] = {1, 2, 0}; uint8_t c_R[3] = {1, 3, 0};
  uint8_t c_W[3] = {1, 4, 0}; uint8_t c_S[3] = {2, 3, 0};
  uint8_t c_Y[3] = {2, 4, 0}; uint8_t c_K[3] = {3, 4, 0};
  uint8_t c_x[3] = {7, 8, 0};  uint8_t c_7[3] = {9, 10, 0};
  uint8_t* expected_comprise[31] = {
    c__, c_A, c_C, c_G, c_T, c_c, c_f, c_h, c_m, c_1,
    c_2, c_3, c_4, c_wild, c_z, c_9, c_N, c_V, c_H, c_D, c_B,
    c_y, c_8, c_M, c_R, c_W, c_S, c_Y, c_K, c_x, c_7
  };
  for (i = 0; i < 31; i++) {
    ck_assert_msg(cmp_uint8_array(expected_comprise[i], alphabet->comprise[i]) == 0,
        "Comprising characters for %c do not match expected", alphabet->symbols[i]);
  }
  
  uint8_t expected_complement[31] = {
    0 /* ? */, 4 /* A */, 3 /* C */, 2 /* G */, 1 /* T */,
    12 /* c */, 11 /* f */, 10 /* h */, 9 /* m */, 8 /* 1 */,
    7 /* 2 */, 6 /* 3 */, 5 /* 4 */, 13 /* ? */, 15 /* z */, 14 /* 9 */,
    16 /* N */, 20 /* V */, 19 /* H */, 18 /* D */, 17 /* B */,
    22 /* y */, 21 /* 8 */, 28 /* M */, 27 /* R */, 25 /* W */,
    26 /* S */, 24 /* Y */, 23 /* K */, 30 /* x */, 29 /* 7 */
  };
  for (i = 0; i < 31; i++) {
    ck_assert_msg(expected_complement[i] == alphabet->complement[i],
        "Complement of %c does not match expected: %d != %d", 
        alphabet->symbols[i], expected_complement[i], alphabet->complement[i]);
  }
  ck_assert_uint_eq(13, alphabet->wildcard);

  uint8_t expected_encode[256] = {
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* control chars */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* control chars */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* Space to / */
    0, 9, 10, 11, 12, 0, 0, 30, 22, 15, 0, 0, 0, 0, 0, 13, /* 0 to ? */
    0, 1, 20, 2, 19, 0, 0, 3, 18, 0, 0, 28, 0, 23, 16, 0, /* @ to O */
    0, 0, 24, 26, 4, 0, 17, 25, 16, 27, 0, 0, 0, 0, 0, 0, /* P to _ */
    0, 0, 0, 5, 0, 0, 6, 0, 7, 0, 0, 0, 0, 8, 0, 0, /* ` to o */
    0, 0, 0, 0, 0, 0, 0, 0, 29, 21, 14, 0, 0, 0, 0, 0, /* p to DEL */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0
  };
  for (i = 0; i < 256; i++) {
    ck_assert_msg(expected_encode[i] == alphabet->encode[i],
        "Encode of 0x%02X does not match expected: %d != %d", 
        i, expected_encode[i], alphabet->encode[i]);
  }
  uint8_t expected_encode2core[256] = {
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* control chars */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* control chars */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* Space to / */
    0, 9, 10, 11, 12, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* 0 to ? */
    0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, /* @ to O */
    0, 0, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* P to _ */
    0, 0, 0, 5, 0, 0, 6, 0, 7, 0, 0, 0, 0, 8, 0, 0, /* ` to o */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* p to DEL */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0
  };
  for (i = 0; i < 256; i++) {
    ck_assert_msg(expected_encode2core[i] == alphabet->encode2core[i],
        "Encode2core of 0x%02X does not match expected: %d != %d", 
        i, expected_encode2core[i], alphabet->encode2core[i]);
  }
  uint8_t expected_encodesafe[256] = {
    12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, /* control chars */
    12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, /* control chars */
    12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, /* Space to / */
    12, 8, 9, 10, 11, 12, 12, 29, 21, 14, 12, 12, 12, 12, 12, 12, /* 0 to ? */
    12, 0, 19, 1, 18, 12, 12, 2, 17, 12, 12, 27, 12, 22, 15, 12, /* @ to O */
    12, 12, 23, 25, 3, 12, 16, 24, 15, 26, 12, 12, 12, 12, 12, 12, /* P to _ */
    12, 12, 12, 4, 12, 12, 5, 12, 6, 12, 12, 12, 12, 7, 12, 12, /* ` to o */
    12, 12, 12, 12, 12, 12, 12, 12, 28, 20, 13, 12, 12, 12, 12, 12, /* p to DEL */
    12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12,
    12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12,
    12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12,
    12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12,
    12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12,
    12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12,
    12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12,
    12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12
  };
  for (i = 0; i < 256; i++) {
    ck_assert_msg(expected_encodesafe[i] == alphabet->encodesafe[i],
        "Encodesafe of 0x%02X does not match expected: %d != %d", 
        i, expected_encodesafe[i], alphabet->encodesafe[i]);
  }
  uint8_t expected_encodesafe2core[256] = {
    12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, /* control chars */
    12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, /* control chars */
    12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, /* Space to / */
    12, 8, 9, 10, 11, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, /* 0 to ? */
    12, 0, 12, 1, 12, 12, 12, 2, 12, 12, 12, 12, 12, 12, 12, 12, /* @ to O */
    12, 12, 12, 12, 3, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, /* P to _ */
    12, 12, 12, 4, 12, 12, 5, 12, 6, 12, 12, 12, 12, 7, 12, 12, /* ` to o */
    12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, /* p to DEL */
    12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12,
    12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12,
    12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12,
    12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12,
    12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12,
    12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12,
    12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12,
    12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12
  };
  for (i = 0; i < 256; i++) {
    ck_assert_msg(expected_encodesafe2core[i] == alphabet->encodesafe2core[i],
        "Encodesafe2core of 0x%02X does not match expected: %d != %d", 
        i, expected_encodesafe2core[i], alphabet->encodesafe2core[i]);
  }

  alph_release(alphabet);

}
END_TEST

START_TEST(test_read_rna_alphabet_from_file) {
  int i;
  ALPH_T* alphabet = alph_load(ALPHABET_RNA_SPEC, true);
  fail_if(alphabet == NULL);
  // test that everything is exactly as we expect it to be
  ck_assert_str_eq("RNA", alphabet->alph_name);
  ck_assert_int_eq(4, alphabet->ncore);
  ck_assert_int_eq(15, alphabet->nfull);
  ck_assert_str_eq("?ACGUNVHDBMRWSYK", alphabet->symbols);
  char* expected_aliases[16] = {
    "" /* ? */, 
    "" /* A */, "" /* C */, "" /* G */, "T" /* U */, "X" /* N */,
    "" /* V */, "" /* H */, "" /* D */, "" /* B */,  "" /* M */, 
    "" /* R */, "" /* W */,  "" /* S */, "" /* Y */, "" /* K */
  };
  for (i = 0; i < 16; i++) {
    ck_assert_str_eq(expected_aliases[i], alphabet->aliases[i]);
  }
  char* expected_names[16] = {
    "Unknown" /* ? */, "Adenine" /* A */, "Cytosine" /* C */, "Guanine" /* G */, "Uracil" /* U */,
    "Any base" /* N */, "Not U" /* V */, "Not G" /* H */, "Not C" /* D */, "Not A" /* B */,
    "Amino" /* M */, "Purine" /* R */, "Weak" /* W */, "Strong" /* S */, "Pyrimidine" /* Y */, "Keto" /* K */
  };
  for (i = 0; i < 16; i++) {
    ck_assert_str_eq(expected_names[i], alphabet->names[i]);
  }
  uint32_t expected_colours[16] = {
    0 /* ? */, 0xCC0000 /* A */, 0x0000CC /* C */, 0xFFB300 /* G */, 0x008000 /* U */,
    0 /* N */, 0 /* V */, 0 /* H */, 0 /* D */, 0 /* B */,
    0 /* M */, 0 /* R */, 0 /* W */, 0 /* S */, 0 /* Y */, 0 /* K */
  };
  for (i = 0; i < 16; i++) {
    ck_assert_msg(expected_colours[i] == alphabet->colours[i],
        "Colour for %c at index %d was %06X but %06X was expected",
        alphabet->symbols[i], i, alphabet->colours[i], expected_colours[i]); 
  }
  uint8_t expected_ncomprise[16] = {
    0 /* ? */, 1 /* A */, 1 /* C */, 1 /* G */, 1 /* T */,
    4 /* N */, 3 /* V */, 3 /* H */, 3 /* D */, 3 /* B */,
    2 /* M */, 2 /* R */, 2 /* W */, 2 /* S */, 2 /* Y */, 2 /* K */
  };
  for (i = 0; i < 16; i++) {
    ck_assert_msg(expected_ncomprise[i] == alphabet->ncomprise[i],
        "ncomprise for %c at index %d was %d but %d was expected",
        alphabet->symbols[i], i, alphabet->ncomprise[i], expected_ncomprise[i]);
  }
  // create an array of arrays to compare with the comprise array
  uint8_t c__[1] = {0};
  uint8_t c_A[2] = {1, 0}; uint8_t c_C[2] = {2, 0};
  uint8_t c_G[2] = {3, 0}; uint8_t c_U[2] = {4, 0}; 
  uint8_t c_N[5] = {1, 2, 3, 4, 0};
  uint8_t c_V[4] = {1, 2, 3, 0}; uint8_t c_H[4] = {1, 2, 4, 0};
  uint8_t c_D[4] = {1, 3, 4, 0}; uint8_t c_B[4] = {2, 3, 4, 0};
  uint8_t c_M[3] = {1, 2, 0}; uint8_t c_R[3] = {1, 3, 0};
  uint8_t c_W[3] = {1, 4, 0}; uint8_t c_S[3] = {2, 3, 0};
  uint8_t c_Y[3] = {2, 4, 0}; uint8_t c_K[3] = {3, 4, 0};
  uint8_t* expected_comprise[16] = {
    c__, c_A, c_C, c_G, c_U, c_N, c_V, c_H, c_D, c_B,
    c_M, c_R, c_W, c_S, c_Y, c_K
  };
  for (i = 0; i < 16; i++) {
    ck_assert_msg(cmp_uint8_array(expected_comprise[i], alphabet->comprise[i]) == 0,
        "Comprising characters for %c at index %d do not match expected", alphabet->symbols[i], i);
  }
  
  uint8_t expected_complement[16] = {
    0 /* ? */, 0 /* A */, 0 /* C */, 0 /* G */, 0 /* U */,
    0 /* N */, 0 /* V */, 0 /* H */, 0 /* D */, 0 /* B */,
    0 /* M */, 0 /* R */, 0 /* W */, 0 /* S */, 0 /* Y */,
    0 /* K */
  };
  for (i = 0; i < 16; i++) {
    ck_assert_msg(expected_complement[i] == alphabet->complement[i],
        "Complement of %c at index %d was %d but %d was expected", 
        alphabet->symbols[i], i, alphabet->complement[i], expected_complement[i]);
  }
  ck_assert_uint_eq(5, alphabet->wildcard);

  uint8_t expected_encode[256] = {
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* control chars */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* control chars */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* Space to / */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* 0 to ? */
    0, 1, 9, 2, 8, 0, 0, 3, 7, 0, 0, 15, 0, 10, 5, 0, /* @ to O */
    0, 0, 11, 13, 4, 4, 6, 12, 5, 14, 0, 0, 0, 0, 0, 0, /* P to _ */
    0, 1, 9, 2, 8, 0, 0, 3, 7, 0, 0, 15, 0, 10, 5, 0, /* ` to o */
    0, 0, 11, 13, 4, 4, 6, 12, 5, 14, 0, 0, 0, 0, 0, 0, /* p to DEL */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0
  };
  for (i = 0; i < 256; i++) {
    ck_assert_msg(expected_encode[i] == alphabet->encode[i],
        "Encode of 0x%02X does not match expected: %d != %d", 
        i, expected_encode[i], alphabet->encode[i]);
  }
  uint8_t expected_encode2core[256] = {
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* control chars */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* control chars */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* Space to / */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* 0 to ? */
    0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, /* @ to O */
    0, 0, 0, 0, 4, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* P to _ */
    0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, /* ` to o */
    0, 0, 0, 0, 4, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* p to DEL */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0
  };
  for (i = 0; i < 256; i++) {
    ck_assert_msg(expected_encode2core[i] == alphabet->encode2core[i],
        "Encode2core of 0x%02X does not match expected: %d != %d", 
        i, expected_encode2core[i], alphabet->encode2core[i]);
  }
  uint8_t expected_encodesafe[256] = {
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* control chars */
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* control chars */
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* Space to / */
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* 0 to ? */
    4, 0, 8, 1, 7, 4, 4, 2, 6, 4, 4, 14, 4, 9, 4, 4, /* @ to O */
    4, 4, 10, 12, 3, 3, 5, 11, 4, 13, 4, 4, 4, 4, 4, 4, /* P to _ */
    4, 0, 8, 1, 7, 4, 4, 2, 6, 4, 4, 14, 4, 9, 4, 4, /* ` to o */
    4, 4, 10, 12, 3, 3, 5, 11, 4, 13, 4, 4, 4, 4, 4, 4, /* p to DEL */
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4
  };
  for (i = 0; i < 256; i++) {
    ck_assert_msg(expected_encodesafe[i] == alphabet->encodesafe[i],
        "Encodesafe of 0x%02X does not match expected: %d != %d", 
        i, expected_encodesafe[i], alphabet->encodesafe[i]);
  }
  uint8_t expected_encodesafe2core[256] = {
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* control chars */
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* control chars */
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* Space to / */
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* 0 to ? */
    4, 0, 4, 1, 4, 4, 4, 2, 4, 4, 4, 4, 4, 4, 4, 4, /* @ to O */
    4, 4, 4, 4, 3, 3, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* P to _ */
    4, 0, 4, 1, 4, 4, 4, 2, 4, 4, 4, 4, 4, 4, 4, 4, /* ` to o */
    4, 4, 4, 4, 3, 3, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* p to DEL */
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4
  };
  for (i = 0; i < 256; i++) {
    ck_assert_msg(expected_encodesafe2core[i] == alphabet->encodesafe2core[i],
        "Encodesafe2core of 0x%02X does not match expected: %d != %d", 
        i, expected_encodesafe2core[i], alphabet->encodesafe2core[i]);
  }

  alph_release(alphabet);

}
END_TEST

/*******************************************************************
 * Check that we can read the equivalent of the built in DNA_ALPH
 * from a file
 ********************************************************************/
START_TEST(test_read_dna_alphabet_from_file) {
  int i;
  ALPH_T* alphabet = alph_load(ALPHABET_DNA_SPEC, true);
  fail_if(alphabet == NULL);
  // test that everything is exactly as we expect it to be
  ck_assert_str_eq("ACGT", alphabet->alph_name);
  ck_assert_int_eq(4, alphabet->ncore);
  ck_assert_int_eq(15, alphabet->nfull);
  ck_assert_str_eq("?ACGTNVHDBMRWSYK", alphabet->symbols);
  char* expected_aliases[16] = {
    "" /* ? */, 
    "" /* A */, "" /* C */, "" /* G */, "" /* U */, "X" /* N */,
    "" /* V */, "" /* H */, "" /* D */, "" /* B */,  "" /* M */, 
    "" /* R */, "" /* W */,  "" /* S */, "" /* Y */, "" /* K */
  };
  for (i = 0; i < 16; i++) {
    ck_assert_str_eq(expected_aliases[i], alphabet->aliases[i]);
  }
  char* expected_names[16] = {
    "Unknown" /* ? */, "Adenine" /* A */, "Cytosine" /* C */, "Guanine" /* G */, "Thymine" /* U */,
    "N" /* N */, "V" /* V */, "H" /* H */, "D" /* D */, "B" /* B */,
    "M" /* M */, "R" /* R */, "W" /* W */, "S" /* S */, "Y" /* Y */, "K" /* K */
  };
  for (i = 0; i < 16; i++) {
    ck_assert_str_eq(expected_names[i], alphabet->names[i]);
  }
  uint32_t expected_colours[16] = {
    0 /* ? */, 0xCC0000 /* A */, 0x0000CC /* C */, 0xFFB300 /* G */, 0x008000 /* U */,
    0 /* N */, 0 /* V */, 0 /* H */, 0 /* D */, 0 /* B */,
    0 /* M */, 0 /* R */, 0 /* W */, 0 /* S */, 0 /* Y */, 0 /* K */
  };
  for (i = 0; i < 16; i++) {
    ck_assert_msg(expected_colours[i] == alphabet->colours[i],
        "Colour for %c at index %d was %06X but %06X was expected",
        alphabet->symbols[i], i, alphabet->colours[i], expected_colours[i]); 
  }
  uint8_t expected_ncomprise[16] = {
    0 /* ? */, 1 /* A */, 1 /* C */, 1 /* G */, 1 /* T */,
    4 /* N */, 3 /* V */, 3 /* H */, 3 /* D */, 3 /* B */,
    2 /* M */, 2 /* R */, 2 /* W */, 2 /* S */, 2 /* Y */, 2 /* K */
  };
  for (i = 0; i < 16; i++) {
    ck_assert_msg(expected_ncomprise[i] == alphabet->ncomprise[i],
        "ncomprise for %c at index %d was %d but %d was expected",
        alphabet->symbols[i], i, alphabet->ncomprise[i], expected_ncomprise[i]);
  }
  // create an array of arrays to compare with the comprise array
  uint8_t c__[1] = {0};
  uint8_t c_A[2] = {1, 0}; uint8_t c_C[2] = {2, 0};
  uint8_t c_G[2] = {3, 0}; uint8_t c_U[2] = {4, 0}; 
  uint8_t c_N[5] = {1, 2, 3, 4, 0};
  uint8_t c_V[4] = {1, 2, 3, 0}; uint8_t c_H[4] = {1, 2, 4, 0};
  uint8_t c_D[4] = {1, 3, 4, 0}; uint8_t c_B[4] = {2, 3, 4, 0};
  uint8_t c_M[3] = {1, 2, 0}; uint8_t c_R[3] = {1, 3, 0};
  uint8_t c_W[3] = {1, 4, 0}; uint8_t c_S[3] = {2, 3, 0};
  uint8_t c_Y[3] = {2, 4, 0}; uint8_t c_K[3] = {3, 4, 0};
  uint8_t* expected_comprise[16] = {
    c__, c_A, c_C, c_G, c_U, c_N, c_V, c_H, c_D, c_B,
    c_M, c_R, c_W, c_S, c_Y, c_K
  };
  for (i = 0; i < 16; i++) {
    ck_assert_msg(cmp_uint8_array(expected_comprise[i], alphabet->comprise[i]) == 0,
        "Comprising characters for %c at index %d do not match expected", alphabet->symbols[i], i);
  }
  
  uint8_t expected_complement[16] = {
    0 /* ? */, 4 /* A */, 3 /* C */, 2 /* G */, 1 /* U */,
    5 /* N */, 9 /* V */, 8 /* H */, 7 /* D */, 6 /* B */,
    15 /* M */, 14 /* R */, 12 /* W */, 13 /* S */, 11 /* Y */,
    10 /* K */
  };
  for (i = 0; i < 16; i++) {
    ck_assert_msg(expected_complement[i] == alphabet->complement[i],
        "Complement of %c at index %d was %d but %d was expected", 
        alphabet->symbols[i], i, alphabet->complement[i], expected_complement[i]);
  }
  ck_assert_uint_eq(5, alphabet->wildcard);

  uint8_t expected_encode[256] = {
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* control chars */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* control chars */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* Space to / */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* 0 to ? */
    0, 1, 9, 2, 8, 0, 0, 3, 7, 0, 0, 15, 0, 10, 5, 0, /* @ to O */
    0, 0, 11, 13, 4, 0, 6, 12, 5, 14, 0, 0, 0, 0, 0, 0, /* P to _ */
    0, 1, 9, 2, 8, 0, 0, 3, 7, 0, 0, 15, 0, 10, 5, 0, /* ` to o */
    0, 0, 11, 13, 4, 0, 6, 12, 5, 14, 0, 0, 0, 0, 0, 0, /* p to DEL */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0
  };
  for (i = 0; i < 256; i++) {
    ck_assert_msg(expected_encode[i] == alphabet->encode[i],
        "Encode of 0x%02X does not match expected: %d != %d", 
        i, expected_encode[i], alphabet->encode[i]);
  }
  uint8_t expected_encode2core[256] = {
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* control chars */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* control chars */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* Space to / */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* 0 to ? */
    0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, /* @ to O */
    0, 0, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* P to _ */
    0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, /* ` to o */
    0, 0, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* p to DEL */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0
  };
  for (i = 0; i < 256; i++) {
    ck_assert_msg(expected_encode2core[i] == alphabet->encode2core[i],
        "Encode2core of 0x%02X does not match expected: %d != %d", 
        i, expected_encode2core[i], alphabet->encode2core[i]);
  }
  uint8_t expected_encodesafe[256] = {
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* control chars */
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* control chars */
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* Space to / */
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* 0 to ? */
    4, 0, 8, 1, 7, 4, 4, 2, 6, 4, 4, 14, 4, 9, 4, 4, /* @ to O */
    4, 4, 10, 12, 3, 4, 5, 11, 4, 13, 4, 4, 4, 4, 4, 4, /* P to _ */
    4, 0, 8, 1, 7, 4, 4, 2, 6, 4, 4, 14, 4, 9, 4, 4, /* ` to o */
    4, 4, 10, 12, 3, 4, 5, 11, 4, 13, 4, 4, 4, 4, 4, 4, /* p to DEL */
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4
  };
  for (i = 0; i < 256; i++) {
    ck_assert_msg(expected_encodesafe[i] == alphabet->encodesafe[i],
        "Encodesafe of 0x%02X does not match expected: %d != %d", 
        i, expected_encodesafe[i], alphabet->encodesafe[i]);
  }
  uint8_t expected_encodesafe2core[256] = {
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* control chars */
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* control chars */
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* Space to / */
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* 0 to ? */
    4, 0, 4, 1, 4, 4, 4, 2, 4, 4, 4, 4, 4, 4, 4, 4, /* @ to O */
    4, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* P to _ */
    4, 0, 4, 1, 4, 4, 4, 2, 4, 4, 4, 4, 4, 4, 4, 4, /* ` to o */
    4, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* p to DEL */
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4
  };
  for (i = 0; i < 256; i++) {
    ck_assert_msg(expected_encodesafe2core[i] == alphabet->encodesafe2core[i],
        "Encodesafe2core of 0x%02X does not match expected: %d != %d", 
        i, expected_encodesafe2core[i], alphabet->encodesafe2core[i]);
  }
  
  alph_release(alphabet);

}

END_TEST


/*******************************************************************
 * Check that we can read 3 different formatted motif files and get
 * the same alphabet each time.
 * This also depends on mread but as it is testing the internals of
 * the alphabet I believe it belongs here.
 ********************************************************************/
static const char* motif_files[3] = {"data/motif_meme.txt", "data/motif_meme.xml", "data/motif_meme.html"};
START_TEST(test_read_dna_alphabet_from_motif) {
  int i;
  MREAD_T *mread;
  ALPH_T* alphabet;
  mread = mread_create(motif_files[_i], OPEN_MFILE);
  alphabet = alph_hold(mread_get_alphabet(mread));
  mread_destroy(mread);
  fail_if(alphabet == NULL);
  // test that everything is exactly as we expect it to be
  ck_assert_str_eq("DNA", alphabet->alph_name);
  ck_assert_int_eq(4, alphabet->ncore);
  ck_assert_int_eq(15, alphabet->nfull);
  ck_assert_str_eq("?ACGTNVHDBMRWSYK", alphabet->symbols);
  char* expected_aliases[16] = {
    "" /* ? */, 
    "" /* A */, "" /* C */, "" /* G */, "U" /* T */, "X" /* N */,
    "" /* V */, "" /* H */, "" /* D */, "" /* B */,  "" /* M */, 
    "" /* R */, "" /* W */,  "" /* S */, "" /* Y */, "" /* K */
  };
  for (i = 0; i < 16; i++) {
    ck_assert_str_eq(expected_aliases[i], alphabet->aliases[i]);
  }
  char* expected_names[16] = {
    "Unknown" /* ? */, "Adenine" /* A */, "Cytosine" /* C */, "Guanine" /* G */, "Thymine" /* T */,
    "Any base" /* N */, "Not T" /* V */, "Not G" /* H */, "Not C" /* D */, "Not A" /* B */,
    "Amino" /* M */, "Purine" /* R */, "Weak" /* W */, "Strong" /* S */, "Pyrimidine" /* Y */, "Keto" /* K */
  };
  for (i = 0; i < 16; i++) {
    ck_assert_str_eq(expected_names[i], alphabet->names[i]);
  }
  uint32_t expected_colours[16] = {
    0 /* ? */, 0xCC0000 /* A */, 0x0000CC /* C */, 0xFFB300 /* G */, 0x008000 /* T */,
    0 /* N */, 0 /* V */, 0 /* H */, 0 /* D */, 0 /* B */,
    0 /* M */, 0 /* R */, 0 /* W */, 0 /* S */, 0 /* Y */, 0 /* K */
  };
  for (i = 0; i < 16; i++) {
    ck_assert_msg(expected_colours[i] == alphabet->colours[i],
        "Colour for %c at index %d was %06X but %06X was expected",
        alphabet->symbols[i], i, alphabet->colours[i], expected_colours[i]); 
  }
  uint8_t expected_ncomprise[16] = {
    0 /* ? */, 1 /* A */, 1 /* C */, 1 /* G */, 1 /* T */,
    4 /* N */, 3 /* V */, 3 /* H */, 3 /* D */, 3 /* B */,
    2 /* M */, 2 /* R */, 2 /* W */, 2 /* S */, 2 /* Y */, 2 /* K */
  };
  for (i = 0; i < 16; i++) {
    ck_assert_msg(expected_ncomprise[i] == alphabet->ncomprise[i],
        "ncomprise for %c at index %d was %d but %d was expected",
        alphabet->symbols[i], i, alphabet->ncomprise[i], expected_ncomprise[i]);
  }
  // create an array of arrays to compare with the comprise array
  uint8_t c__[1] = {0};
  uint8_t c_A[2] = {1, 0}; uint8_t c_C[2] = {2, 0};
  uint8_t c_G[2] = {3, 0}; uint8_t c_U[2] = {4, 0}; 
  uint8_t c_N[5] = {1, 2, 3, 4, 0};
  uint8_t c_V[4] = {1, 2, 3, 0}; uint8_t c_H[4] = {1, 2, 4, 0};
  uint8_t c_D[4] = {1, 3, 4, 0}; uint8_t c_B[4] = {2, 3, 4, 0};
  uint8_t c_M[3] = {1, 2, 0}; uint8_t c_R[3] = {1, 3, 0};
  uint8_t c_W[3] = {1, 4, 0}; uint8_t c_S[3] = {2, 3, 0};
  uint8_t c_Y[3] = {2, 4, 0}; uint8_t c_K[3] = {3, 4, 0};
  uint8_t* expected_comprise[16] = {
    c__, c_A, c_C, c_G, c_U, c_N, c_V, c_H, c_D, c_B,
    c_M, c_R, c_W, c_S, c_Y, c_K
  };
  for (i = 0; i < 16; i++) {
    ck_assert_msg(cmp_uint8_array(expected_comprise[i], alphabet->comprise[i]) == 0,
        "Comprising characters for %c at index %d do not match expected", alphabet->symbols[i], i);
  }
  
  uint8_t expected_complement[16] = {
    0 /* ? */, 4 /* A */, 3 /* C */, 2 /* G */, 1 /* U */,
    5 /* N */, 9 /* V */, 8 /* H */, 7 /* D */, 6 /* B */,
    15 /* M */, 14 /* R */, 12 /* W */, 13 /* S */, 11 /* Y */,
    10 /* K */
  };
  for (i = 0; i < 16; i++) {
    ck_assert_msg(expected_complement[i] == alphabet->complement[i],
        "Complement of %c at index %d was %d but %d was expected", 
        alphabet->symbols[i], i, alphabet->complement[i], expected_complement[i]);
  }
  ck_assert_uint_eq(5, alphabet->wildcard);

  uint8_t expected_encode[256] = {
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* control chars */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* control chars */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* Space to / */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* 0 to ? */
    0, 1, 9, 2, 8, 0, 0, 3, 7, 0, 0, 15, 0, 10, 5, 0, /* @ to O */
    0, 0, 11, 13, 4, 4, 6, 12, 5, 14, 0, 0, 0, 0, 0, 0, /* P to _ */
    0, 1, 9, 2, 8, 0, 0, 3, 7, 0, 0, 15, 0, 10, 5, 0, /* ` to o */
    0, 0, 11, 13, 4, 4, 6, 12, 5, 14, 0, 0, 0, 0, 0, 0, /* p to DEL */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0
  };
  for (i = 0; i < 256; i++) {
    ck_assert_msg(expected_encode[i] == alphabet->encode[i],
        "Encode of 0x%02X does not match expected: %d != %d", 
        i, expected_encode[i], alphabet->encode[i]);
  }
  uint8_t expected_encode2core[256] = {
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* control chars */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* control chars */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* Space to / */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* 0 to ? */
    0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, /* @ to O */
    0, 0, 0, 0, 4, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* P to _ */
    0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, /* ` to o */
    0, 0, 0, 0, 4, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, /* p to DEL */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0
  };
  for (i = 0; i < 256; i++) {
    ck_assert_msg(expected_encode2core[i] == alphabet->encode2core[i],
        "Encode2core of 0x%02X does not match expected: %d != %d", 
        i, expected_encode2core[i], alphabet->encode2core[i]);
  }
  uint8_t expected_encodesafe[256] = {
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* control chars */
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* control chars */
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* Space to / */
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* 0 to ? */
    4, 0, 8, 1, 7, 4, 4, 2, 6, 4, 4, 14, 4, 9, 4, 4, /* @ to O */
    4, 4, 10, 12, 3, 3, 5, 11, 4, 13, 4, 4, 4, 4, 4, 4, /* P to _ */
    4, 0, 8, 1, 7, 4, 4, 2, 6, 4, 4, 14, 4, 9, 4, 4, /* ` to o */
    4, 4, 10, 12, 3, 3, 5, 11, 4, 13, 4, 4, 4, 4, 4, 4, /* p to DEL */
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4
  };
  for (i = 0; i < 256; i++) {
    ck_assert_msg(expected_encodesafe[i] == alphabet->encodesafe[i],
        "Encodesafe of 0x%02X does not match expected: %d != %d", 
        i, expected_encodesafe[i], alphabet->encodesafe[i]);
  }
  uint8_t expected_encodesafe2core[256] = {
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* control chars */
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* control chars */
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* Space to / */
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* 0 to ? */
    4, 0, 4, 1, 4, 4, 4, 2, 4, 4, 4, 4, 4, 4, 4, 4, /* @ to O */
    4, 4, 4, 4, 3, 3, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* P to _ */
    4, 0, 4, 1, 4, 4, 4, 2, 4, 4, 4, 4, 4, 4, 4, 4, /* ` to o */
    4, 4, 4, 4, 3, 3, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, /* p to DEL */
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4
  };
  for (i = 0; i < 256; i++) {
    ck_assert_msg(expected_encodesafe2core[i] == alphabet->encodesafe2core[i],
        "Encodesafe2core of 0x%02X does not match expected: %d != %d", 
        i, expected_encodesafe2core[i], alphabet->encodesafe2core[i]);
  }
  
  alph_release(alphabet);

}

END_TEST

static void setup (void) {
}

static void teardown (void) {
}

Suite *make_alph_in_suite (void) {
  Suite *s = suite_create("alph-in");
  TCase *standard = tcase_create("standard");
  suite_add_tcase(s, standard);
  tcase_add_test(standard, test_read_alphabet_from_file);
  tcase_add_test(standard, test_read_rna_alphabet_from_file);
  tcase_add_test(standard, test_read_dna_alphabet_from_file);
  tcase_add_loop_test(standard, test_read_dna_alphabet_from_motif, 0, 3);
  tcase_add_checked_fixture(standard, setup, teardown);
  return s;
}
