/****************************************************************************
 * FILE: check-xlate-in.c
 * AUTHOR: James Johnson
 * CREATE DATE: 16 July 2014
 * PROJECT: MEME
 * DESCRIPTION: Test Alphabet related code.
 * COPYRIGHT: 2014, UQ
 ****************************************************************************/
#include "check-xlate-in.h"
#include "../xlate-in.c"

START_TEST(test_dna_2_protein) {
  XLATE_T* t;
  ALPH_T *d_alph, *p;
  t = xlate_dna2protein();
  d_alph = xlate_src_alph(t);
  p = xlate_dest_alph(t);
  ck_assert_int_eq(alph_index(p, 'F'), xlate_index(t, false, "TTT"));
  ck_assert_int_eq(alph_index(p, 'F'), xlate_index(t, false, "TTC"));
  ck_assert_int_eq(alph_index(p, 'F'), xlate_index(t, false, "TTY"));

  ck_assert_int_eq(alph_index(p, 'L'), xlate_index(t, false, "TTA"));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_index(t, false, "TTG"));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_index(t, false, "TTR"));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_index(t, false, "CTT"));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_index(t, false, "CTC"));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_index(t, false, "CTA"));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_index(t, false, "CTG"));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_index(t, false, "CTW"));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_index(t, false, "CTS"));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_index(t, false, "CTM"));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_index(t, false, "CTK"));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_index(t, false, "CTR"));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_index(t, false, "CTY"));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_index(t, false, "CTB"));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_index(t, false, "CTD"));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_index(t, false, "CTH"));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_index(t, false, "CTV"));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_index(t, false, "CTN"));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_index(t, false, "YTA"));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_index(t, false, "YTG"));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_index(t, false, "YTR"));

  ck_assert_int_eq(alph_index(p, 'I'), xlate_index(t, false, "ATT"));
  ck_assert_int_eq(alph_index(p, 'I'), xlate_index(t, false, "ATC"));
  ck_assert_int_eq(alph_index(p, 'I'), xlate_index(t, false, "ATA"));
  ck_assert_int_eq(alph_index(p, 'I'), xlate_index(t, false, "ATW"));
  ck_assert_int_eq(alph_index(p, 'I'), xlate_index(t, false, "ATM"));
  ck_assert_int_eq(alph_index(p, 'I'), xlate_index(t, false, "ATY"));
  ck_assert_int_eq(alph_index(p, 'I'), xlate_index(t, false, "ATH"));

  ck_assert_int_eq(alph_index(p, 'M'), xlate_index(t, false, "ATG"));

  ck_assert_int_eq(alph_index(p, 'V'), xlate_index(t, false, "GTT"));
  ck_assert_int_eq(alph_index(p, 'V'), xlate_index(t, false, "GTC"));
  ck_assert_int_eq(alph_index(p, 'V'), xlate_index(t, false, "GTA"));
  ck_assert_int_eq(alph_index(p, 'V'), xlate_index(t, false, "GTG"));
  ck_assert_int_eq(alph_index(p, 'V'), xlate_index(t, false, "GTW"));
  ck_assert_int_eq(alph_index(p, 'V'), xlate_index(t, false, "GTS"));
  ck_assert_int_eq(alph_index(p, 'V'), xlate_index(t, false, "GTM"));
  ck_assert_int_eq(alph_index(p, 'V'), xlate_index(t, false, "GTK"));
  ck_assert_int_eq(alph_index(p, 'V'), xlate_index(t, false, "GTR"));
  ck_assert_int_eq(alph_index(p, 'V'), xlate_index(t, false, "GTY"));
  ck_assert_int_eq(alph_index(p, 'V'), xlate_index(t, false, "GTB"));
  ck_assert_int_eq(alph_index(p, 'V'), xlate_index(t, false, "GTD"));
  ck_assert_int_eq(alph_index(p, 'V'), xlate_index(t, false, "GTH"));
  ck_assert_int_eq(alph_index(p, 'V'), xlate_index(t, false, "GTV"));
  ck_assert_int_eq(alph_index(p, 'V'), xlate_index(t, false, "GTN"));

  ck_assert_int_eq(alph_index(p, 'S'), xlate_index(t, false, "TCT"));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_index(t, false, "TCC"));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_index(t, false, "TCA"));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_index(t, false, "TCG"));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_index(t, false, "TCW"));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_index(t, false, "TCS"));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_index(t, false, "TCM"));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_index(t, false, "TCK"));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_index(t, false, "TCR"));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_index(t, false, "TCY"));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_index(t, false, "TCB"));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_index(t, false, "TCD"));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_index(t, false, "TCH"));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_index(t, false, "TCV"));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_index(t, false, "TCN"));

  ck_assert_int_eq(alph_index(p, 'P'), xlate_index(t, false, "CCT"));
  ck_assert_int_eq(alph_index(p, 'P'), xlate_index(t, false, "CCC"));
  ck_assert_int_eq(alph_index(p, 'P'), xlate_index(t, false, "CCA"));
  ck_assert_int_eq(alph_index(p, 'P'), xlate_index(t, false, "CCG"));
  ck_assert_int_eq(alph_index(p, 'P'), xlate_index(t, false, "CCW"));
  ck_assert_int_eq(alph_index(p, 'P'), xlate_index(t, false, "CCS"));
  ck_assert_int_eq(alph_index(p, 'P'), xlate_index(t, false, "CCM"));
  ck_assert_int_eq(alph_index(p, 'P'), xlate_index(t, false, "CCK"));
  ck_assert_int_eq(alph_index(p, 'P'), xlate_index(t, false, "CCR"));
  ck_assert_int_eq(alph_index(p, 'P'), xlate_index(t, false, "CCY"));
  ck_assert_int_eq(alph_index(p, 'P'), xlate_index(t, false, "CCB"));
  ck_assert_int_eq(alph_index(p, 'P'), xlate_index(t, false, "CCD"));
  ck_assert_int_eq(alph_index(p, 'P'), xlate_index(t, false, "CCH"));
  ck_assert_int_eq(alph_index(p, 'P'), xlate_index(t, false, "CCV"));
  ck_assert_int_eq(alph_index(p, 'P'), xlate_index(t, false, "CCN"));

  ck_assert_int_eq(alph_index(p, 'T'), xlate_index(t, false, "ACT"));
  ck_assert_int_eq(alph_index(p, 'T'), xlate_index(t, false, "ACC"));
  ck_assert_int_eq(alph_index(p, 'T'), xlate_index(t, false, "ACA"));
  ck_assert_int_eq(alph_index(p, 'T'), xlate_index(t, false, "ACG"));
  ck_assert_int_eq(alph_index(p, 'T'), xlate_index(t, false, "ACW"));
  ck_assert_int_eq(alph_index(p, 'T'), xlate_index(t, false, "ACS"));
  ck_assert_int_eq(alph_index(p, 'T'), xlate_index(t, false, "ACM"));
  ck_assert_int_eq(alph_index(p, 'T'), xlate_index(t, false, "ACK"));
  ck_assert_int_eq(alph_index(p, 'T'), xlate_index(t, false, "ACR"));
  ck_assert_int_eq(alph_index(p, 'T'), xlate_index(t, false, "ACY"));
  ck_assert_int_eq(alph_index(p, 'T'), xlate_index(t, false, "ACB"));
  ck_assert_int_eq(alph_index(p, 'T'), xlate_index(t, false, "ACD"));
  ck_assert_int_eq(alph_index(p, 'T'), xlate_index(t, false, "ACH"));
  ck_assert_int_eq(alph_index(p, 'T'), xlate_index(t, false, "ACV"));
  ck_assert_int_eq(alph_index(p, 'T'), xlate_index(t, false, "ACN"));

  ck_assert_int_eq(alph_index(p, 'A'), xlate_index(t, false, "GCT"));
  ck_assert_int_eq(alph_index(p, 'A'), xlate_index(t, false, "GCC"));
  ck_assert_int_eq(alph_index(p, 'A'), xlate_index(t, false, "GCA"));
  ck_assert_int_eq(alph_index(p, 'A'), xlate_index(t, false, "GCG"));
  ck_assert_int_eq(alph_index(p, 'A'), xlate_index(t, false, "GCW"));
  ck_assert_int_eq(alph_index(p, 'A'), xlate_index(t, false, "GCS"));
  ck_assert_int_eq(alph_index(p, 'A'), xlate_index(t, false, "GCM"));
  ck_assert_int_eq(alph_index(p, 'A'), xlate_index(t, false, "GCK"));
  ck_assert_int_eq(alph_index(p, 'A'), xlate_index(t, false, "GCR"));
  ck_assert_int_eq(alph_index(p, 'A'), xlate_index(t, false, "GCY"));
  ck_assert_int_eq(alph_index(p, 'A'), xlate_index(t, false, "GCB"));
  ck_assert_int_eq(alph_index(p, 'A'), xlate_index(t, false, "GCD"));
  ck_assert_int_eq(alph_index(p, 'A'), xlate_index(t, false, "GCH"));
  ck_assert_int_eq(alph_index(p, 'A'), xlate_index(t, false, "GCV"));
  ck_assert_int_eq(alph_index(p, 'A'), xlate_index(t, false, "GCN"));

  ck_assert_int_eq(alph_index(p, 'Y'), xlate_index(t, false, "TAT"));
  ck_assert_int_eq(alph_index(p, 'Y'), xlate_index(t, false, "TAC"));
  ck_assert_int_eq(alph_index(p, 'Y'), xlate_index(t, false, "TAY"));

  ck_assert_int_eq(alph_index(p, 'X'), xlate_index(t, false, "TAA")); // Stop (Ochre)
  ck_assert_int_eq(alph_index(p, 'X'), xlate_index(t, false, "TAG")); // Stop (Amber)

  ck_assert_int_eq(alph_index(p, 'H'), xlate_index(t, false, "CAT"));
  ck_assert_int_eq(alph_index(p, 'H'), xlate_index(t, false, "CAC"));
  ck_assert_int_eq(alph_index(p, 'H'), xlate_index(t, false, "CAY"));

  ck_assert_int_eq(alph_index(p, 'Q'), xlate_index(t, false, "CAA"));
  ck_assert_int_eq(alph_index(p, 'Q'), xlate_index(t, false, "CAG"));
  ck_assert_int_eq(alph_index(p, 'Q'), xlate_index(t, false, "CAR"));

  ck_assert_int_eq(alph_index(p, 'N'), xlate_index(t, false, "AAT"));
  ck_assert_int_eq(alph_index(p, 'N'), xlate_index(t, false, "AAC"));
  ck_assert_int_eq(alph_index(p, 'N'), xlate_index(t, false, "AAY"));

  ck_assert_int_eq(alph_index(p, 'K'), xlate_index(t, false, "AAA"));
  ck_assert_int_eq(alph_index(p, 'K'), xlate_index(t, false, "AAG"));
  ck_assert_int_eq(alph_index(p, 'K'), xlate_index(t, false, "AAR"));

  ck_assert_int_eq(alph_index(p, 'D'), xlate_index(t, false, "GAT"));
  ck_assert_int_eq(alph_index(p, 'D'), xlate_index(t, false, "GAC"));
  ck_assert_int_eq(alph_index(p, 'D'), xlate_index(t, false, "GAY"));

  ck_assert_int_eq(alph_index(p, 'E'), xlate_index(t, false, "GAA"));
  ck_assert_int_eq(alph_index(p, 'E'), xlate_index(t, false, "GAG"));
  ck_assert_int_eq(alph_index(p, 'E'), xlate_index(t, false, "GAR"));

  ck_assert_int_eq(alph_index(p, 'C'), xlate_index(t, false, "TGT"));
  ck_assert_int_eq(alph_index(p, 'C'), xlate_index(t, false, "TGC"));
  ck_assert_int_eq(alph_index(p, 'C'), xlate_index(t, false, "TGY"));

  ck_assert_int_eq(alph_index(p, 'X'), xlate_index(t, false, "TGA")); // Stop (Opal)

  ck_assert_int_eq(alph_index(p, 'W'), xlate_index(t, false, "TGG"));

  ck_assert_int_eq(alph_index(p, 'R'), xlate_index(t, false, "CGT"));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_index(t, false, "CGC"));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_index(t, false, "CGA"));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_index(t, false, "CGG"));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_index(t, false, "CGW"));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_index(t, false, "CGS"));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_index(t, false, "CGM"));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_index(t, false, "CGK"));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_index(t, false, "CGR"));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_index(t, false, "CGY"));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_index(t, false, "CGB"));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_index(t, false, "CGD"));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_index(t, false, "CGH"));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_index(t, false, "CGV"));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_index(t, false, "CGN"));

  ck_assert_int_eq(alph_index(p, 'S'), xlate_index(t, false, "AGT"));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_index(t, false, "AGC"));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_index(t, false, "AGY"));

  ck_assert_int_eq(alph_index(p, 'R'), xlate_index(t, false, "AGA"));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_index(t, false, "AGG"));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_index(t, false, "AGR"));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_index(t, false, "MGA"));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_index(t, false, "MGG"));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_index(t, false, "MGR"));

  ck_assert_int_eq(alph_index(p, 'G'), xlate_index(t, false, "GGT"));
  ck_assert_int_eq(alph_index(p, 'G'), xlate_index(t, false, "GGC"));
  ck_assert_int_eq(alph_index(p, 'G'), xlate_index(t, false, "GGA"));
  ck_assert_int_eq(alph_index(p, 'G'), xlate_index(t, false, "GGG"));
  ck_assert_int_eq(alph_index(p, 'G'), xlate_index(t, false, "GGW"));
  ck_assert_int_eq(alph_index(p, 'G'), xlate_index(t, false, "GGS"));
  ck_assert_int_eq(alph_index(p, 'G'), xlate_index(t, false, "GGM"));
  ck_assert_int_eq(alph_index(p, 'G'), xlate_index(t, false, "GGK"));
  ck_assert_int_eq(alph_index(p, 'G'), xlate_index(t, false, "GGR"));
  ck_assert_int_eq(alph_index(p, 'G'), xlate_index(t, false, "GGY"));
  ck_assert_int_eq(alph_index(p, 'G'), xlate_index(t, false, "GGB"));
  ck_assert_int_eq(alph_index(p, 'G'), xlate_index(t, false, "GGD"));
  ck_assert_int_eq(alph_index(p, 'G'), xlate_index(t, false, "GGH"));
  ck_assert_int_eq(alph_index(p, 'G'), xlate_index(t, false, "GGV"));
  ck_assert_int_eq(alph_index(p, 'G'), xlate_index(t, false, "GGN"));

  // ambiguity characters
  ck_assert_int_eq(alph_index(p, 'B'), xlate_index(t, false, "RAC"));
  ck_assert_int_eq(alph_index(p, 'B'), xlate_index(t, false, "RAT"));
  ck_assert_int_eq(alph_index(p, 'B'), xlate_index(t, false, "RAY"));

  ck_assert_int_eq(alph_index(p, 'Z'), xlate_index(t, false, "SAA"));
  ck_assert_int_eq(alph_index(p, 'Z'), xlate_index(t, false, "SAG"));
  ck_assert_int_eq(alph_index(p, 'Z'), xlate_index(t, false, "SAR"));

  ck_assert_int_eq(alph_index(p, 'J'), xlate_index(t, false, "WTA"));
  ck_assert_int_eq(alph_index(p, 'J'), xlate_index(t, false, "MTT"));
  ck_assert_int_eq(alph_index(p, 'J'), xlate_index(t, false, "MTC"));
  ck_assert_int_eq(alph_index(p, 'J'), xlate_index(t, false, "MTA"));
  ck_assert_int_eq(alph_index(p, 'J'), xlate_index(t, false, "MTW"));
  ck_assert_int_eq(alph_index(p, 'J'), xlate_index(t, false, "MTM"));
  ck_assert_int_eq(alph_index(p, 'J'), xlate_index(t, false, "MTY"));
  ck_assert_int_eq(alph_index(p, 'J'), xlate_index(t, false, "MTH"));
  ck_assert_int_eq(alph_index(p, 'J'), xlate_index(t, false, "HTA"));

  // check that unknown codons go to the wildcard
  ck_assert_int_eq(alph_index(p, 'X'), xlate_index(t, false, "AA?"));
  ck_assert_int_eq(alph_index(p, 'X'), xlate_index(t, false, "A?A"));
  ck_assert_int_eq(alph_index(p, 'X'), xlate_index(t, false, "?AA"));
  ck_assert_int_eq(alph_index(p, 'X'), xlate_index(t, false, "?A?"));
  ck_assert_int_eq(alph_index(p, 'X'), xlate_index(t, false, "A??"));
  ck_assert_int_eq(alph_index(p, 'X'), xlate_index(t, false, "??A"));
  ck_assert_int_eq(alph_index(p, 'X'), xlate_index(t, false, "???"));
  
  xlate_destroy(t);
}
END_TEST


static void setup (void) {
}

static void teardown (void) {
}

Suite *make_xlate_in_suite (void) {
  Suite *s;
  TCase *standard;
  s = suite_create("xlate-in");
  
  standard = tcase_create("standard");
  suite_add_tcase(s, standard);
  tcase_add_test(standard, test_dna_2_protein);
  tcase_add_checked_fixture(standard, setup, teardown);

  return s;
}


