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
  ck_assert_int_eq(alph_index(p, 'F'), xlate_transform(t, xlate_index(t, "TTT")));
  ck_assert_int_eq(alph_index(p, 'F'), xlate_transform(t, xlate_index(t, "TTC")));
  ck_assert_int_eq(alph_index(p, 'F'), xlate_transform(t, xlate_index(t, "TTY")));

  ck_assert_int_eq(alph_index(p, 'L'), xlate_transform(t, xlate_index(t, "TTA")));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_transform(t, xlate_index(t, "TTG")));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_transform(t, xlate_index(t, "TTR")));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_transform(t, xlate_index(t, "CTT")));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_transform(t, xlate_index(t, "CTC")));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_transform(t, xlate_index(t, "CTA")));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_transform(t, xlate_index(t, "CTG")));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_transform(t, xlate_index(t, "CTW")));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_transform(t, xlate_index(t, "CTS")));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_transform(t, xlate_index(t, "CTM")));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_transform(t, xlate_index(t, "CTK")));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_transform(t, xlate_index(t, "CTR")));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_transform(t, xlate_index(t, "CTY")));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_transform(t, xlate_index(t, "CTB")));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_transform(t, xlate_index(t, "CTD")));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_transform(t, xlate_index(t, "CTH")));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_transform(t, xlate_index(t, "CTV")));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_transform(t, xlate_index(t, "CTN")));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_transform(t, xlate_index(t, "YTA")));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_transform(t, xlate_index(t, "YTG")));
  ck_assert_int_eq(alph_index(p, 'L'), xlate_transform(t, xlate_index(t, "YTR")));

  ck_assert_int_eq(alph_index(p, 'I'), xlate_transform(t, xlate_index(t, "ATT")));
  ck_assert_int_eq(alph_index(p, 'I'), xlate_transform(t, xlate_index(t, "ATC")));
  ck_assert_int_eq(alph_index(p, 'I'), xlate_transform(t, xlate_index(t, "ATA")));
  ck_assert_int_eq(alph_index(p, 'I'), xlate_transform(t, xlate_index(t, "ATW")));
  ck_assert_int_eq(alph_index(p, 'I'), xlate_transform(t, xlate_index(t, "ATM")));
  ck_assert_int_eq(alph_index(p, 'I'), xlate_transform(t, xlate_index(t, "ATY")));
  ck_assert_int_eq(alph_index(p, 'I'), xlate_transform(t, xlate_index(t, "ATH")));

  ck_assert_int_eq(alph_index(p, 'M'), xlate_transform(t, xlate_index(t, "ATG")));

  ck_assert_int_eq(alph_index(p, 'V'), xlate_transform(t, xlate_index(t, "GTT")));
  ck_assert_int_eq(alph_index(p, 'V'), xlate_transform(t, xlate_index(t, "GTC")));
  ck_assert_int_eq(alph_index(p, 'V'), xlate_transform(t, xlate_index(t, "GTA")));
  ck_assert_int_eq(alph_index(p, 'V'), xlate_transform(t, xlate_index(t, "GTG")));
  ck_assert_int_eq(alph_index(p, 'V'), xlate_transform(t, xlate_index(t, "GTW")));
  ck_assert_int_eq(alph_index(p, 'V'), xlate_transform(t, xlate_index(t, "GTS")));
  ck_assert_int_eq(alph_index(p, 'V'), xlate_transform(t, xlate_index(t, "GTM")));
  ck_assert_int_eq(alph_index(p, 'V'), xlate_transform(t, xlate_index(t, "GTK")));
  ck_assert_int_eq(alph_index(p, 'V'), xlate_transform(t, xlate_index(t, "GTR")));
  ck_assert_int_eq(alph_index(p, 'V'), xlate_transform(t, xlate_index(t, "GTY")));
  ck_assert_int_eq(alph_index(p, 'V'), xlate_transform(t, xlate_index(t, "GTB")));
  ck_assert_int_eq(alph_index(p, 'V'), xlate_transform(t, xlate_index(t, "GTD")));
  ck_assert_int_eq(alph_index(p, 'V'), xlate_transform(t, xlate_index(t, "GTH")));
  ck_assert_int_eq(alph_index(p, 'V'), xlate_transform(t, xlate_index(t, "GTV")));
  ck_assert_int_eq(alph_index(p, 'V'), xlate_transform(t, xlate_index(t, "GTN")));

  ck_assert_int_eq(alph_index(p, 'S'), xlate_transform(t, xlate_index(t, "TCT")));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_transform(t, xlate_index(t, "TCC")));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_transform(t, xlate_index(t, "TCA")));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_transform(t, xlate_index(t, "TCG")));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_transform(t, xlate_index(t, "TCW")));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_transform(t, xlate_index(t, "TCS")));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_transform(t, xlate_index(t, "TCM")));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_transform(t, xlate_index(t, "TCK")));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_transform(t, xlate_index(t, "TCR")));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_transform(t, xlate_index(t, "TCY")));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_transform(t, xlate_index(t, "TCB")));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_transform(t, xlate_index(t, "TCD")));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_transform(t, xlate_index(t, "TCH")));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_transform(t, xlate_index(t, "TCV")));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_transform(t, xlate_index(t, "TCN")));

  ck_assert_int_eq(alph_index(p, 'P'), xlate_transform(t, xlate_index(t, "CCT")));
  ck_assert_int_eq(alph_index(p, 'P'), xlate_transform(t, xlate_index(t, "CCC")));
  ck_assert_int_eq(alph_index(p, 'P'), xlate_transform(t, xlate_index(t, "CCA")));
  ck_assert_int_eq(alph_index(p, 'P'), xlate_transform(t, xlate_index(t, "CCG")));
  ck_assert_int_eq(alph_index(p, 'P'), xlate_transform(t, xlate_index(t, "CCW")));
  ck_assert_int_eq(alph_index(p, 'P'), xlate_transform(t, xlate_index(t, "CCS")));
  ck_assert_int_eq(alph_index(p, 'P'), xlate_transform(t, xlate_index(t, "CCM")));
  ck_assert_int_eq(alph_index(p, 'P'), xlate_transform(t, xlate_index(t, "CCK")));
  ck_assert_int_eq(alph_index(p, 'P'), xlate_transform(t, xlate_index(t, "CCR")));
  ck_assert_int_eq(alph_index(p, 'P'), xlate_transform(t, xlate_index(t, "CCY")));
  ck_assert_int_eq(alph_index(p, 'P'), xlate_transform(t, xlate_index(t, "CCB")));
  ck_assert_int_eq(alph_index(p, 'P'), xlate_transform(t, xlate_index(t, "CCD")));
  ck_assert_int_eq(alph_index(p, 'P'), xlate_transform(t, xlate_index(t, "CCH")));
  ck_assert_int_eq(alph_index(p, 'P'), xlate_transform(t, xlate_index(t, "CCV")));
  ck_assert_int_eq(alph_index(p, 'P'), xlate_transform(t, xlate_index(t, "CCN")));

  ck_assert_int_eq(alph_index(p, 'T'), xlate_transform(t, xlate_index(t, "ACT")));
  ck_assert_int_eq(alph_index(p, 'T'), xlate_transform(t, xlate_index(t, "ACC")));
  ck_assert_int_eq(alph_index(p, 'T'), xlate_transform(t, xlate_index(t, "ACA")));
  ck_assert_int_eq(alph_index(p, 'T'), xlate_transform(t, xlate_index(t, "ACG")));
  ck_assert_int_eq(alph_index(p, 'T'), xlate_transform(t, xlate_index(t, "ACW")));
  ck_assert_int_eq(alph_index(p, 'T'), xlate_transform(t, xlate_index(t, "ACS")));
  ck_assert_int_eq(alph_index(p, 'T'), xlate_transform(t, xlate_index(t, "ACM")));
  ck_assert_int_eq(alph_index(p, 'T'), xlate_transform(t, xlate_index(t, "ACK")));
  ck_assert_int_eq(alph_index(p, 'T'), xlate_transform(t, xlate_index(t, "ACR")));
  ck_assert_int_eq(alph_index(p, 'T'), xlate_transform(t, xlate_index(t, "ACY")));
  ck_assert_int_eq(alph_index(p, 'T'), xlate_transform(t, xlate_index(t, "ACB")));
  ck_assert_int_eq(alph_index(p, 'T'), xlate_transform(t, xlate_index(t, "ACD")));
  ck_assert_int_eq(alph_index(p, 'T'), xlate_transform(t, xlate_index(t, "ACH")));
  ck_assert_int_eq(alph_index(p, 'T'), xlate_transform(t, xlate_index(t, "ACV")));
  ck_assert_int_eq(alph_index(p, 'T'), xlate_transform(t, xlate_index(t, "ACN")));

  ck_assert_int_eq(alph_index(p, 'A'), xlate_transform(t, xlate_index(t, "GCT")));
  ck_assert_int_eq(alph_index(p, 'A'), xlate_transform(t, xlate_index(t, "GCC")));
  ck_assert_int_eq(alph_index(p, 'A'), xlate_transform(t, xlate_index(t, "GCA")));
  ck_assert_int_eq(alph_index(p, 'A'), xlate_transform(t, xlate_index(t, "GCG")));
  ck_assert_int_eq(alph_index(p, 'A'), xlate_transform(t, xlate_index(t, "GCW")));
  ck_assert_int_eq(alph_index(p, 'A'), xlate_transform(t, xlate_index(t, "GCS")));
  ck_assert_int_eq(alph_index(p, 'A'), xlate_transform(t, xlate_index(t, "GCM")));
  ck_assert_int_eq(alph_index(p, 'A'), xlate_transform(t, xlate_index(t, "GCK")));
  ck_assert_int_eq(alph_index(p, 'A'), xlate_transform(t, xlate_index(t, "GCR")));
  ck_assert_int_eq(alph_index(p, 'A'), xlate_transform(t, xlate_index(t, "GCY")));
  ck_assert_int_eq(alph_index(p, 'A'), xlate_transform(t, xlate_index(t, "GCB")));
  ck_assert_int_eq(alph_index(p, 'A'), xlate_transform(t, xlate_index(t, "GCD")));
  ck_assert_int_eq(alph_index(p, 'A'), xlate_transform(t, xlate_index(t, "GCH")));
  ck_assert_int_eq(alph_index(p, 'A'), xlate_transform(t, xlate_index(t, "GCV")));
  ck_assert_int_eq(alph_index(p, 'A'), xlate_transform(t, xlate_index(t, "GCN")));

  ck_assert_int_eq(alph_index(p, 'Y'), xlate_transform(t, xlate_index(t, "TAT")));
  ck_assert_int_eq(alph_index(p, 'Y'), xlate_transform(t, xlate_index(t, "TAC")));
  ck_assert_int_eq(alph_index(p, 'Y'), xlate_transform(t, xlate_index(t, "TAY")));

  ck_assert_int_eq(alph_index(p, 'X'), xlate_transform(t, xlate_index(t, "TAA"))); // Stop (Ochre)
  ck_assert_int_eq(alph_index(p, 'X'), xlate_transform(t, xlate_index(t, "TAG"))); // Stop (Amber)

  ck_assert_int_eq(alph_index(p, 'H'), xlate_transform(t, xlate_index(t, "CAT")));
  ck_assert_int_eq(alph_index(p, 'H'), xlate_transform(t, xlate_index(t, "CAC")));
  ck_assert_int_eq(alph_index(p, 'H'), xlate_transform(t, xlate_index(t, "CAY")));

  ck_assert_int_eq(alph_index(p, 'Q'), xlate_transform(t, xlate_index(t, "CAA")));
  ck_assert_int_eq(alph_index(p, 'Q'), xlate_transform(t, xlate_index(t, "CAG")));
  ck_assert_int_eq(alph_index(p, 'Q'), xlate_transform(t, xlate_index(t, "CAR")));

  ck_assert_int_eq(alph_index(p, 'N'), xlate_transform(t, xlate_index(t, "AAT")));
  ck_assert_int_eq(alph_index(p, 'N'), xlate_transform(t, xlate_index(t, "AAC")));
  ck_assert_int_eq(alph_index(p, 'N'), xlate_transform(t, xlate_index(t, "AAY")));

  ck_assert_int_eq(alph_index(p, 'K'), xlate_transform(t, xlate_index(t, "AAA")));
  ck_assert_int_eq(alph_index(p, 'K'), xlate_transform(t, xlate_index(t, "AAG")));
  ck_assert_int_eq(alph_index(p, 'K'), xlate_transform(t, xlate_index(t, "AAR")));

  ck_assert_int_eq(alph_index(p, 'D'), xlate_transform(t, xlate_index(t, "GAT")));
  ck_assert_int_eq(alph_index(p, 'D'), xlate_transform(t, xlate_index(t, "GAC")));
  ck_assert_int_eq(alph_index(p, 'D'), xlate_transform(t, xlate_index(t, "GAY")));

  ck_assert_int_eq(alph_index(p, 'E'), xlate_transform(t, xlate_index(t, "GAA")));
  ck_assert_int_eq(alph_index(p, 'E'), xlate_transform(t, xlate_index(t, "GAG")));
  ck_assert_int_eq(alph_index(p, 'E'), xlate_transform(t, xlate_index(t, "GAR")));

  ck_assert_int_eq(alph_index(p, 'C'), xlate_transform(t, xlate_index(t, "TGT")));
  ck_assert_int_eq(alph_index(p, 'C'), xlate_transform(t, xlate_index(t, "TGC")));
  ck_assert_int_eq(alph_index(p, 'C'), xlate_transform(t, xlate_index(t, "TGY")));

  ck_assert_int_eq(alph_index(p, 'X'), xlate_transform(t, xlate_index(t, "TGA"))); // Stop (Opal)

  ck_assert_int_eq(alph_index(p, 'W'), xlate_transform(t, xlate_index(t, "TGG")));

  ck_assert_int_eq(alph_index(p, 'R'), xlate_transform(t, xlate_index(t, "CGT")));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_transform(t, xlate_index(t, "CGC")));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_transform(t, xlate_index(t, "CGA")));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_transform(t, xlate_index(t, "CGG")));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_transform(t, xlate_index(t, "CGW")));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_transform(t, xlate_index(t, "CGS")));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_transform(t, xlate_index(t, "CGM")));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_transform(t, xlate_index(t, "CGK")));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_transform(t, xlate_index(t, "CGR")));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_transform(t, xlate_index(t, "CGY")));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_transform(t, xlate_index(t, "CGB")));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_transform(t, xlate_index(t, "CGD")));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_transform(t, xlate_index(t, "CGH")));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_transform(t, xlate_index(t, "CGV")));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_transform(t, xlate_index(t, "CGN")));

  ck_assert_int_eq(alph_index(p, 'S'), xlate_transform(t, xlate_index(t, "AGT")));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_transform(t, xlate_index(t, "AGC")));
  ck_assert_int_eq(alph_index(p, 'S'), xlate_transform(t, xlate_index(t, "AGY")));

  ck_assert_int_eq(alph_index(p, 'R'), xlate_transform(t, xlate_index(t, "AGA")));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_transform(t, xlate_index(t, "AGG")));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_transform(t, xlate_index(t, "AGR")));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_transform(t, xlate_index(t, "MGA")));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_transform(t, xlate_index(t, "MGG")));
  ck_assert_int_eq(alph_index(p, 'R'), xlate_transform(t, xlate_index(t, "MGR")));

  ck_assert_int_eq(alph_index(p, 'G'), xlate_transform(t, xlate_index(t, "GGT")));
  ck_assert_int_eq(alph_index(p, 'G'), xlate_transform(t, xlate_index(t, "GGC")));
  ck_assert_int_eq(alph_index(p, 'G'), xlate_transform(t, xlate_index(t, "GGA")));
  ck_assert_int_eq(alph_index(p, 'G'), xlate_transform(t, xlate_index(t, "GGG")));
  ck_assert_int_eq(alph_index(p, 'G'), xlate_transform(t, xlate_index(t, "GGW")));
  ck_assert_int_eq(alph_index(p, 'G'), xlate_transform(t, xlate_index(t, "GGS")));
  ck_assert_int_eq(alph_index(p, 'G'), xlate_transform(t, xlate_index(t, "GGM")));
  ck_assert_int_eq(alph_index(p, 'G'), xlate_transform(t, xlate_index(t, "GGK")));
  ck_assert_int_eq(alph_index(p, 'G'), xlate_transform(t, xlate_index(t, "GGR")));
  ck_assert_int_eq(alph_index(p, 'G'), xlate_transform(t, xlate_index(t, "GGY")));
  ck_assert_int_eq(alph_index(p, 'G'), xlate_transform(t, xlate_index(t, "GGB")));
  ck_assert_int_eq(alph_index(p, 'G'), xlate_transform(t, xlate_index(t, "GGD")));
  ck_assert_int_eq(alph_index(p, 'G'), xlate_transform(t, xlate_index(t, "GGH")));
  ck_assert_int_eq(alph_index(p, 'G'), xlate_transform(t, xlate_index(t, "GGV")));
  ck_assert_int_eq(alph_index(p, 'G'), xlate_transform(t, xlate_index(t, "GGN")));

  // ambiguity characters
  ck_assert_int_eq(alph_index(p, 'B'), xlate_transform(t, xlate_index(t, "RAC")));
  ck_assert_int_eq(alph_index(p, 'B'), xlate_transform(t, xlate_index(t, "RAT")));
  ck_assert_int_eq(alph_index(p, 'B'), xlate_transform(t, xlate_index(t, "RAY")));

  ck_assert_int_eq(alph_index(p, 'Z'), xlate_transform(t, xlate_index(t, "SAA")));
  ck_assert_int_eq(alph_index(p, 'Z'), xlate_transform(t, xlate_index(t, "SAG")));
  ck_assert_int_eq(alph_index(p, 'Z'), xlate_transform(t, xlate_index(t, "SAR")));

  ck_assert_int_eq(alph_index(p, 'J'), xlate_transform(t, xlate_index(t, "WTA")));
  ck_assert_int_eq(alph_index(p, 'J'), xlate_transform(t, xlate_index(t, "MTT")));
  ck_assert_int_eq(alph_index(p, 'J'), xlate_transform(t, xlate_index(t, "MTC")));
  ck_assert_int_eq(alph_index(p, 'J'), xlate_transform(t, xlate_index(t, "MTA")));
  ck_assert_int_eq(alph_index(p, 'J'), xlate_transform(t, xlate_index(t, "MTW")));
  ck_assert_int_eq(alph_index(p, 'J'), xlate_transform(t, xlate_index(t, "MTM")));
  ck_assert_int_eq(alph_index(p, 'J'), xlate_transform(t, xlate_index(t, "MTY")));
  ck_assert_int_eq(alph_index(p, 'J'), xlate_transform(t, xlate_index(t, "MTH")));
  ck_assert_int_eq(alph_index(p, 'J'), xlate_transform(t, xlate_index(t, "HTA")));

  // check that unknown codons go to the wildcard
  ck_assert_int_eq(alph_index(p, 'X'), xlate_transform(t, xlate_index(t, "AA?")));
  ck_assert_int_eq(alph_index(p, 'X'), xlate_transform(t, xlate_index(t, "A?A")));
  ck_assert_int_eq(alph_index(p, 'X'), xlate_transform(t, xlate_index(t, "?AA")));
  ck_assert_int_eq(alph_index(p, 'X'), xlate_transform(t, xlate_index(t, "?A?")));
  ck_assert_int_eq(alph_index(p, 'X'), xlate_transform(t, xlate_index(t, "A??")));
  ck_assert_int_eq(alph_index(p, 'X'), xlate_transform(t, xlate_index(t, "??A")));
  ck_assert_int_eq(alph_index(p, 'X'), xlate_transform(t, xlate_index(t, "???")));
  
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


