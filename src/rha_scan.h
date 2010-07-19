/**********************************************************************
 * FILE: rha_scan.h
 * AUTHOR: Fabian Buske 
 * PROJECT: MEME / GOMO
 * COPYRIGHT: 2007-2010, UQ
 * VERSION: $Revision: 1.0$
 * DESCRIPTION: Routines to perform rna average hybridization scans
 *
 **********************************************************************/

#ifndef RHA_SCAN_H_
#define RHA_SCAN_H_

#include <assert.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <float.h>
#include <math.h>
#include "meme-io.h"
#include "string-list.h"
#include "macros.h"
#include "matrix.h"
#include "array.h"
#include "seq.h"
#include "alphabet.h"
#include "cisml.h"

extern char* query_name; // Use this query name in the output.

extern VERBOSE_T verbosity;

#define AVG_ODDS   0
#define MAX_ODDS   1
#define AVG_ENERGY 2
#define MAX_ENERGY 3
#define SUM_ENERGY 4
#define MAX_PAIRS  5 // for debug purpose
#define AVG_PAIRS  6 // for debug purpose
#define SUM_SEEDS  7 // for debug purpose
#define AVG_SEEDS  8 // for debug purpose

#define min(a,b)      (a<b)?a:b
#define max(a,b)      (a>b)?a:b


/**********************************************************************
  rha_scan()
 **********************************************************************/
// reverse a sequence
void sequence_reverse(char* sequence);

// convert a char to an int
char int2char(int base);

// convert an int to a char
int char2int_base(char base);

// convert sequence to a integer sequence
void make_int_sequence(SEQ_T* sequence);

// scan a target with a query
void rha_scan_without_antiseed(
  SEQ_T* target,				// the target sequence to scan (IN)  
  SEQ_T* query,					// the query sequence to scan with (IN)  
  int scoring,                  // AVG_ODDS, MAX_ODDS, AVG_SCORE, MAX_SCORE, etc (IN)
  int k,						// size of requires perfect match
  int seed_start,				// start of a seed
  int seed_end,					// end of the seed
  int last,						// use only the last <n> positions,
								// specify 0 to use all positions (IN)
  double error_rate,	        // the error rate (IN)
  int xdrop,			        // the xdrop (IN)
  BOOLEAN_T use_wobble,			// whether to permit GU base pairing in the seed
  SCANNED_SEQUENCE_T* scanned_seq // the scanned sequence results (OUT)
); 

// scan a target with a query and the antiseed and report the log ratio
void rha_scan_with_antiseed(
   SEQ_T* target,				// the target sequence to scan (IN)  
   SEQ_T* query,				// the query sequence to scan with (IN)  
   SEQ_T* antiseed,				// the antiseed sequence (IN)
   int scoring,                 // AVG_ODDS, MAX_ODDS, AVG_SCORE, MAX_SCORE, etc (IN)
   int k,						// size of requires perfect match
   int seed_start,				// start of a seed
   int seed_end,				// end of the seed
   int last,					// use only the last <n> positions,
   // specify 0 to use all positions (IN)
   double error_rate,	        // the error rate (IN)
   int xdrop,			        // the xdrop (IN)
   double antiseed_pseudo,		// antiseed-pseudocount (IN)
   BOOLEAN_T use_wobble,			// whether to permit GU base pairing in the seed
   SCANNED_SEQUENCE_T* scanned_seq // the scanned sequence results (OUT)
); 

#endif /* RHA_SCAN_H_ */
