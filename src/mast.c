/************************************************************************
*                                                                       *
*       MAST                                                            *
*       Author: Timothy L. Bailey                                       *
*                                                                       *
*       Copyright                                                       *
*       (1994 - 2001) The Regents of the University of California.      *
*       All Rights Reserved.                                            *
*                                                                       *
*       Permission to use, copy, modify, and distribute any part of     *
*       this software for educational, research and non-profit purposes,*
*       without fee, and without a written agreement is hereby granted, *
*       provided that the above copyright notice, this paragraph and    *
*       the following three paragraphs appear in all copies.            *
*                                                                       *
*       Those desiring to incorporate this software into commercial     *
*       products or use for commercial purposes should contact the      *
*       Technology Transfer Office, University of California, San Diego,*
*       9500 Gilman Drive, La Jolla, California, 92093-0910,            *
*       Ph: (619) 534 5815.                                             *
*                                                                       *
*       IN NO EVENT SHALL THE UNIVERSITY OF CALIFORNIA BE LIABLE TO     *
*       ANY PARTY FOR DIRECT, INDIRECT, SPECIAL, INCIDENTAL, OR         *
*       CONSEQUENTIAL DAMAGES, INCLUDING LOST PROFITS, ARISING OUT OF   *
*       THE USE OF THIS SOFTWARE, EVEN IF THE UNIVERSITY OF CALIFORNIA  *
*       HAS BEEN ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.             *
*                                                                       *
*       THE SOFTWARE PROVIDED HEREUNDER IS ON AN "AS IS" BASIS, AND THE *
*       UNIVERSITY OF CALIFORNIA HAS NO OBLIGATIONS TO PROVIDE          *
*       MAINTENANCE, SUPPORT, UPDATES, ENHANCEMENTS, OR MODIFICATIONS.  *
*       THE UNIVERSITY OF CALIFORNIA MAKES NO REPRESENTATIONS AND       *
*       EXTENDS NO WARRANTIES OF ANY KIND, EITHER EXPRESSED OR IMPLIED, *
*       INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF        *
*       MERCHANTABILITY OR FITNESS FOR A PARTICULAR PURPOSE, OR THAT    *
*       THE USE OF THE MATERIAL WILL NOT INFRINGE ANY PATENT,           *
*       TRADEMARK OR OTHER RIGHTS.                                      *
************************************************************************/

/**********************************************************************/
/*
  mast <memefile> <database> [optional arguments...]
        See <install-path>/bin/mast for documentation.
*/
/**********************************************************************/

#include <assert.h>
#include <errno.h>
#include <stdarg.h>
#include <string.h>
#include <time.h>
// for floating point exceptions
//#include <fenv.h>

#define DEFINE_GLOBALS
#include "mast.h"

#include "array.h"
#include "array-list.h"
#include "buffer.h"
#include "dir.h"
#include "io.h"
#include "motif-in.h"
#include "alphabet.h"
#include "diagram.h"
#include "projrel.h"
#include "read_sequence.h"
#include "utils.h"
#include "xml-out.h"
#include "xml-util.h"

 // error flag 
bool errored = false;
 // printing 
VERBOSE_T verbosity = QUIET_VERBOSE;

const char *program_name = "mast"; // the program name 
static char *default_out_dir = "mast_out"; // default name of output 
static const char *XML_FILENAME = "mast.xml";
static const char *HTML_STYLESHEET = "mast-to-html.xsl";
static const char *HTML_FILENAME = "mast.html";
static const char *TXT_FILENAME = "mast.txt";
static const char *MAST2TXT_FILENAME = "mast2txt";
    
 // MAST DTD 
 // {{{
char* MAST_DTD = 
"<!DOCTYPE mast[\n"
"<!ELEMENT mast (model, alphabet, motifs, sequences, runtime)>\n"
"<!ATTLIST mast version CDATA #REQUIRED release CDATA #REQUIRED>\n"
"<!ELEMENT model (command_line, max_correlation, remove_correlated, strand_handling, translate_dna, max_seq_evalue,\n"
"    adj_hit_pvalue, max_hit_pvalue, max_weak_pvalue, host, when)>\n"
"<!ELEMENT command_line (#PCDATA)>\n"
"<!ELEMENT max_correlation (#PCDATA)>\n"
"<!ELEMENT remove_correlated EMPTY>\n"
"<!ATTLIST remove_correlated value (y|n) #REQUIRED>\n"
"<!ELEMENT strand_handling EMPTY>\n"
"<!ATTLIST strand_handling value (combine|separate|norc|protein) #REQUIRED>\n"
"<!ELEMENT translate_dna EMPTY>\n"
"<!ATTLIST translate_dna value (y|n) #REQUIRED>\n"
"<!ELEMENT max_seq_evalue (#PCDATA)>\n"
"<!ELEMENT adj_hit_pvalue EMPTY>\n"
"<!ATTLIST adj_hit_pvalue value (y|n) #REQUIRED>\n"
"<!ELEMENT max_hit_pvalue (#PCDATA)>\n"
"<!ELEMENT max_weak_pvalue (#PCDATA)>\n"
"<!ELEMENT host (#PCDATA)>\n"
"<!ELEMENT when (#PCDATA)>\n"
"<!ELEMENT alphabet (letter*)>\n"
"<!ATTLIST alphabet type (amino-acid|nucleotide) #REQUIRED bg_source (preset|file|sequence_composition) #REQUIRED bg_file CDATA #IMPLIED>\n"
"<!ELEMENT letter EMPTY>\n"
"<!ATTLIST letter symbol CDATA #REQUIRED ambig (y|n) \"n\" bg_value CDATA #IMPLIED>\n"
"<!ELEMENT motifs (motif*,correlation*,nos*)>\n"
"<!ATTLIST motifs source CDATA #REQUIRED name CDATA #REQUIRED last_mod_date CDATA #REQUIRED>\n"
"<!ELEMENT motif EMPTY>\n"
"<!-- num is simply the loading order of the motif, it's superfluous but makes things easier for XSLT -->\n"
"<!ATTLIST motif id ID #REQUIRED num CDATA #REQUIRED name CDATA #REQUIRED width CDATA #REQUIRED\n"
"   best_f CDATA #REQUIRED best_r CDATA #IMPLIED bad (y|n) \"n\">\n"
"<!-- for n > 1 motifs there should be (n * (n - 1)) / 2 correlations, obviously there are none for only 1 motif -->\n"
"<!ELEMENT correlation EMPTY>\n"
"<!ATTLIST correlation motif_a IDREF #REQUIRED motif_b IDREF #REQUIRED value CDATA #REQUIRED>\n"
"<!-- nos: Nominal Order and Spacing diagram, a rarely used feature where mast can adjust pvalues for an expected motif spacing -->\n"
"<!ELEMENT nos (expect*)>\n"
"<!-- length is in the same unit as the motifs, which is not always the same unit as the sequence -->\n"
"<!ATTLIST nos length CDATA #REQUIRED>\n"
"<!-- the expect tags are expected to be ordered by pos ascending -->\n"
"<!ELEMENT expect EMPTY>\n"
"<!ATTLIST expect pos CDATA #REQUIRED gap CDATA #REQUIRED motif IDREF #REQUIRED>\n"
"<!ELEMENT sequences (database*, sequence*)>\n"
"<!-- the database tags are expected to be ordered in file specification order -->\n"
"<!ELEMENT database EMPTY>\n"
"<!ATTLIST database id ID #REQUIRED num CDATA #REQUIRED source CDATA #REQUIRED name CDATA #REQUIRED last_mod_date CDATA #REQUIRED \n"
"    seq_count CDATA #REQUIRED residue_count CDATA #REQUIRED type (amino-acid|nucleotide) #REQUIRED link CDATA #IMPLIED>\n"
"<!-- the sequence tags are expected to be ordered by best combined p-value (of contained score tags) ascending -->\n"
"<!ELEMENT sequence (score*,seg*)>\n"
"<!ATTLIST sequence id ID #REQUIRED db IDREF #REQUIRED num CDATA #REQUIRED name CDATA #REQUIRED comment CDATA \"\" length CDATA #REQUIRED>\n"
"<!ELEMENT score EMPTY>\n"
"<!-- frame is the starting offset for translation of dna sequences which gives the lowest pvalues for the provided protein motifs -->\n"
"<!ATTLIST score strand (both|forward|reverse) #REQUIRED frame (a|b|c) #IMPLIED combined_pvalue CDATA #REQUIRED evalue CDATA #REQUIRED>\n"
"<!-- within each sequence the seg tags are expected to be ordered by start ascending -->\n"
"<!ELEMENT seg (data,hit*)>\n"
"<!ATTLIST seg start CDATA #REQUIRED>\n"
"<!ELEMENT data (#PCDATA)>\n"
"<!-- within each seg the hit tags are expected to be ordered by pos ascending and then forward strand first -->\n"
"<!ELEMENT hit EMPTY>\n"
"<!-- gap, while superfluous, makes creating motif diagrams for the text version much easier when using XSLT -->\n"
"<!ATTLIST hit pos CDATA #REQUIRED gap CDATA #REQUIRED motif IDREF #REQUIRED pvalue CDATA #REQUIRED strand (forward|reverse) \"forward\" \n"
"    match CDATA #REQUIRED translation CDATA #IMPLIED>\n"
"<!ELEMENT runtime EMPTY>\n"
"<!ATTLIST runtime cycles CDATA #REQUIRED seconds CDATA #REQUIRED>\n"
"]>\n";
 // }}}

/* these two macros are used to convert a preprocessor define into a string
 * you would logicaly think that it would work with just the one macro but
 * for some odd reason it doesn't */
#define STRINGIZE2(s) #s
#define STRINGIZE(s) STRINGIZE2(s)

#ifndef EXP
#define EXP 0
#else
#define EXP 1
#endif

 // default e-thresh 
#define EXPECT 10

 // maximum pairwise motif correlation 
#define MAXCORR 0.6

 // number of different integral score values 
#define MAST_RANGE 100

 // the smallest size of a segment in the output 
#define SEG_CHUNK 75
#define SEG_FORMAT "%." STRINGIZE(SEG_CHUNK) "s\n"

/*
  Data Definitions (structs)
*/

typedef struct database_t DATABASE_T;
typedef struct strand_t STRAND_T;
typedef struct sseq_t SSEQ_T;

 // {{{
struct database_t {
  int index; // loading number of the database 
  char *source; // the source of the database "-" for stdin otherwise the file name 
  char *name; // the display name of the database 
  time_t last_mod; // the unix time the database was last modified 
  ALPH_T *alph; // the alphabet of the database
  int sequence_count; // the count of sequences in this database 
  long residue_count; // the count of residues in this database 
  char *link; // the link to search for further information on sequences 
  FILE *file; // the file to read from, may be stdin 
  FILE *save; // an temporary file to save sequences read from stdin 
};

 // sortable sequence score record 
struct strand_t {
  SSEQ_T *sequence; // details of the sequence 
  double Pvalue; // p-value of product of p-values 
  int strand; // -1 neg. strand, 0 both/protein, +1 pos. strand 
  double *best_scores; // the best score for each motif 
  int *best_location; // the location of the best scores for each motif 
};

struct sseq_t {
  int db_index; // identifies the database 
  int index; // loading number of the sequence 
  long  fp; // file pointer to beginning of sequence rec. 
  long length; // length of sequence 
  ARRAY_T *comp; // actual sequence composition or NULL if  
  bool pv_allocated; // was the pv variable allocated for this sequence 
  double **pv; // pvalue distribution for each motif 
  STRAND_T *pos_strand; // forward strand 
  STRAND_T *neg_strand; // reverse strand 
};
 // }}}

/************************************************************************/
/*
        error

        Prints an error message to stderr and sets a flag to exit on the next
        call to exit_on_error
*/
/************************************************************************/
static void error(char* format, ...) {
  va_list  argp;

  fprintf(stderr, "FATAL: ");
  va_start(argp, format);
  vfprintf(stderr, format, argp);
  va_end(argp);
  fprintf(stderr, "\n");
  fflush(stderr);
  errored = true;
}

/************************************************************************/
/*
        exit_on_error

        Checks if the function error has been called and quits if it has
*/
/************************************************************************/
static void exit_on_error() {
  if (errored) {
#ifdef DEBUG
    abort();
#else
    exit(1);
#endif
  }
}

/**********************************************************************/
/*
        calc_p_value

        Calculate the p-value of the product of the individual motif 
        p-values < observed

        Returns the combined p-value.
*/
/**********************************************************************/
static double calc_p_value(
  int sample_index, // index of sample 
  long length, // length of the sequence 
  STYPE stype, // handling of DNA strands 
  int nmotifs, // number of motifs 
  LO *los[], // array of pointers to log-odds matrices 
  double *best_score, // array of best score for each motif 
  int *best_loc, // position of best match for each motif 
  double range, // number of different score values 
  double **pv, // p-value tables for each motif 
  bool sonly, // calculate p-value of observed spacings only 
  bool lump, // combine spacings into one p-value 
  int norder // number of motifs in diag 
)
{
  int i;
  double pvalue;
  int nspaces; // number of motif pairs spacings given for 
  double k_scores; // product of motif score p-values 
  double k_spacing; // product of spacing p-values 
  int smotifs; // number of motifs that got scored 

  // calculate the product of the motif score p-values 
  k_scores = 1.0;
  for (i=smotifs=0; i<nmotifs; i++) {
    int ws = los[i]->ws; // width of motif in sequence 
    int x = best_score[i]; // observed EV (extreme value) 
    long n = length - ws + 1; // number of samples in EV 
    double p; // p-value of EV 
    if (best_score[i] == LITTLE) continue; // motif wasn't scored 
    if (stype == Combine) n*=2; // combining both DNA strands 
    EV(pv[i][x], n, p); // compute sequence p-value of x 
    k_scores *= p; // product of p-values 
    smotifs++; // number of motifs scored 
  }

  // multiply by p-values of motif spacings if provided (norder > 1) 
  k_spacing = 1.0;
  nspaces = 0; // number of spaces p-valued 
  for (i=1; i<norder; i++) { // space to previous motif 
    if (space[i] >= 0) { // don't ignore this space 
      double p; // to hold p-value of obs. spacing 
      int err; // error in pos ith and i-1th motifs 
      int mi = order[i]; // current motif 
      int mim1 = order[i-1]; // previous motif  
      long npos; // number of positions for motif 
      int ws_avg; // average width of adjacent motifs 
      long mind; // minimum spacing that fits seq 
      long maxd; // maximum spacing that fits seq 

      // get absolute error: diffence between observed and nominal spacing 
      err = abs(space[i] - (best_loc[mi] - best_loc[mim1]));

      // get the average motif width and maximum number of placements 
      ws_avg = (int) (los[mim1]->ws + los[mi]->ws)/2.0; // round down 
      npos = length - ws_avg + 1;

      mind = MAX(space[i] - err, ws_avg - length);
      maxd = MIN(space[i] + err, length - ws_avg);
      if (mind >= 0) {
        p = (maxd-mind+1) * (npos - (maxd+mind)/2.0);
      } else {
        p = -mind * (npos - (1-mind)/2.0) + (maxd+1) * (npos - maxd/2.0);
      }
      p /= npos * npos;
      if (p > 1.0 || p < 0.0) fprintf(stderr, 
        "\nerror in spacing p-value:seq_%d L=%8ld mind=%8ld E=%4d %-10g\n", 
         sample_index, length, mind, err, p);

      // skip if no possible spacing 
      if (maxd < mind) {
        continue;
      }

      k_spacing *= p; // product of p-values 
      nspaces++; // number of spacings used 

    } // don't ignore 
  } // space to previous motif 

 // finish the calculation 
  if (sonly) { // spacings only 
    pvalue = qfast(nspaces, k_spacing);
  } else if (lump && nspaces) { // lump spacings 
    pvalue = qfast(nspaces, k_spacing); // spacing pvalue 
    pvalue = qfast(smotifs+1, k_scores*pvalue); // spacing and motif p-value 
  } else { // spacings and motif scores 
    pvalue = qfast(smotifs+nspaces, k_scores*k_spacing);
  }

  return pvalue;
} // calc_p_value 

/**********************************************************************/
/*
        best_frame

        Find the predominant frame of the matches to the motifs for
        a sequence.  The best frame is the frame with the minimum
        product of p-values.

        Returns an character a, b or c
*/
/**********************************************************************/
static char best_frame(
  int nmotifs, // number of motifs 
  long length, // length of sequence 
  TILING tiling // tiling of sequence 
)
{
  int i, m;
  long j;
  double best_frame_p = 1; // p-value of best frame 
  int best = 0; // best frame 

 // find the product of p-values for each frame 
  for (i=0; i<3; i++) { // frame 
    double best_p[MAXLO]; // best p-values for motifs 
    double prod_p = 1; // product of p-values 

 // clear array of best p-values for each motif 
    for (j=0; j<nmotifs; j++) best_p[j] = 1; // best p-value for motif j 

 // find best p-value for each motif in this frame 
    for (j=i; j<length; j+=3) { // position in sequence 
      if ((m = abs(tiling.hits[j])-1) >= 0) 
        best_p[m] = MIN(best_p[m], tiling.pvalues[j]);
    }

 // form the product of p-values for this frame 
    for (j=0; j<nmotifs; j++) prod_p *= best_p[j];

 // update best frame 
    if (prod_p < best_frame_p) {
      best_frame_p = prod_p;
      best = i;
    }
  } // frame 
 
  switch (best) {
    case 0:
    return 'a';
    case 1:
    return 'b';
    case 2:
    return 'c';
    default:
    die("Illegal value for best.");
    return '\0';
  }
} // best_frame 


/**********************************************************************/
/* 
 * best_scores
 * 
 * scores the sequence and pulls out the best scores for
 * each motif.
 * If there are existing scores in the best_score array it will consider
 * them in determining the best score.
 */
/**********************************************************************/
static void best_scores(
  ALPH_T *alph,
  XLATE_T *xlate, // database is DNA and motifs protein 
  LO *los[], // array of pointers to log-odds matrices 
  int nmotifs, // number of motifs 
  char *sequence, // sequence 
  long length, // length of the sequence 
  bool rc_seq, // should the scores be found for the reverse complment 
  double **best_score, // OUT: the best scores for each motif, caller must deallocate 
  int **best_loc // OUT: the location for each best score, caller must deallocate 
  ) 
{
  SCORE **scores;
  double *score; // best score per motif for positive strand 
  int *loc, i, j, last_j; // best location per motif for positive strand 

  score = *best_score;
  loc = *best_loc;
  if (score == NULL) {
    Resize(score, nmotifs, double);
    for (i = 0; i < nmotifs; i++) score[i] = LITTLE;
  }
  if (loc == NULL) {
    Resize(loc, nmotifs, int);
    for (i = 0; i < nmotifs; i++) loc[i] = 0;
  }

  scores = score_it(alph, xlate, rc_seq, los, nmotifs, sequence, length);
  

  for (i = 0; i < nmotifs; i++) { //motifs
    last_j = length - los[i]->ws;
    for (j = 0; j <= last_j; j++) {
      if (scores[i][j].score > score[i]) {
        score[i] = scores[i][j].score;
        loc[i] = j;
      }
    }
  }
  free_2array(scores, nmotifs);

  *best_score = score;
  *best_loc = loc;
}

/**********************************************************************/
/*
 * strand_destroy
 *
 * Destroys a strand score structure
 */
/**********************************************************************/
static void strand_destroy(STRAND_T *strand) {
    if (strand->best_scores) myfree(strand->best_scores);
    if (strand->best_location) myfree(strand->best_location);
    memset(strand, 0, sizeof(STRAND_T));
    myfree(strand);
}

/**********************************************************************/
/*
 * sseq_destroy
 *
 * Destroys a scored sequence
 * Note, also destroys connected
 * strand score structures.
 */
/**********************************************************************/
static void sseq_destroy(SSEQ_T *sseq, int nmotifs) {
  // deallocate connected strand objects
  if (sseq->neg_strand) strand_destroy(sseq->neg_strand);
  if (sseq->pos_strand) strand_destroy(sseq->pos_strand);
  // free up optional allocations
  if (sseq->comp) free_array(sseq->comp);
  //free expected allocations
  if (sseq->pv_allocated) {
    free_2array(sseq->pv, nmotifs);
  }
  //zero memory
  memset(sseq, 0, sizeof(SSEQ_T));
  //free struct
  myfree(sseq);
}

/**********************************************************************/
/*
 * add_strand
 *
 * Helper function to add a score for a strand (or both strands) to 
 * the list of scores
 */
/**********************************************************************/
static void add_strand(ARRAYLST_T *strand_scores, SSEQ_T *sseq, int strand, double pvalue, int nmotifs, double *best_score, int *best_loc) {
  STRAND_T *score = NULL;
  Resize(score, 1, STRAND_T);
  score->sequence = sseq;
  score->Pvalue = pvalue;
  score->strand = strand;
  if (sseq->comp) { // only needed if adjusting for sequence composition
    score->best_scores = mymalloc(nmotifs * sizeof(double));
    memcpy(score->best_scores, best_score, nmotifs * sizeof(double));
    score->best_location = mymalloc(nmotifs * sizeof(int));
    memcpy(score->best_location, best_loc, nmotifs * sizeof(int));
  } else {
    score->best_scores = NULL;
    score->best_location = NULL;
  }
  if (strand != -1) {
    sseq->pos_strand = score;
  } else {
    sseq->neg_strand = score;
  }
  arraylst_add(score, strand_scores);
}

/**********************************************************************/
/*
        get_scores

        Calculate the score and p-value for each sequence in the
        database. 

        Returns scores of sequences and sequence info in array lists
*/
/**********************************************************************/
static void get_scores(
  ALPH_T *alph,
  XLATE_T *xlate,
  STYPE stype, // handling of DNA strands 
  DATABASE_T *database, // database 
  LO *los[], // array of pointers to log-odds matrices 
  int nmotifs, // number of log-odds matrices in los 
  int range, // set entries in matrices to [0..range] 
  double **pv, // p-value tables for each motif 
  bool sonly, // calculate p-value of observed spacings only 
  bool lump, // combine spacings into one p-value 
  bool use_seq_comp, // adjust E-value for actual sequence composition 
  double e_max, // maximum sequence E-value to print 
  bool status, // show progress 
  int min_seqs, // lower bound on nseqs 
  int *nseqs, // total sequences in all databases 
  double *residues, // total number of residues in all seqs 
  ARRAYLST_T *sequences, // IN/OUT: sequences saved because they have interesting scores 
  ARRAYLST_T *strand_scores // IN/OUT: interesting strand scores 
)
{
  int i, j, imotif, sample_index;
  int est_seq; // estimated number of sequences
  long sample_len; // length of sample
  long file_pos; // needs to be long for files larger than 4Gb
  char *sample_name, *sample_seq, *sample_comment;
  
  double *best_score = NULL; // best score per motif for positive strand 
  int *best_loc = NULL; // best location per motif for positive strand 

  STRAND_T *seqs = NULL; // sortable array of seq/score records
  double pvalue; // expected number of sequences / total >= x 
  SCORE **scores; // scores for each motif vs seq. pos. 
  bool saved = false; // sequence already saved 
  SSEQ_T *sseq;

  sample_index = 0;
  // loop through each sequence
  file_pos = (database->save != NULL) ? ftell(database->save) : ftell(database->file);
  while (read_sequence(alph, database->file, &sample_name, &sample_comment, &sample_seq, &sample_len)) {
    sseq = (SSEQ_T*)mymalloc(sizeof(SSEQ_T));
    sseq->db_index = database->index;
    sseq->index = sample_index;
    sseq->length = sample_len;
    sseq->fp = file_pos;
    sseq->comp = use_seq_comp ? get_seq_comp(alph, xlate, sample_seq) : NULL;
    sseq->pv = pv;
    sseq->pv_allocated = false;
    sseq->pos_strand = NULL;
    sseq->neg_strand = NULL;
    saved = false; // new sequence 

    // update size of database 
    if (stype == Separate) { // treat each DNA sequence as two 
      (*nseqs) += 2; // number of sequences in database 
      *residues += 2*sample_len; // number of residues in database 
    } else if (stype != Separate) { // treat each sequence as one 
      (*nseqs)++; // number of sequences in database 
      *residues += sample_len; // number of residues in database 
    }
    database->sequence_count += 1;
    database->residue_count += sample_len;

    //clear the scores prior to use
    if (best_score) for (i = 0; i < nmotifs; ++i) best_score[i] = LITTLE;
    if (best_loc) for (i = 0; i < nmotifs; ++i) best_loc[i] = 0;

    est_seq = MAX(min_seqs, *nseqs);//get the current estimate sequence number

    //score the positive strand
    best_scores(alph, xlate, los, nmotifs, sample_seq, sseq->length, false, &best_score, &best_loc);
    if (stype == Combine) {//and the negative strand in combined mode
      best_scores(alph, xlate, los, nmotifs, sample_seq, sseq->length, true, &best_score, &best_loc);
    }

    // calculate the combined p-value for the positive (or maybe both) strand(s)
    pvalue = calc_p_value(sseq->index, sseq->length, stype, nmotifs, los, best_score, 
        best_loc, range, pv, sonly, lump, norder);
    
    if (pvalue * est_seq < e_max) {//save the pos strand
      saved = true;
      add_strand(strand_scores, sseq, (stype == Combine || stype == Unstranded ? 0 : 1), pvalue, nmotifs, best_score, best_loc);
    }
    

    if (stype == Separate) {
      //clear the scores prior to use
      if (best_score) for (i = 0; i < nmotifs; ++i) best_score[i] = LITTLE;
      if (best_loc) for (i = 0; i < nmotifs; ++i) best_loc[i] = 0;
      //score negative strand
      best_scores(alph, xlate, los, nmotifs, sample_seq, sseq->length, true, &best_score, &best_loc);
      // calculate the combined p-value for the negative strand
      pvalue = calc_p_value(sseq->index, sseq->length, stype, nmotifs, los, best_score, 
          best_loc, range, pv, sonly, lump, norder);
      
      if (pvalue * est_seq < e_max) {//save the neg strand
        saved = true;
        add_strand(strand_scores, sseq, -1, pvalue, nmotifs, best_score, best_loc);
      }
    }

    // save the sequence if a strand has an E-value that may be under threshold 
    if (saved) { 
      arraylst_add(sseq, sequences);
      // write the sequence to the save file if reading standard input
      if (database->file == stdin) {
        fprintf(database->save, ">%s %s\n%s\n", sample_name, sample_comment, sample_seq);
      }
    }

    // print progress report
    if (status && *nseqs % 100 == 0) 
      fprintf(stderr, "\rsequences: %6d ", *nseqs);

    // free up space
    if (!saved) sseq_destroy(sseq, nmotifs);
    myfree(sample_seq);
    myfree(sample_comment);
    myfree(sample_name);

    file_pos = (database->save != NULL) ? ftell(database->save) : ftell(database->file);
    sample_index++;
  } // read_sequence 

  // free up space
  myfree(best_score);
  myfree(best_loc);

  /*
    recalculate the p-values based on actual sequence composition
  */
  for (i=0; use_seq_comp && i < arraylst_size(sequences); i++) {
    double **pv;
    sseq = arraylst_get(i, sequences);

    //skip if E-value too big, or no scores for this sequence
    if ((sseq->pos_strand == NULL || (sseq->pos_strand->Pvalue * (*nseqs) > e_max)) && 
        (sseq->neg_strand == NULL || (sseq->neg_strand->Pvalue * (*nseqs) > e_max))) continue;       

    // calculate p-values of all integer score values in range [0...w*MAST_RANGE] 
    pv = (double**)mymalloc(nmotifs * sizeof(double*));
    for (j=0; j<nmotifs; j++) {
      pv[j] = calc_pssm_cdf(los[j]->w, los[j]->alen, range, los[j]->logodds, sseq->comp);
    }

    // recalculate the combined p-value for this sequence using the actual
    // sequence composition as the background model
    if (sseq->pos_strand) {// for the positive strand
      STRAND_T *st = sseq->pos_strand;
      st->Pvalue = calc_p_value(sseq->index, sseq->length, stype, nmotifs, los, st->best_scores, 
          st->best_location, range, pv, sonly, lump, norder);
#ifdef DEBUG
      if (isnan(st->Pvalue)) {
        fprintf(stderr, "nan: i %d d-ind %d s-ind %d strand %d pvalue %f\n", i, sseq->db_index, 
            sseq->index, st->strand, st->Pvalue); 
        for (j=0; j<alen; j++) fprintf(stderr, "%c %f\n", unhash(j), get_array_item(j, sseq->comp));
        abort();
      }
#endif
    }
    if (sseq->neg_strand) { // for the negative strand
      STRAND_T *st = sseq->neg_strand;
      st->Pvalue = calc_p_value(sseq->index, sseq->length, stype, nmotifs, los, st->best_scores, 
          st->best_location, range, pv, sonly, lump, norder);
#ifdef DEBUG
      if (isnan(st->Pvalue)) {
        fprintf(stderr, "nan: i %d d-ind %d s-ind %d strand %d pvalue %f\n", i, sseq->db_index, 
            sseq->index, st->strand, st->Pvalue); 
        for (j=0; j<alen; j++) fprintf(stderr, "%c %f\n", unhash(j), get_array_item(j, sseq->comp));
        abort();
      }
#endif
    }
    /* 
      print progress report
    */
    if (status && i && i % 100 == 0) 
      fprintf(stderr, "\rrecalc p-value sequences: %6d ", i);

    /* 
      free pv space if E-value too big, otherwise
      save composition-based pv distribution
    */
    if ((sseq->pos_strand == NULL || (sseq->pos_strand->Pvalue * (*nseqs) > e_max)) &&
        (sseq->neg_strand == NULL || (sseq->neg_strand->Pvalue * (*nseqs) > e_max))) {
      free_2array(pv, nmotifs);
    } else {
      sseq->pv = pv;
      sseq->pv_allocated = true;
    }
  } // recalculate p-values 

} // get_scores 


/**********************************************************************/
/*
    Process the motif & spacing diagram.

    NB. The motif spacing diagram is stored in the globals:
    'diagram', 'dptr', 'norder', 'order' and 'space'.
*/
/**********************************************************************/
static void process_diagram(int file_count, int used_count, LO **los) {
  RBTREE_T *los_by_idx;
  RBTREE_T *used_idxs;
  LO *lo;
  int i, j, m;
  // NB: diagram, dptr, norder, order AND space ARE GLOBALS DEFINED IN diagram.h

  // First check that we have a diagram to parse
  if (diagram == NULL) {
    norder = 0; // no diagram
    return;
  }

  // create a lookup for the logodds matrices
  los_by_idx = rbtree_create(rbtree_intcmp, rbtree_intcpy, free, NULL, NULL);
  for (i = 0; i < used_count; i++) {
    rbtree_make(los_by_idx, &(los[i]->imotif), los[i]);
  }

  // keep track of the used indexes in the diagram so a motif can't be repeated
  used_idxs = rbtree_create(rbtree_intcmp, rbtree_intcpy, free, NULL, NULL);

  // Parse the ordering and spacing diagram.
  dptr = 0; // diag read pointer 
  norder = 0; // lnumber of motifs in diag 
  for (i=0; i<MAXLO; i++) space[i] = 0; // set all spacers to zero  
  // parse diagram; sets globals norder, order, space */
  if (yyparse()) exit(1);                    
  // check that no unused motifs are in motif diagram 
  for (i = 0; i < norder; i++) {
    m = order[i]; // motif number
    if (m < 1 || m > file_count) {
      error("Unknown motif %d given in motif diagram.\n", m);
    } else if (rbtree_find(los_by_idx, &m) == NULL) {
      error("Filtered motif %d given in motif diagram.\n", m);
    }
    if (!rbtree_make(used_idxs, &m, NULL)) {
      error("Motif %d used more than once in motif diagram:\n  %s\n", m, diagram);
    }
  }
  // quit if there was a problem in the diagram 
  exit_on_error();

  // change format for spacers to be relative to start of prior motif 
  space[0] = -1; // ignore first spacer 
  for (i = 1; i < norder; i++) {
    m = order[i-1]; // previous motif in diagram  
    lo = (LO*)rbtree_get(los_by_idx, &m);
    space[i] += lo->w; // internal format is -1 
  }

  // convert spacing diagram to motif positions in los array
  for (i = 0; i < norder; i++) {
    for (j = 0; j < used_count; j++) {
      if (order[i] == los[j]->imotif) break; // found motif by it's loading number
    }
    order[i] = j; // position for motif in los array
  }

  // cleanup
  rbtree_destroy(los_by_idx);
  rbtree_destroy(used_idxs);
}

/**********************************************************************/
/*
    Read in the MEME formatted motifs from mo_source which may be standard
    input. Filter the motifs and convert the remaining ones into logodds
    matricies. If requested shuffle the columns in the logodds matrices.
    Finally calculate the correlation between the motifs.
*/
/**********************************************************************/
static LO** get_motifs(
  const char *mo_source, // motif source
  int first_motifs, // only take the first motifs (if non-zero)
  double min_ev, // minimum E-value of motifs to use 
  RBTREE_T *ids, // motif ids to use
  RBTREE_T *idxs, // motif indexes to use
  XLATE_T *xlate, // sequence translator
  const char *bg_source, // background model source
  STYPE stype, // stand handling
  int range, // set logodds matrices to [0..range] 
  bool shuffle, // shuffle the motif columns 
  ALPH_T **alph_p, // the motif alphabet
  int *bgorder_p, // the model order of the background frequencies
  ARRAY_T **bgfreqs_p, // the background frequencies
  int *nmotifs_p, // total number of motifs in the file before filtering
  int *umotifs_p // total number of motifs after filtering (# of LO matrices returned)
)
{
  int i, pos, bgorder;
  int nmotifs, umotifs;
  LO **los;
  ARRAYLST_T *motifs; 
  MOTIF_T *motif;
  MREAD_T *mread;
  ALPH_T *alph;
  ARRAY_T *bgfreqs;
  bool wildcard_only;

  wildcard_only = false;
  mread = mread_create(mo_source, OPEN_MFILE);
  alph = alph_hold(mread_get_alphabet(mread));
  if (xlate != NULL && !alph_equal(alph, xlate_dest_alph(xlate))) {
    die("Motif alphabet does not match the output alphabet of the sequence translator.\n");
  }
  nmotifs = 0;
  umotifs = 0;
  motifs = arraylst_create();
  while ((motif = mread_next_motif(mread)) != NULL) {
    nmotifs++;
    if (first_motifs != 0 && get_motif_idx(motif) > first_motifs) goto skip_motif;
    if (rbtree_size(ids) || rbtree_size(idxs)) {
      i = get_motif_idx(motif);
      if (!rbtree_find(ids, get_motif_id(motif)) && !rbtree_find(idxs, &i)) {
        goto skip_motif;
      }
    } else if (get_motif_evalue(motif) >= min_ev) {
      goto skip_motif;
    }
    arraylst_add(motif, motifs);
    umotifs++;
    continue;
skip_motif:
    destroy_motif(motif);
  }
  mread_destroy(mread);

  if (nmotifs == 0) die("No motifs found in file \"%s\".\n", mo_source);
  if (umotifs == 0) {
    die("The motif selection criteria is too strict and all motifs were excluded.\n");
  }

  // initialize the background frequencies and alphabets 
  bgorder = -1;
  if (bg_source != NULL) {
    bgfreqs = load_markov_model(alph, &bgorder, bg_source);
  } else {
    // try to maintain the old behaviour
    // Note that these will not sum to 1 because there are small
    // frequencies assigned to ambiguous characters.
    // This is how MAST used to work so it remains for compatibility
    bgfreqs = get_mast_frequencies(alph, false);
    bgorder = 0;
  }
  // round (just because it used to, I don't understand the benefit)
  for (i = 0; i < get_array_length(bgfreqs); i++) {
    double freq;
    freq = get_array_item(i, bgfreqs);
    RND(freq, 8, freq);
    set_array_item(i, freq, bgfreqs);
  }
  // average reverse complement probabilities together
  if (stype == Separate || stype == Combine) {
    average_rc_markov_model(alph, bgorder, bgfreqs);
  }
  // now for some reason I don't yet understand MAST wants values for ambig symbols 
  // but it's quite happy if they're zero
  resize_markov_model(alph_size_core(alph), alph_size_full(alph), bgfreqs, NULL);

  // convert to log-odds matrices 
  los = convert_2_log_odds(alph, xlate, bgfreqs, motifs, wildcard_only, range, NULL);

  // destroy the motif-in motifs
  arraylst_destroy(destroy_motif, motifs);


  // remove any motifs that have no information
  for (i = 0, pos = 0; i < umotifs; i++) { // motif 
    if (los[i]->scale != 0) {
      los[pos++] = los[i];
    } else {
      // free LO matrix
      destroy_log_odds(los[i]);
      los[i] = NULL;
    }
  }
  umotifs = pos; // number of used motifs 

  // shuffle the columns of each motif matrix if requested 
  if (shuffle) shuffle_cols(los, nmotifs);

  // compute the pairwise motif correlations (similarities) 
  motif_corr(nmotifs, los);

  // return results
  if (alph_p != NULL) {
    *alph_p = alph;
  } else {
    // done with the alphabet
    alph_release(alph);
  }
  if (bgorder_p != NULL) *bgorder_p = bgorder;
  if (bgfreqs_p != NULL) *bgfreqs_p = bgfreqs;
  if (nmotifs_p != NULL) *nmotifs_p = nmotifs;
  if (umotifs_p != NULL) *umotifs_p = umotifs;
  return los;
}

/************************************************************************/
/*
    Mark motifs that should be removed due to excessive correlation.

    Returns number of marked motifs.
*/
/************************************************************************/
static int mark_correlated_motifs(
  double maxcorr, // maximum allowed corellation 
  int nmotifs, // number of motifs  
  LO **los // array of logodds matrices 
)
{
  int i, j, ncorrelated;
  ncorrelated = 0;
  for (i = 1; i < nmotifs; i++) { // from motif 
    for (j = 0; j < i; j++) { // to motif 
      if (!los[j]->is_bad && los[i]->corr[j] > maxcorr) {
        los[i]->is_bad = true;
        ncorrelated++;
        break; //no point in comparing this motif further
      }
    } // to motif 
  } // from motif 

  return ncorrelated;
}

/************************************************************************/
/*
    Create and print a list of non-overlapping hits.
*/
/************************************************************************/
static void print_hit_list(
  FILE *mast_out,
  ALPH_T *alph,
  XLATE_T *xlate,
  DATABASE_T *db, // source database 
  LO *los[], // array of pointers to lo matrices 
  int nmotifs, // number motifs read 
  STYPE stype, // handling of different strands 
  bool best_motifs, // show only best motifs in diagrams 
  double **pv, // p-value tables for each motif 
  double m_thresh, // maximum motif p-value to print 
  double w_thresh, // max. motif p-value for weak hits 
  bool status                        // print sequence numbers to STDERR
) 
{
  long length; // length of sample 
  char *sample_name; // name of sample 
  char *sequence; // sequence of sample 
  char *id; // identifier text for sample 
  TILING tiling; // tiling and diagram of sequence 
  int nseqs = 0;

  fprintf(mast_out,"# All non-overlapping hits in all sequences from \"%s\".\n", db->name);
  fprintf(mast_out,"# sequence_name motif hit_start hit_end score hit_p-value\n");

  while (read_sequence(alph, db->file, &sample_name, &id, &sequence, &length)) {
    nseqs++;
    if (status && nseqs % 100 == 0) fprintf(stderr, "\rsequences: %6d ", nseqs);
    tiling = score_tile_diagram(mast_out, alph, xlate, sequence, length, los, nmotifs, stype, false,
      best_motifs, false, pv, m_thresh, w_thresh, false, true, sample_name);
    myfree(sample_name);
    myfree(sequence);
    myfree(id);
  } // read_sequence
  if (status) fprintf(stderr, "\n");
} // print_hit_list

/**********************************************************************/
/*
   to cater for multiple databases, mast can read a tab delimited file with
   one database record on each line.
  
   Returns array list of databases
 */
/**********************************************************************/
static ARRAYLST_T* init_databases(bool is_list, ALPH_T *alph, 
    char *source, char *name, char *link) {
  int i;
  ARRAYLST_T *databases;
  DATABASE_T *db;
  time_t now;
  // check if multiple databases have been specified
  if (is_list) {
    //read the tab delimited file
    FILE *fp;
    BUF_T *buffer;
    int col, delim;
    char *src, *name, *link, *token;
    databases = arraylst_create();
    if (strcmp(source, "-") == 0) {
      fp = stdin;
    } else if (file_exists(source)) {
      fp = fopen(source, "r");
      if (!fp) die("Error reading file specified for database list \"%s\","
          " error was given as %s.\n", source, strerror(errno));
    } else {
      fp = NULL;//stop warnings about "uninitilized variables"...
      die("File specified for database list \"%s\" doesn't exist!\n", source);
    }
    buffer = buf_create(100);
    buf_flip(buffer);
    col = 0, src = NULL, name = NULL, link = NULL;
    //read the file token by token, only keep the first 3 tokens in a line
    while (!feof(fp) || buf_remaining(buffer)) {
      token = buf_fread_token(buffer, fp, buf_is_delim_letter, "\t\n\r", 
          false, NULL, 0, NULL);
      delim = buf_getc(buffer);
      switch (col++) {
        case 0: src = token; break;
        case 1: name = token; break;
        case 2: link = token; break;
        default: myfree(token);
      }
      if (delim == -1 || delim == '\n' || delim == '\r') {
        buf_fread_consume(buffer, fp, buf_is_delim_letter, "\n\r", false);
        if (!file_exists(src)) {
          error("File list contains a file \"%s\" "
              "that doesn't exist!\n", src);
        }
        if (name == NULL) copy_string(&name, src);
        db = mm_malloc(sizeof(DATABASE_T));
        memset(db, 0, sizeof(DATABASE_T));
        db->source = src;
        db->name = name;
        db->link = link;
        arraylst_add(db, databases);
        src = NULL, name = NULL, link = NULL;
        col = 0;
      }
    }
    if (src != NULL) myfree(src);
    if (name != NULL) myfree(name);
    if (link != NULL) myfree(link);
    arraylst_fit(databases);
    buf_destroy(buffer);
    fclose(fp);
    exit_on_error();
  } else {
    if (strcmp(source, "-") == 0) {
      if (name == NULL) name = "Sequences";
    } else {
      if (!file_exists(source)) die("File specified for database \"%s\""
          " doesn't exist!\n", source);
      if (name == NULL) name = source;
    }
    db = mm_malloc(sizeof(DATABASE_T));
    memset(db, 0, sizeof(DATABASE_T));
    copy_string(&(db->source), source);
    copy_string(&(db->name), name);
    copy_string(&(db->link), link);
    databases = arraylst_create_sized(1);
    arraylst_add(db, databases);
  }
  now = time(NULL);//for the default last mod date of databases
  for (i = 0; i < arraylst_size(databases); i++) {
    db = arraylst_get(i, databases);
    db->index = i;
    db->alph = alph_hold(alph);
    db->last_mod = now;
    db->sequence_count = 0;
    db->residue_count = 0;
    if (strcmp(db->source, "-") == 0) {
      db->file = stdin;
      db->save = tmpfile();
      if (db->save == NULL) die("Error creating temporary file for "
          "storing stdin, error given as: %s\n", strerror(errno));
    } else {
      db->file = fopen(db->source, "r");
      db->save = NULL;
      if (db->file == NULL) die("Error opening sequence file \"%s\", "
          "error given as: %s\n", db->source, strerror(errno));
#ifdef UNIX
      {//update the last mod date to the correct value
        struct stat stbuf;
        stat(db->source, &stbuf);
        db->last_mod = stbuf.st_mtime;
      }
#endif
    }
  }
  return databases;
}

/**********************************************************************/
/* 
 * score_asc
 *
 * Compares two strands to allow sorting in the array list.
 * Sorts primarily by combined p-value ascending and then breaks
 * ties by sorting on database, file position in database and then
 * on strand. This should mean that no two strands are considered equal.
 */
/**********************************************************************/
static int score_asc(const void *v1, const void *v2) {
  STRAND_T *hit1, *hit2;
  double diff;
  int db_diff;
  long fp_diff;
  hit1 = *((STRAND_T**)v1);
  hit2 = *((STRAND_T**)v2);
  //order by score
  diff = hit1->Pvalue - hit2->Pvalue;
  if (diff < 0) {
    return -1;
  } else if (diff > 0) {
    return 1;
  }
  //order by database
  db_diff = hit1->sequence->db_index - hit2->sequence->db_index;
  if (db_diff < 0) {
    return -1;
  } else if (db_diff > 0) {
    return 1;
  }
  //order by file position
  fp_diff = hit1->sequence->fp - hit2->sequence->fp;
  if (fp_diff < 0) {
    return -1;
  } else if (fp_diff > 0) {
    return 1;
  }
  //must be the same sequence
  //order by strand
  if (hit1->strand > hit2->strand) {
    return -1;
  } else if (hit1->strand < hit2->strand) {
    return 1;
  }
  //I don't think this is possible
  return 0;
}

/**********************************************************************/
/*
 * check_chunk
 *
 * checks a part of the hits array of size chunk starting at start
 * for motif hits. Checks if the hits found would overlap the end
 * of the chunk and makes a prediction on how many more chunks would
 * need to be checked.
 *
 * Returns 0 if there is nothing in this chunk, returns 1 if there is
 * something in this chunk but it does not overlap, returns n if there
 * is something in this chunk and at minimum it would overlap a further
 * n-1 chunks. Assumes that hits can not overlap the end of the sequence.
 */
/**********************************************************************/
static int check_chunk(int length, int *hits, LO **motifs, int start, int chunk) {
  int i, end, found;
  found = 0;
  end = MIN(length, start + chunk);
  for (i = start; i < end; ++i) {
    if (hits[i]) {
      found = 1;
      i += motifs[abs(hits[i]) - 1]->ws;
      if (i > end) {
        found = ((int)((i - end) / chunk)) + 2;
      }
      --i;//because of the loop inc
    }
  }
  return found;
}

/**********************************************************************/
/*
 * create_hit_match_patterns
 *
 * Creates the patterns showing which characters mast believes are good
 * matches and the translation from DNA to Protein to compare with the 
 * motif (only if translating dna).
 */
/**********************************************************************/
static void create_hit_match_patterns(ALPH_T *alph, XLATE_T *xlate, char *sequence,
    int pos, bool neg_strand, LO *motif,
    char *matches, char *translation, int buflen) {
  char *s;
  int i, inc, w, ws;
  double scale, offset;
  double **logodds;
  if (xlate != NULL) alph = xlate_dest_alph(xlate);
  // double check that we can do what we want
  if (buflen <= motif->w) die("Buffer is too short to generate motif match patterns.\n");
  // the width and width in sequence of the motif
  w = motif->w;
  ws = motif->ws; //should be w * inc
  // the motif log odds matrix
  logodds = motif->logodds;
  // the details required for converting log odds scores
  scale = motif->scale;
  offset = motif->offset;
  // increment in sequence for each entry in motif
  inc = (xlate != NULL ? xlate_src_nsyms(xlate) : 1);
  // for each entry in the motif, calculate if the sequence is a good match
  // and if the underlying sequence is a different alphabet then
  // translate the sequence into the motif alphabet
  for (i = 0, s = sequence+pos; i < w; i++, s += inc) {
    int cx;
    double score;
    if (xlate != NULL) {
      cx = xlate_index(xlate, neg_strand, s);
    } else {
      if (neg_strand) {
        cx = alph_complement(alph, alph_index(alph, *s));
      } else {
        cx = alph_index(alph, *s);
      }
    }
    score = neg_strand ? logodds[w-i-1][cx] : logodds[i][cx]; 
    matches[i] = (scaled_to_bit(score, 1, scale, offset) > 0) ? '+' : ' ';
    if (xlate != NULL) translation[i] = alph_char(alph, cx);
  }
  matches[w] = '\0';
  if (xlate != NULL) translation[w] = '\0';
}

/**********************************************************************/
/*
 * output_mast_xml_hit
 *
 * Outputs a hit for the current position if one exists.
 */
/**********************************************************************/
static inline void output_mast_xml_hit(
    FILE *out, ALPH_T *alph, XLATE_T *xlate, char *sequence, int pos,
    TILING tiling, LO **motifs, char *matches_buffer, char *translation_buffer, 
    int buffer_len, STYPE stype, int *last_gap_start) {
  int hit, gap;
  LO *motif;
  bool neg_strand;
  double pvalue;
  hit = tiling.hits[pos];
  //check that a hit exists at that location
  if (!hit) return; //no motif, return
  gap = pos - *last_gap_start;
  motif = motifs[abs(hit) - 1];
  neg_strand = (hit < 0);
  pvalue = tiling.pvalues[pos];
  create_hit_match_patterns(alph, xlate, sequence, pos, neg_strand, motif,
      matches_buffer, translation_buffer, buffer_len);
  fprintf(out, "\t\t\t\t<hit pos=\"%d\" gap=\"%d\" motif=\"motif_%d\""
      " pvalue=\"%.1e\"", pos + 1, gap, motif->imotif, pvalue);
  if (stype != Unstranded && stype != Norc) {
    fprintf(out, " strand=\"%s\"", (!neg_strand ? "forward" : "reverse"));
  }
  fprintf(out, " match=\"%s\"", matches_buffer);
  if (xlate != NULL) fprintf(out, " translation=\"%s\"", translation_buffer);
  fprintf(out, "/>\n");
  *last_gap_start = pos + motif->ws;
}

/**********************************************************************/
/*
 * output_mast_xml
 *
 * Outputs mast xml results to out.
 */
/**********************************************************************/
void output_mast_xml(FILE *out, ALPH_T *alph, XLATE_T *xlate,
    bool use_seq_comp, char *bg_file, ARRAY_T *bg,
    bool removed_correlated, double max_correlation, 
    int nmotifs, int nbad, LO **good_motifs, LO **all_motifs, 
    char *motifs_source, char *motifs_name, time_t motifs_last_mod,
    int nos_norder, int *nos_order, int *nos_space,
    int nseqs, ARRAYLST_T *databases, ARRAYLST_T *sequence_scores, 
    int argc, char **argv, STYPE strand_handling, double max_seq_evalue, 
    bool adj_hit_pvalue, double max_hit_pvalue, double max_weak_pvalue) {
  int i, j, last_gap_start1, last_gap_start2, seg_start, seg_width, total_motifs, lpos, longest_motif_len;
  char *strand_handling_str, *bg_source_str, *matches, *translation;
  const char *letter;
  char xml_convert_buffer[500];
  time_t now;
  double cycles;
  fprintf(out, "<?xml version='1.0' encoding='UTF-8' standalone='yes'?>\n");
  fprintf(out, "%s", MAST_DTD);
  fprintf(out, "<mast version=\"" VERSION "\" release=\"" ARCHIVE_DATE "\">\n");
  
  //print the model first as otherwise anything trying to scan through this will have to make multiple passes
  //note that the runtime is excluded from the model because it has to be printed last to have any useful meaning
  fprintf(out, "\t<model>\n");
  // command line
  fprintf(out, "\t\t<command_line>mast");
  for (i = 1; i < argc; ++i) fprintf(out, " %s", replace_xml_chars(argv[i], xml_convert_buffer, 500, false, NULL));
  fprintf(out, "</command_line>\n");
  // MOTIF RELATED MODEL PARAMETERS
  // max correlation
  fprintf(out, "\t\t<max_correlation>%.2f</max_correlation>\n", max_correlation);
  //remove correlated
  fprintf(out, "\t\t<remove_correlated value=\"%s\"/>\n", (removed_correlated ? "y" : "n"));
  // STRAND RELATED MODEL PARAMETERS
  // strand scoring
  switch (strand_handling) {
    case Combine:   strand_handling_str = "combine";   break;
    case Separate:  strand_handling_str = "separate";  break;
    case Norc:      strand_handling_str = "norc";      break;
    case Unstranded:   strand_handling_str = "unstranded";   break;
    default:        strand_handling_str = NULL;
      die("Impossible value for strand_handling.\n");
  }
  fprintf(out, "\t\t<strand_handling value=\"%s\"/>\n", strand_handling_str);
  fprintf(out, "\t\t<translate_dna value=\"%s\"/>\n", (xlate != NULL ? "y" : "n"));
  // maximum sequence evalue
  fprintf(out, "\t\t<max_seq_evalue>%.2g</max_seq_evalue>\n", max_seq_evalue);
  // HIT RELATED MODEL PARAMETERS
  // adjust hit pvalue to be relative to the sequence length (convert it into an evalue?)
  fprintf(out, "\t\t<adj_hit_pvalue value=\"%s\"/>\n", (adj_hit_pvalue ? "y" : "n"));
  // the threshold for considering a motif match to be a true hit.
  fprintf(out, "\t\t<max_hit_pvalue>%g</max_hit_pvalue>\n", max_hit_pvalue);
  // the threshold for considering a motif match to be a weak hit.
  fprintf(out, "\t\t<max_weak_pvalue>%g</max_weak_pvalue>\n", max_weak_pvalue);
  //output host and runtime information
  fprintf(out, "\t\t<host>%s</host>\n", hostname());
  now = time(NULL);
  fprintf(out, "\t\t<when>%s</when>\n", strtok(ctime(&now),"\n"));
  fprintf(out, "\t</model>\n");
  
  //get the alphabet background source
  if (use_seq_comp) {
    bg_source_str = "sequence";
  } else if (bg_file != NULL) {
    bg_source_str = "file";
  } else {
    bg_source_str = "preset";
  }
  //note that we should never get here if there are no good motifs...
  fprintf(out, "\t<alphabet name=\"%s\" bg_source=\"%s\"", alph_name(alph), bg_source_str);
  if (bg_file) fprintf(out, " bg_file=\"%s\"", replace_xml_chars(bg_file, xml_convert_buffer, 500, true, NULL));
  fprintf(out, ">\n");
  for (i = 0; i < alph_size_core(alph); i++) {
    //TODO at minimum the colour will need to be output, it may be 
    //best to output all the alphabet information.
    fprintf(out, "\t\t<letter symbol=\"%c\"", alph_char(alph, i));
    if (!use_seq_comp) fprintf(out," bg_value=\"%.3f\"", get_array_item(i, bg));
    fprintf(out, "/>\n");
  }

  fprintf(out, "\t</alphabet>\n");
  fprintf(out, "\t<motifs source=\"%s\" ", replace_xml_chars(motifs_source, xml_convert_buffer, 500, true, NULL));
  fprintf(out, "name=\"%s\" last_mod_date=\"%s\">\n", replace_xml_chars(motifs_name, xml_convert_buffer, 500, true, NULL), 
      strtok(ctime(&motifs_last_mod), "\n"));
  total_motifs = nmotifs + (removed_correlated ? nbad : 0);
  for (i = 0; i < total_motifs; i++) {
    LO *motif = all_motifs[i];
    fprintf(out, "\t\t<motif id=\"motif_%d\" num=\"%d\" name=\"%s\" width=\"%d\""
        " best_f=\"%s\"", motif->imotif, motif->imotif, replace_xml_chars(motif->meme_name,
          xml_convert_buffer, 500, true, NULL), motif->w, motif->best_seq);
    //output reverse complement of motif if nucleotide motif
    if (alph_has_complement(motif->alph)) fprintf(out, " best_r=\"%s\"", motif->best_icseq);
    if (motif->is_bad) fprintf(out, " bad=\"y\"");
    fprintf(out, "/>\n");
  }
  for (i = 1; i < total_motifs; ++i) {
    LO *motifb = all_motifs[i];
    for (j = 0; j < i; ++j) {
      LO *motifa = all_motifs[j];
      fprintf(out, "\t\t<correlation motif_a=\"motif_%d\" motif_b=\"motif_%d\""
          " value=\"%.2f\"/>\n", motifa->imotif, motifb->imotif, motifb->corr[j]);
    }
  }
  if (nos_norder) {
    int nos_length, pos, gap;
    LO *prev_motif;
    //it appears from reading process_diagram that the spacer before the first 
    //motif is ignored and the spacer after the last motif isn't loaded
    //so the length will have to be from the first motif to the end motif. 
    //Additionally it appears that the length of the gaps between the motifs 
    //is assumed to be in the same alphabet as the motifs.
    for (i = 1, nos_length = 0; i < nos_norder; ++i) {
      nos_length += nos_space[i];//spacer plus width of previous motif
    }
    fprintf(out, "\t\t<nos length=\"%d\">\n", nos_length);
    for (i = 0, pos = 1, prev_motif = NULL, gap = 0; i < nos_norder; ++i) {
      if (i != 0) {
        pos += nos_space[i];
        gap = nos_space[i] - prev_motif->w;//w is not a bug, this diagram is not scaled to the units of the sequence
      }
      fprintf(out, "\t\t\t<expect motif=\"motif_%d\" pos=\"%d\" gap=\"%d\" />\n", nos_order[i], pos, gap);
      prev_motif = all_motifs[nos_order[i]-1];
    }
    fprintf(out, "\t\t</nos>\n");
  }
  fprintf(out, "\t</motifs>\n");
  fprintf(out, "\t<sequences>\n");
  //calculate longest motif used in scoring so I know what size buffers to allocate
  longest_motif_len = 0;
  for (i = 0; i < nmotifs; ++i) {
    LO *motif = good_motifs[i];
    if (motif->w > longest_motif_len) longest_motif_len = motif->w;
  }
  matches = mymalloc(sizeof(char) * (longest_motif_len + 1));
  translation = mymalloc(sizeof(char) * (longest_motif_len + 1));
  // output each database
  for (i = 0; i < arraylst_size(databases); ++i) {
    DATABASE_T *db;
    db = (DATABASE_T*)arraylst_get(i, databases);
    fprintf(out, "\t\t<database id=\"db_%d\" num=\"%d\" source=\"%s\"", i+1, i+1, replace_xml_chars(db->source, 
          xml_convert_buffer, 500, true, NULL));
    //note that ctime puts a newline on the end of the time string, so I use strtok to null it
    fprintf(out, " name=\"%s\" last_mod_date=\"%s\" seq_count=\"%d\""
        " residue_count=\"%ld\"", replace_xml_chars(db->name, 
          xml_convert_buffer, 500, true, NULL), strtok(ctime(&(db->last_mod)), "\n"), 
        db->sequence_count, db->residue_count);
    if (alph_is_builtin_dna(db->alph)) {
      fputs(" type=\"nucleotide\"", out); 
    } else if (alph_is_builtin_protein(db->alph)) {
      fputs(" type=\"amino-acid\"", out); 
    }
    if (db->link) fprintf(out, " link=\"%s\"", replace_xml_chars(db->link, 
          xml_convert_buffer, 500, true, NULL));
    fprintf(out, "/>\n");
  }
  //output each high scoring sequence
  for (i = 0; i < arraylst_size(sequence_scores); i++) {
    FILE *seq_file;
    char *sample_name, *sample_comment, *sample_sequence;
    long sample_length;
    TILING score_tiling, other_tiling;
    SSEQ_T *sequence;
    STRAND_T *score, *other;
    DATABASE_T *db;
    bool neg_strand;

    //get the next score and its sequence.
    sequence = ((score = (STRAND_T*)arraylst_get(i, sequence_scores))->sequence);

    //check that this sequence hasn't already been printed
    if (strand_handling == Separate) {
      neg_strand = (score->strand == -1);
      // if there was the possibility of two strands then get both
      // and check that the sequence hasn't been printed already.
      if (!neg_strand) other = sequence->neg_strand;
      else other = sequence->pos_strand;
      if (other) {
        // check if this sequence has already been printed
        if (other->Pvalue < score->Pvalue || (other->Pvalue == score->Pvalue && score->strand == -1)) 
          continue;
        // check that the evalue is acceptable
        if (other->Pvalue * nseqs > max_seq_evalue)
          other = NULL;
      }
    } else {
      neg_strand = false;
      other = NULL;
    }

    //get the database associated with the sequence
    db = (DATABASE_T*)arraylst_get(sequence->db_index, databases);
    //get the file that the sequence should be loaded from
    seq_file = (db->save ? db->save : db->file);

    // reload the sequence from file
    fseek(seq_file, sequence->fp, SEEK_SET);
    read_sequence(alph, seq_file, &sample_name, &sample_comment, &sample_sequence, &sample_length);

    fprintf(out, "\t\t<sequence id=\"seq_%d_%d\" db=\"db_%d\" num=\"%d\" name=\"%s\" ", sequence->db_index+1, 
        sequence->index+1, sequence->db_index+1, sequence->index+1, replace_xml_chars(sample_name, xml_convert_buffer, 500, true, NULL));

    fprintf(out, "comment=\"%s\" length=\"%ld\">\n", replace_xml_chars(sample_comment, xml_convert_buffer, 500, true, NULL), 
      sample_length);

    // score, tile and diagram the sequence with each of the motifs 
    score_tiling = score_tile_diagram(NULL, alph, xlate, sample_sequence,
        sample_length, good_motifs, nmotifs, strand_handling, neg_strand, 
        false, false, sequence->pv, max_hit_pvalue, max_weak_pvalue, 
        adj_hit_pvalue, false, sample_name);

    fprintf(out, "\t\t\t<score strand=\"%s\" combined_pvalue=\"%.2e\" evalue=\"%.2g\"", 
        (score->strand == 0 ? "both" : 
         (score->strand == 1 ? "forward" : "reverse")), 
        score->Pvalue, score->Pvalue * nseqs);
    if (xlate != NULL) fprintf(out, " frame=\"%c\"", best_frame(nmotifs, sample_length, score_tiling));
    fprintf(out, "/>\n");
    if (strand_handling == Separate) {
      // score, tile and diagram the sequence with each of the motifs 
      other_tiling = score_tile_diagram(NULL, alph, xlate, sample_sequence,
          sample_length, good_motifs, nmotifs, strand_handling, !neg_strand,
          false, false, sequence->pv, max_hit_pvalue, max_weak_pvalue,
          adj_hit_pvalue, false, sample_name);
    } else { // avoid compilier complaints
      memset(&other_tiling, 0, sizeof(TILING));
    }

    if (other) {
      fprintf(out, "\t\t\t<score strand=\"%s\" combined_pvalue=\"%.2e\" evalue=\"%.2g\"", 
          (other->strand == 1 ? "forward" : "reverse"), other->Pvalue, other->Pvalue * nseqs);
      if (xlate != NULL) fprintf(out, " frame=\"%c\"", best_frame(nmotifs, sample_length, other_tiling));
      fprintf(out, "/>\n");
    } 
    //now output sequence segments in multiplies of SEG_CHUNK skipping segments that don't have hits
    seg_start = 0;
    last_gap_start1 = 0;
    last_gap_start2 = 0;
    while (seg_start < sample_length) {
      {
        int chunk, chunks, primary, secondary, start;
        for (chunk = 0, chunks = 0, start = seg_start; chunk == 0 || chunk < chunks; ++chunk, start += SEG_CHUNK) {
          primary = check_chunk(sample_length, score_tiling.hits, good_motifs, start, SEG_CHUNK);
          if (strand_handling == Separate) {
            secondary = check_chunk(sample_length, other_tiling.hits, good_motifs, start, SEG_CHUNK);
            chunks = MAX(chunks, chunk + MAX(primary, secondary));
          } else {
            chunks = MAX(chunks, chunk + primary);
          }
        }
        if (chunks) {
          seg_width = MIN(sample_length - seg_start, SEG_CHUNK * chunks);
        } else {
          seg_width = -SEG_CHUNK;
        }
      }
      if (seg_width > 0) {
        int offset, pos, seg_end;
        fprintf(out, "\t\t\t<seg start=\"%d\">\n", seg_start + 1);
        fprintf(out, "\t\t\t\t<data>\n");
        for (offset = 0; offset < seg_width; offset += SEG_CHUNK) {
          fprintf(out, SEG_FORMAT, sample_sequence+(seg_start+offset));
        }
        fprintf(out, "\t\t\t\t</data>\n");
        pos = seg_start;
        seg_end = seg_start + seg_width;
        for (pos = seg_start; pos < seg_end; ++pos) {
          output_mast_xml_hit(out, alph, xlate, sample_sequence, pos,
              score_tiling, good_motifs, matches, translation, 
              longest_motif_len + 1, strand_handling, &last_gap_start1);
          if (strand_handling == Separate)
            output_mast_xml_hit(out, alph, xlate, sample_sequence, pos, 
                other_tiling, good_motifs, matches, translation, 
                longest_motif_len + 1, strand_handling, &last_gap_start2);
        }
        fprintf(out, "\t\t\t</seg>\n");
      }
      seg_start += abs(seg_width);
    }

    //clean up TILING objects, which have allocations in them.
    myfree(score_tiling.hits);
    myfree(score_tiling.pvalues);
    myfree(score_tiling.svalues);
    myfree(score_tiling.diagram);
    if (strand_handling == Separate) {
      myfree(other_tiling.hits);
      myfree(other_tiling.pvalues);
      myfree(other_tiling.svalues);
      myfree(other_tiling.diagram);
    }
    //clean up
    myfree(sample_name);
    myfree(sample_comment);
    myfree(sample_sequence);
    fprintf(out, "\t\t</sequence>\n");
  }
  myfree(matches);
  myfree(translation);
  fprintf(out, "\t</sequences>\n");
  //the run time has to be printed last, or it wouldn't be the run time
  //as it has to be in the xml then it can't include the time to create the html
  cycles = myclock();
  fprintf(out, "\t<runtime cycles=\"%.0f\" seconds=\"%.3f\"/>\n", cycles, cycles / CLOCKS_PER_SEC);
  fprintf(out, "</mast>\n");
}

/**********************************************************************/
/*
  main routine
*/
/**********************************************************************/
int main (int argc, char *argv[])
{
  //feenableexcept(FE_DIVBYZERO | FE_INVALID);// FE_INEXACT | FE_UNDERFLOW | FE_OVERFLOW
 // declarations 
 // {{{
 // defaults 

  bool show_version = false;

  char *out_dir = default_out_dir; // the output directory 
  bool clobber = true; // should output directory be overwritten 
  char *xml_path = NULL; // the xml output path  
  // the file path or "-" indicating stdin. The file will be MEME motifs
  char *mo_source = "";
  // the file path or "-" indicating stdin. The file will be either a fasta file
  // or if db_list is true then it will be a list of fasta files.
  char *db_source = "";
  // when true, treat the db_source as a file containing a list of db files
  bool db_list = false;
  ARRAYLST_T *databases; // the list of seq databases 
  // when not null, use to replace motif file name in results
  char *mo_name = NULL;
  time_t mo_last_mod; // last modification date of motifs 
  char *db_name = NULL; // when not null, use to replace sequence file name in results
  char *db_link = NULL; // when not null, use to create links for searching sequence names in results
  bool weak = false; // print weak hits 
  int first_motifs = 0; // read only the first x motifs 
  double e_max = EXPECT; // maximum sequence p-value to output 
  double m_thresh = 1e-4; // maximum motif p-value to output 
  double w_thresh; // maximum motif p-value--weak hits; default: m_thresh * 10
  double min_ev = BIG; // minimum E-value of motifs to use 
  // lower bound on total sequence count, allows for earlier filtering of
  // results with a large evalue
  int min_seqs = 0;
  bool adj_hit_pvalue = false; // use sequence p-value for m_thresh 
  bool shuffle = false; // don't shuffle the motif columns 
  bool sonly = false; // print product of spacing p-values 
  bool lump = false; // combine spacings into one p-value 
  bool status = true; // show progress 
  bool html = true; // generate html output 
  bool mast2txt = true; // run mast2txt on the xml output 
  STYPE stype = Combine; // handling of DNA strands 
  bool translate_dna = false; // when true expect the motifs to be protein and the sequences to be DNA
  bool best_motifs = false; // only print best motif in diagrams 
  bool use_seq_comp = false; // adjust E-values for actual compos. 
  bool rem_corr = false; // remove overly correlated motifs  
  bool hit_list = false; // print block diagrams  
  ALPH_T *alph; // alphabet (as loaded from motifs)
  ALPH_T *seq_alph; // if translating then the source alph, otherwise just an alias for alph
  XLATE_T *xlate = NULL; // translator
  
  // locals 
  int i, j;
  FILE *mast_out = NULL; // the output file 
  char *bfile = NULL; // no background file 
  int nseqs = 0; // total sequences in database 
  double residues = 0; // total number of residues in seqs 

  // motifs and logodds matrices 
  LO **all_los; // all motifs, not just the good ones 
  int file_count; // number of motifs in the file
  int used_count; // number of motifs after applying filters
  LO **los; // array of logodds matrices
  int nbad; // number of bad (correlated) motifs 
  RBTREE_T *ids, *idxs; // user selected IDs and Indexes

 // things for normalization 
  double **pv = NULL; // p-value tables for each motif 
  ARRAY_T *bgfreqs; // background letter probability distribution 
  int bg_order;

  // some initilisation 
  ids = rbtree_create(rbtree_strcmp, NULL, NULL, NULL, NULL);
  idxs = rbtree_create(rbtree_intcmp, rbtree_intcpy, free, NULL, NULL);

 // }}}
#ifdef MALLOC_DEBUG
  int malloc_debug(int);
  malloc_debug(2);
#endif

  (void) myclock(); // record CPU time 

  argv[0] = "mast";

 // get the command line arguments 
 // {{{
  i = 1;
  DO_STANDARD_COMMAND_LINE(1,
    NON_SWITCH(1, <motif file> <sequence file> [options] \n,
      if (i == 1) mo_source = _OPTION_;
      else if (i == 2) db_source = _OPTION_;
      else COMMAND_LINE_ERROR;
      ++i;
    );
    // as stdin can be used it is indicated by a dash, which is picked up as an empty option
    FLAG_OPTN(2, , , 
      if (i == 1) mo_source = "-";
      else if (i == 2) db_source = "-";
      else COMMAND_LINE_ERROR;
      ++i;
      );
    //OPTIONAL INPUT
    DATA_OPTN(1, bfile, <bf>, \tread background frequencies from <bf>,
      bfile = _OPTION_);
    FLAG_OPTN(1, dblist, \tthe file specified as database contains a list of databases,
      db_list = true);
    //OUTPUT OPTIONS
    DATA_OPTN(1, o, <dir>, \tdirectory to output mast results, out_dir = _OPTION_; clobber = false);
    DATA_OPTN(1, oc, <dir>, \tdirectory to output mast results with overwriting allowed, out_dir = _OPTION_; clobber = true);
    FLAG_OPTN(1, hit_list, \tprint only a list of non-overlapping hits to stdout, hit_list = true);
    //WHICH MOTIFS TO USE
    FLAG_OPTN(1, remcorr, \tremove highly correlated motifs from query,
      rem_corr = true);
    DATA_OPTN(1, m, <id>,+\tuse only motif(s) named <id> (overrides -mev), 
      rbtree_make(ids, _OPTION_, NULL));
    DATA_OPTN(1, mi, <m>,+\tuse only motif(s) numbered <m> (overrides -mev), 
      j = atoi(_OPTION_); rbtree_make(idxs, &j, NULL));
    DATA_OPTN(1, c, <count>,
      \tonly use the first <count> motifs or all motifs when <count> is zero (default: 0),
      first_motifs = atoi(_OPTION_));
    DATA_OPTN(1, mev, <mev>,\tuse only motifs with E-values less than <mev>, 
      min_ev = atof(_OPTION_));
    // Note: diagram is set to global in diagram.h
    DATA_OPTN(1, diag, <diag>, \tnominal order and spacing of motifs,
      diagram = _OPTION_);
    //DNA ONLY OPTIONS
    FLAG_OPTN(1, norc, \t\tdo not score reverse complement DNA strand, 
      stype = Norc);
    FLAG_OPTN(1, sep,
      \t\tscore reverse complement DNA strand as a separate \n\t\t\tsequence, 
      stype = Separate);
    FLAG_OPTN(1, dna, \t\ttranslate DNA sequences to protein, translate_dna = true);
    FLAG_OPTN(1, comp, \t\tadjust p-values and E-values for sequence composition, 
      use_seq_comp = true);
    //WHICH RESULTS TO PRINT
    DATA_OPTN(1, ev, <ev>,
      \tprint results for sequences with E-value < <ev>\n\t\t\t(default: 10),
      e_max = atof(_OPTION_)); 
    //APPEARANCE OF BLOCK DIAGRAMS
    DATA_OPTN(1, mt, <mt>, 
      \tshow motif matches with p-value < mt (default: 0.0001), 
      m_thresh = atof(_OPTION_)); 
    FLAG_OPTN(1, w, 
      \t\tshow weak matches (mt<p-value<mt*10) in angle brackets, weak = true);
    FLAG_OPTN(1, best, \t\tinclude only the best motif in diagrams (hit_list mode only),
      best_motifs = true);
    FLAG_OPTN(1, seqp, \t\tuse SEQUENCE p-values for motif thresholds\n\t\t\t(default: use POSITION p-values), adj_hit_pvalue = true);
    //MISCELLANEOUS
    DATA_OPTN(1, mf, <mf>, \tin results use <mf> as motif file name, mo_name = _OPTION_);
    DATA_OPTN(1, df, <df>, \tin results use <df> as database name (ignored when -dblist specified), db_name = _OPTION_);
    DATA_OPTN(1, dl, <dl>, \tin results use <dl> as link to search sequence names (ignored when -dblist specified), db_link = _OPTION_);
    DATA_OPTN(1, minseqs, <ms>, \tlower bound on number of sequences in db,
      min_seqs = atoi(_OPTION_));
    FLAG_OPTN(1, nostatus, \tdo not print progress report, status = false);
    FLAG_OPTN(1, notext, \tdo not generate text output, mast2txt = false);
    FLAG_OPTN(1, nohtml, \tdo not generate html output, html = false);
    // VERSION
    FLAG_OPTN(1, version, \tprint the version and exit, show_version = true);
    // DEBUG AND EXPERIMENTAL OPTIONS
    FLAG_OPTN(EXP, shuffle, \tshuffle columns of motifs, shuffle = true);
    FLAG_OPTN(EXP, sonly, \tuse only spacing p-values in product, sonly = true);
    FLAG_OPTN(EXP, lump, \t\tcombine spacings into one p-value, lump = true);
  );
 // }}}
  // check for version request
  if (show_version) {
    fprintf(stdout, VERSION "\n");
    exit(EXIT_SUCCESS);
  }
  // check that the two required parameters have been specified
  if (i != 3) {
    die("The meme file and sequences file are both required.\n");
  }
  
  if (strcmp(db_source, mo_source) == 0) {
    die("The sequence database and motif file have the same source.\n");
  }

  if (mo_name == NULL) {
    if (strcmp(mo_source, "-") == 0) {
      mo_name = "Motifs";
    } else {
      mo_name = mo_source;
    }
  }

#ifdef UNIX
  if (strcmp(mo_source, "-") != 0) {
    //update the last mod date to the correct value
    struct stat stbuf;
    stat(mo_source, &stbuf);
    mo_last_mod = stbuf.st_mtime;
  } else {
    mo_last_mod = time(NULL);
  }
#else
  mo_last_mod = time(NULL);
#endif

  if (!hit_list && out_dir != NULL) {
    // configure output
    if (create_output_directory(out_dir, clobber, status)) {
      // Failed to create output directory.
      exit(1);
    }
    // create "<dir>/XML_FILENAME" and open it for writing
    xml_path = make_path_to_file(out_dir, XML_FILENAME);
    mast_out = fopen(xml_path, "w");
  } else {
    mast_out = stdout;
  }

 // set e_max to BIG if printing hit-list 
  if (hit_list) e_max = BIG;

 // set maximum p-value for weak hits 
  if (weak) {
    w_thresh = m_thresh * 10.0; // 10 times less likely 
  } else {
    w_thresh = m_thresh; // no weak threshold 
  }

  if (translate_dna) {
    // create the DNA to protein translator
    xlate = xlate_dna2protein();
  }

  // get the motifs
  los = get_motifs(mo_source, first_motifs, min_ev, ids, idxs, xlate,
      bfile, stype, MAST_RANGE, shuffle, // inputs
      &alph, &bg_order, &bgfreqs, &file_count, &used_count); // outputs

  // parse the ordering and spacing diagram (from globals in diagram.h)
  process_diagram(file_count, used_count, los);

  // get list of motifs that should be removed 
  nbad = mark_correlated_motifs(MAXCORR, used_count, los);

  // make a copy of all motifs in file order, used for printing 
  all_los = mm_malloc(sizeof(LO*) * used_count);
  for (i = 0; i < used_count; i++) all_los[i] = los[i];

  // remove highly correlated motifs from query 
  if (rem_corr && nbad) {
    for (i = 0, j = 0; i < used_count; i++) {
      if (!los[i]->is_bad) {
        los[j++] = los[i];
      }
    }
    used_count -= nbad;
  }

  // get the sequence alphabet
  seq_alph = xlate != NULL ? xlate_src_alph(xlate) : alph;

  // Check that we can handle strands as requested
  if (!alph_has_complement(seq_alph)) { // protein database 
    if (stype == Separate || stype == Norc) {
      die("You may not specify -sep or -norc with a unstranded database.\n");
    }
    stype = Unstranded;
  } // database type 

  // calculate p-values of all integer score values in range [0...w*MAST_RANGE]
  pv = mm_malloc(sizeof(double*) * used_count);
  for (i = 0; i < used_count; i++) {
    pv[i] = calc_pssm_cdf(los[i]->w, los[i]->alen,
        MAST_RANGE, los[i]->logodds, bgfreqs);
    if (!pv[i]) {
      error("There is something wrong with motif %s\n", los[i]->meme_name);
    }
  }
  exit_on_error();

  databases = init_databases(db_list, seq_alph, db_source, db_name, db_link);

  // Create and print a hit list and exit if requested. 
  if (hit_list) {
    for (i = 0; i < arraylst_size(databases); ++i) {
      DATABASE_T *db = (DATABASE_T*)arraylst_get(i, databases);
      print_hit_list(mast_out, alph, xlate, db, los, used_count, stype, best_motifs, pv,
        m_thresh, w_thresh, status);
    }
    // output arguments 
    fprintf(mast_out, "# mast");
    for (i = 1; i < argc; ++i) fprintf(mast_out, " %s", argv[i]);
    fprintf(mast_out, "\n");
    return 0; // all done! 
  }

  // get the scores and p-values for all sequences in the database
  ARRAYLST_T *sequences = arraylst_create();
  ARRAYLST_T *hits = arraylst_create();
  for (i =  0; i < arraylst_size(databases); ++i) {
    DATABASE_T *db = (DATABASE_T*)arraylst_get(i, databases);
    get_scores(alph, xlate, stype, db, los, used_count, 
      MAST_RANGE, pv, sonly, lump, use_seq_comp, e_max,
      status, min_seqs, &nseqs, &residues, 
      sequences, hits);
  }

  // bail if no sequences were read succesfully
  if (nseqs == 0) {
    die("Quitting due to errors or empty database.\n"); 
  }

  //sort by score
  arraylst_qsort(score_asc, hits);
  //remove anything with an evalue worse than the threshold
  for (i = arraylst_size(hits)-1; i >= 0; --i) {
    STRAND_T *st = arraylst_get(i, hits);
    double evalue = st->Pvalue * nseqs;
    if (evalue <= e_max) break;
  }
  if (++i < arraylst_size(hits)) {//TODO FIXME check if the hits are freed somewhere
    arraylst_remove_range(i, arraylst_size(hits) - i, NULL, hits);
  }

  //output
  output_mast_xml(mast_out, alph, xlate, 
      use_seq_comp, bfile, bgfreqs, 
      rem_corr, MAXCORR, 
      used_count, nbad, los, all_los, 
      mo_source, mo_name, mo_last_mod, 
      norder, order, space,
      nseqs, databases, hits, 
      argc, argv, stype, e_max, 
      adj_hit_pvalue, m_thresh, w_thresh);


  // finish xml output
  if (mast_out != stdout) fclose(mast_out);

  // finish status report
  if (status) fprintf(stderr, "\n");

  //cleanup
  for (i = 0; i < arraylst_size(sequences); ++i) {
    SSEQ_T *sseq = (SSEQ_T*)arraylst_get(i, sequences);
    sseq_destroy(sseq, used_count);
  }
  arraylst_destroy(NULL, sequences);
  for (i = 0; i < arraylst_size(databases); ++i) {
    DATABASE_T *db = (DATABASE_T*)arraylst_get(i, databases);
    alph_release(db->alph);
    myfree(db->source);
    myfree(db->name);
    myfree(db->link);
    if (db->save) fclose(db->save);
    if (db->file != stdin) fclose(db->file);
    myfree(db);
  }
  arraylst_destroy(NULL, databases);
  for (i = 0; i < (used_count + nbad); i++) {
    destroy_log_odds(all_los[i]);
  }
  free(all_los);
  free(los); // subset of all_los so no need to free contents
  rbtree_destroy(ids);
  rbtree_destroy(idxs);
  arraylst_destroy(NULL, hits);
  free_array(bgfreqs);
  if (xlate) xlate_destroy(xlate);
  for (i = 0; i < used_count; i++) free(pv[i]);
  free(pv);
  alph_release(alph);

  //output alternate formats
  if (xml_path && html) {
    char *stylesheet_path, *html_path;
    stylesheet_path = make_path_to_file(get_meme_etc_dir(), HTML_STYLESHEET);
    html_path = make_path_to_file(out_dir, HTML_FILENAME);
    if (file_exists(stylesheet_path)) {
      print_xml_filename_to_filename_using_stylesheet(
          xml_path, // path to XML input file IN 
          stylesheet_path, // path to MAST XSL stylesheet IN 
          html_path // path to HTML output file IN 
          );
    } else {
      if (verbosity >= NORMAL_VERBOSE) 
        fprintf(stderr, "Warning: could not find the stylesheet \"%s\" required for transformation of xml to html. Have you installed %s correctly?\n", 
          stylesheet_path, program_name);
    }
    myfree(stylesheet_path);
    myfree(html_path);
  }
  if (xml_path && mast2txt) {
    char *mast2txt_path, *txt_path;
    mast2txt_path = make_path_to_file(BIN_DIR, MAST2TXT_FILENAME);
    txt_path = make_path_to_file(out_dir, TXT_FILENAME);
    if (file_exists(mast2txt_path)) {
      char *cmd;
      int len;
      len = strlen(mast2txt_path) + strlen(xml_path) + strlen(txt_path) + 9;
      cmd = mm_malloc(sizeof(char) * len);
      snprintf(cmd, len, "\"%s\" \"%s\" \"%s\"", mast2txt_path, xml_path, txt_path);
      if (system(cmd)) {
        fprintf(stderr, "Warning: program mast2txt failed to run.\n");
      }
      myfree(cmd);
    } else {
      if (verbosity >= NORMAL_VERBOSE) 
        fprintf(stderr, "Warning: could not find the program \"%s\" required for transformation of xml to txt. Have you installed %s correctly?\n", 
          mast2txt_path, program_name);
    }
    myfree(mast2txt_path);
    myfree(txt_path);
  }

  myfree(xml_path);
  return 0;
} // main 

