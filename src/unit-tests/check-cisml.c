/****************************************************************************
 * FILE: check-cisml.c
 * AUTHOR: William Stafford Noble, Charles E. Grant
 * CREATE DATE: 01/10/2008
 * PROJECT: MEME
 * DESCRIPTION: Test CisML related code.
 * COPYRIGHT: 2008, UW
 ****************************************************************************/
#define DEFINE_GLOBALS
#include <math.h>
#include <stdio.h>
#include "check-cisml.h"
#include "../cisml.h"
#include "../hash_alph.h"

/*******************************************************************
 * This functions tests the functions related to the cisml pattern
 * data structure.
 ********************************************************************/
START_TEST(test_multi_pattern) {

  // Test allocation and default state.
  MULTI_PATTERN_T *multi_pattern = allocate_multi_pattern();
  fail_if(multi_pattern == NULL);
  BOOLEAN_T has_pvalue = has_multi_pattern_pvalue(multi_pattern);
  fail_if(has_pvalue != FALSE);
  BOOLEAN_T has_score = has_multi_pattern_score(multi_pattern);
  fail_if(has_score != FALSE);
  int num_patterns = get_multi_pattern_num_patterns(multi_pattern);
  fail_if(num_patterns != 0);
  PATTERN_T **patterns = get_multi_pattern_patterns(multi_pattern);
  fail_if(patterns != NULL);

  // Test round trip for multi_pattern.pvalue
  set_multi_pattern_pvalue(multi_pattern, 0.95);
  has_pvalue = has_multi_pattern_pvalue(multi_pattern);
  fail_if(has_pvalue != TRUE);
  double pvalue = get_multi_pattern_pvalue(multi_pattern);
  fail_if(pvalue != 0.95);
  clear_multi_pattern_pvalue(multi_pattern);
  has_pvalue = has_multi_pattern_pvalue(multi_pattern);
  fail_if(has_pvalue != FALSE);

  // Test round trip for multi_pattern.score
  set_multi_pattern_score(multi_pattern, 0.15);
  has_score = has_multi_pattern_score(multi_pattern);
  fail_if(has_score != TRUE);
  double score = get_multi_pattern_score(multi_pattern);
  fail_if(score != 0.15);
  clear_multi_pattern_score(multi_pattern);
  has_score = has_multi_pattern_score(multi_pattern);
  fail_if(has_score != FALSE);

  // Test adding patterns to multi_pattern
  PATTERN_T *pattern = 
    allocate_pattern("1st pattern accession", "1st pattern name");
  add_multi_pattern_pattern(multi_pattern, pattern);
  num_patterns = get_multi_pattern_num_patterns(multi_pattern);
  fail_if(num_patterns != 1);
  pattern = 
    allocate_pattern("2nd pattern accession", "2nd pattern name");
  add_multi_pattern_pattern(multi_pattern, pattern);
  num_patterns = get_multi_pattern_num_patterns(multi_pattern);
  fail_if(num_patterns != 2);
  patterns = get_multi_pattern_patterns(multi_pattern);
  char *accession = get_pattern_accession(patterns[0]);
  fail_if(strcmp(accession, "1st pattern accession") != 0);
  char *name = get_pattern_name(patterns[0]);
  fail_if(strcmp(name, "1st pattern name") != 0);
  accession = get_pattern_accession(patterns[1]);
  fail_if(strcmp(accession, "2nd pattern accession") != 0);
  name = get_pattern_name(patterns[1]);
  fail_if(strcmp(name, "2nd pattern name") != 0);

  // Test freeing of multi_pattern structure
  free_multi_pattern(multi_pattern);

}
END_TEST

/*******************************************************************
 * This functions tests the functions related to the cisml pattern
 * data structure.
 ********************************************************************/
START_TEST(test_pattern) {

  // Test allocation and default state.
  PATTERN_T *pattern = allocate_pattern("pattern accession", "pattern name");
  fail_if(pattern == NULL);
  char *accession = get_pattern_accession(pattern);
  fail_if(strcmp(accession, "pattern accession") != 0);
  char *name = get_pattern_name(pattern);
  fail_if(strcmp(name, "pattern name") != 0);
  BOOLEAN_T has_pvalue = has_pattern_pvalue(pattern);
  fail_if(has_pvalue != FALSE);
  BOOLEAN_T has_score = has_pattern_score(pattern);
  fail_if(has_score != FALSE);
  char *db = get_pattern_db(pattern);
  fail_if(db != NULL);
  char *lsid = get_pattern_lsid(pattern);
  fail_if(lsid != NULL);
  int num_sequences = get_pattern_num_scanned_sequences(pattern);
  fail_if(num_sequences != 0);
  SCANNED_SEQUENCE_T **sequences = get_pattern_scanned_sequences(pattern);
  fail_if(sequences != NULL);

  // Test round trip for pattern_pvalue
  set_pattern_pvalue(pattern, 0.25);
  has_pvalue = has_pattern_pvalue(pattern);
  fail_if(has_pvalue != TRUE);
  double pvalue = get_pattern_pvalue(pattern);
  fail_if(pvalue != 0.25);
  clear_pattern_pvalue(pattern);
  has_pvalue = has_pattern_pvalue(pattern);
  fail_if(has_pvalue != FALSE);

  // Test round trip for pattern_score
  set_pattern_score(pattern, 0.5);
  has_score = has_pattern_score(pattern);
  fail_if(has_score != TRUE);
  double score = get_pattern_score(pattern);
  fail_if(score != 0.5);
  clear_pattern_score(pattern);
  has_score = has_pattern_score(pattern);
  fail_if(has_score != FALSE);

  // Test round trip for db
  set_pattern_db(pattern, "pattern db");
  db = get_pattern_db(pattern);
  fail_if(strcmp(db, "pattern db") != 0);
  set_pattern_db(pattern, NULL);
  db = get_pattern_db(pattern);
  fail_if(db != NULL);

  // Test round trip for lsid
  set_pattern_lsid(pattern, "pattern lsid");
  lsid = get_pattern_lsid(pattern);
  fail_if(strcmp(lsid, "pattern lsid") != 0);
  set_pattern_lsid(pattern, NULL);
  lsid = get_pattern_lsid(pattern);
  fail_if(lsid != NULL);

  // Test adding scanned_sequences to pattern
  SCANNED_SEQUENCE_T *sequence = 
    allocate_scanned_sequence(
      "scanned sequence accession 1", 
      "scanned sequence name 1",
      pattern
    );
  num_sequences = get_pattern_num_scanned_sequences(pattern);
  fail_if(num_sequences != 1);
  sequence = 
    allocate_scanned_sequence(
      "scanned sequence accession 2", 
      "scanned sequence name 2",
      pattern
    );
  num_sequences = get_pattern_num_scanned_sequences(pattern);
  fail_if(num_sequences != 2);
  sequences = get_pattern_scanned_sequences(pattern);
  name = get_scanned_sequence_name(sequences[0]);
  fail_if(strcmp(name, "scanned sequence name 1") != 0);
  name = get_scanned_sequence_name(sequences[1]);
  fail_if(strcmp(name, "scanned sequence name 2") != 0);

  // Test freeing of pattern pattern structure
  free_pattern(pattern);

}
END_TEST

/*******************************************************************
 * This functions tests the functions related to the cisml scanned_sequence
 * data structure.
 ********************************************************************/
START_TEST(test_scanned_sequence) {

  char *dummy_sequence = "ATTCAGTTAG";

  // Test allocation and default state.
  PATTERN_T *pattern = allocate_pattern("pattern accession", "pattern name");
  fail_if(pattern == NULL);
  SCANNED_SEQUENCE_T *scanned_sequence = 
    allocate_scanned_sequence(
      "scanned sequence accession", 
      "scanned sequence name",
      pattern
    );
  fail_if(scanned_sequence == NULL);
  char *name = get_scanned_sequence_name(scanned_sequence);
  fail_if(strcmp(name, "scanned sequence name") != 0);
  char *accession = get_scanned_sequence_accession(scanned_sequence);
  fail_if(strcmp(accession, "scanned sequence accession") != 0);
  BOOLEAN_T has_pvalue = has_scanned_sequence_pvalue(scanned_sequence);
  fail_if(has_pvalue != FALSE);
  BOOLEAN_T has_score = has_scanned_sequence_score(scanned_sequence);
  fail_if(has_score != FALSE);
  BOOLEAN_T has_length = has_scanned_sequence_length(scanned_sequence);
  fail_if(has_length != FALSE);
  char *db = get_scanned_sequence_db(scanned_sequence);
  fail_if(db != NULL);
  char *lsid = get_scanned_sequence_lsid(scanned_sequence);
  fail_if(lsid != NULL);
  int num_elements = 
    get_scanned_sequence_num_matched_elements(scanned_sequence);
  fail_if(num_elements != 0);
  MATCHED_ELEMENT_T **elements =
    get_scanned_sequence_matched_elements(scanned_sequence);
  fail_if(elements != NULL);

  // Test round trip for scanned_sequence pvalue
  set_scanned_sequence_pvalue(scanned_sequence, 0.25);
  has_pvalue = has_scanned_sequence_pvalue(scanned_sequence);
  fail_if(has_pvalue != TRUE);
  double pvalue = get_scanned_sequence_pvalue(scanned_sequence);
  fail_if(pvalue != 0.25);
  clear_scanned_sequence_pvalue(scanned_sequence);
  has_pvalue = has_scanned_sequence_pvalue(scanned_sequence);
  fail_if(has_pvalue != FALSE);

  // Test round trip for scanned_sequence score
  set_scanned_sequence_score(scanned_sequence, 0.75);
  has_score = has_scanned_sequence_score(scanned_sequence);
  fail_if(has_score != TRUE);
  double score = get_scanned_sequence_score(scanned_sequence);
  fail_if(score != 0.75);
  clear_scanned_sequence_score(scanned_sequence);
  has_score = has_scanned_sequence_score(scanned_sequence);
  fail_if(has_score != FALSE);

  // Test round trip for scanned_sequence length
  set_scanned_sequence_length(scanned_sequence, 5);
  has_length = has_scanned_sequence_length(scanned_sequence);
  fail_if(has_length != TRUE);
  double length = get_scanned_sequence_length(scanned_sequence);
  fail_if(length != 5);
  clear_scanned_sequence_length(scanned_sequence);
  has_length = has_scanned_sequence_length(scanned_sequence);
  fail_if(has_length != FALSE);

  // Test round trip for scanned_sequence db
  set_scanned_sequence_db(scanned_sequence, "scanned sequence db");
  db = get_scanned_sequence_db(scanned_sequence);
  fail_if(strcmp(db, "scanned sequence db") != 0);
  set_scanned_sequence_db(scanned_sequence, NULL);
  db = get_scanned_sequence_db(scanned_sequence);
  fail_if(db != NULL);

  // Test round trip for scanned_sequence lsid
  set_scanned_sequence_lsid(scanned_sequence, "scanned sequence lsid");
  lsid = get_scanned_sequence_lsid(scanned_sequence);
  fail_if(strcmp(lsid, "scanned sequence lsid") != 0);
  set_scanned_sequence_lsid(scanned_sequence, NULL);
  lsid = get_scanned_sequence_lsid(scanned_sequence);
  fail_if(lsid != NULL);

  // Test adding matched_elements to scanned_sequence
  /* FIXME This block of tests disabled while finishing modifications to 
   * Cisml memory handling*/
  MATCHED_ELEMENT_T *element = 
    allocate_matched_element(44, 55, scanned_sequence);
  set_matched_element_sequence(element, dummy_sequence);
  add_scanned_sequence_matched_element(scanned_sequence, element);
  num_elements = get_scanned_sequence_num_matched_elements(scanned_sequence);
  fail_if(num_elements != 1);
  element = allocate_matched_element(66, 77, scanned_sequence);
  set_matched_element_sequence(element, dummy_sequence);
  add_scanned_sequence_matched_element(scanned_sequence, element);
  // Try a matched element from the reverse strand - indicated by start > stop
  element = allocate_matched_element(33, 22, scanned_sequence);
  set_matched_element_sequence(element, dummy_sequence);
  add_scanned_sequence_matched_element(scanned_sequence, element);
  num_elements = get_scanned_sequence_num_matched_elements(scanned_sequence);
  fail_if(num_elements != 3);
  elements = get_scanned_sequence_matched_elements(scanned_sequence);
  int start = get_matched_element_start(elements[0]);
  fail_if(start != 44);
  int stop = get_matched_element_stop(elements[0]);
  fail_if(stop != 55);
  const char *seq = get_matched_element_sequence(elements[0]);
  fail_if(strcmp(seq, dummy_sequence) != 0);
  start = get_matched_element_start(elements[1]);
  fail_if(start != 66);
  stop = get_matched_element_stop(elements[1]);
  fail_if(stop != 77);
  seq = get_matched_element_sequence(elements[1]);
  fail_if(strcmp(seq, dummy_sequence) != 0);
  start = get_matched_element_start(elements[2]);
  fail_if(start != 33);
  stop = get_matched_element_stop(elements[2]);
  fail_if(stop != 22);
  seq = get_matched_element_sequence(elements[2]);
  fail_if(strcmp(seq, dummy_sequence) != 0);

  // Test freeing of cisml scanned_sequence structure
  // free_scanned_sequence(scanned_sequence);
  free_pattern(pattern);

}
END_TEST

/*******************************************************************
 * This functions tests the functions related to the cisml matched
 * element data structure.
 ********************************************************************/
START_TEST(test_matched_element) {

  // Test allocation and default state.
  PATTERN_T *pattern = allocate_pattern("pattern accession", "pattern name");
  fail_if(pattern == NULL);
  SCANNED_SEQUENCE_T *scanned_sequence = 
    allocate_scanned_sequence(
      "scanned sequence accession", 
      "scanned sequence name",
      pattern
    );
  fail_if(scanned_sequence == NULL);
  char *raw_seq = malloc(5 * sizeof(char));
  raw_seq[0] = 'A';
  raw_seq[1] = 'C';
  raw_seq[2] = 'G';
  raw_seq[3] = 'T';
  raw_seq[4] = 0;
  MATCHED_ELEMENT_T *element = 
    allocate_matched_element(1, 4, scanned_sequence);
  set_matched_element_sequence(element, raw_seq);
  fail_if(element == NULL);
  int start = get_matched_element_start(element);
  fail_if(start != 1);
  int stop = get_matched_element_stop(element);
  fail_if(stop != 4);
  BOOLEAN_T has_score = has_matched_element_score(element);
  fail_if(has_score != FALSE);
  BOOLEAN_T has_pvalue = has_matched_element_pvalue(element);
  fail_if(has_pvalue != FALSE);
  char *clusterid = get_matched_element_clusterid(element);
  fail_if(clusterid != NULL);
  const char *sequence = get_matched_element_sequence(element);
  fail_if(strcmp(sequence, "ACGT") != 0);

  // Test round trip for matched_element.pvalue
  set_matched_element_pvalue(element, 0.85);
  has_pvalue = has_matched_element_pvalue(element);
  fail_if(has_pvalue != TRUE);
  double pvalue = get_matched_element_pvalue(element);
  fail_if(pvalue != 0.85);

  // Test round trip for matched_element.score
  set_matched_element_score(element, 1.85);
  has_score = has_matched_element_score(element);
  fail_if(has_score != TRUE);
  double score = get_matched_element_score(element);
  fail_if(score != 1.85);

  // Test round trip for matched_element.clusterid
  set_matched_element_clusterid(element, "matched_element clusterid");
  clusterid = get_matched_element_clusterid(element);
  fail_if(strcmp(clusterid, "matched_element clusterid") != 0);
  set_matched_element_clusterid(element, NULL);
  clusterid = get_matched_element_clusterid(element);
  fail_if(clusterid != NULL);

  // Test freeing of matched_element matched_element structure
  // free_matched_element(element);
  // free_scanned_sequence(scanned_sequence);
  free_pattern(pattern);

}
END_TEST

/*******************************************************************
 * This functions tests the functions related to the cisml 
 * data structure.
 ********************************************************************/
START_TEST(test_cisml) {

  // Test allocation and default state.
  CISML_T *cisml = 
    allocate_cisml("program name", "pattern file", "sequence file");
  fail_if(cisml == NULL);
  char *program_name = get_cisml_program_name(cisml);
  fail_if(strcmp(program_name, "program name") != 0);
  char *pattern_file = get_cisml_pattern_file(cisml);
  fail_if(strcmp(pattern_file, "pattern file") != 0);
  char *sequence_file = get_cisml_sequence_file(cisml);
  fail_if(strcmp(sequence_file, "sequence file") != 0);
  char *background_file = get_cisml_background_file(cisml);
  fail_if(background_file != NULL);
  BOOLEAN_T has_pattern_pvalue_cutoff = has_cisml_pattern_pvalue_cutoff(cisml);
  fail_if(has_pattern_pvalue_cutoff != FALSE);
  BOOLEAN_T has_sequence_pvalue_cutoff = 
    has_cisml_sequence_pvalue_cutoff(cisml);
  fail_if(has_sequence_pvalue_cutoff != FALSE);
  BOOLEAN_T has_site_pvalue_cutoff = has_cisml_site_pvalue_cutoff(cisml);
  fail_if(has_site_pvalue_cutoff != FALSE);
  char *sequence_filter = get_cisml_sequence_filter(cisml);
  fail_if(sequence_filter != NULL);
  int num_multi_patterns = get_cisml_num_multi_patterns(cisml);
  fail_if(num_multi_patterns != 0);
  MULTI_PATTERN_T **multi_patterns = get_cisml_multi_patterns(cisml);
  fail_if(multi_patterns != NULL);
  int num_patterns = get_cisml_num_patterns(cisml);
  fail_if(num_patterns != 0);
  PATTERN_T **patterns = get_cisml_patterns(cisml);
  fail_if(patterns != NULL);

  // Test round trip for background_file
  set_cisml_background_file(cisml, "background file");
  background_file = get_cisml_background_file(cisml);
  fail_if(strcmp(background_file, "background file") != 0);
  set_cisml_background_file(cisml, NULL);
  background_file = get_cisml_background_file(cisml);
  fail_if(background_file != NULL);

  // Test round trip for pattern_pvalue_cutoff
  set_cisml_pattern_pvalue_cutoff(cisml, 0.25);
  has_pattern_pvalue_cutoff = has_cisml_pattern_pvalue_cutoff(cisml);
  fail_if(has_pattern_pvalue_cutoff != TRUE);
  double pattern_pvalue_cutoff = get_cisml_pattern_pvalue_cutoff(cisml);
  fail_if( (pattern_pvalue_cutoff) != 0.25);
  clear_cisml_pattern_pvalue_cutoff(cisml);
  has_pattern_pvalue_cutoff = has_cisml_pattern_pvalue_cutoff(cisml);
  fail_if(has_pattern_pvalue_cutoff != FALSE);

  // Test round trip for sequence_pvalue_cutoff
  set_cisml_sequence_pvalue_cutoff(cisml, 0.5);
  has_sequence_pvalue_cutoff = has_cisml_sequence_pvalue_cutoff(cisml);
  fail_if(has_sequence_pvalue_cutoff != TRUE);
  double sequence_pvalue_cutoff = get_cisml_sequence_pvalue_cutoff(cisml);
  fail_if( (sequence_pvalue_cutoff) != 0.5);
  clear_cisml_sequence_pvalue_cutoff(cisml);
  has_sequence_pvalue_cutoff = has_cisml_sequence_pvalue_cutoff(cisml);
  fail_if(has_sequence_pvalue_cutoff != FALSE);

  // Test round trip for site_pvalue_cutoff
  set_cisml_site_pvalue_cutoff(cisml, 0.75);
  has_site_pvalue_cutoff = has_cisml_site_pvalue_cutoff(cisml);
  fail_if(has_site_pvalue_cutoff != TRUE);
  double site_pvalue_cutoff = get_cisml_site_pvalue_cutoff(cisml);
  fail_if( (site_pvalue_cutoff) != 0.75);
  clear_cisml_site_pvalue_cutoff(cisml);
  has_site_pvalue_cutoff = has_cisml_site_pvalue_cutoff(cisml);
  fail_if(has_site_pvalue_cutoff != FALSE);

  // Test round trip for sequence_filter
  set_cisml_sequence_filter(cisml, "sequence filter");
  sequence_filter = get_cisml_sequence_filter(cisml);
  fail_if(strcmp(sequence_filter, "sequence filter") != 0);
  set_cisml_sequence_filter(cisml, NULL);
  sequence_filter = get_cisml_sequence_filter(cisml);
  fail_if(sequence_filter != NULL);

  // Test adding patterns to cisml
  PATTERN_T *pattern = 
    allocate_pattern("1st pattern accession", "1st pattern name");
  add_cisml_pattern(cisml, pattern);
  num_patterns = get_cisml_num_patterns(cisml);
  fail_if(num_patterns != 1);
  pattern = 
    allocate_pattern("2nd pattern accession", "2nd pattern name");
  add_cisml_pattern(cisml, pattern);
  num_patterns = get_cisml_num_patterns(cisml);
  fail_if(num_patterns != 2);
  patterns = get_cisml_patterns(cisml);
  char *accession = get_pattern_accession(patterns[0]);
  fail_if(strcmp(accession, "1st pattern accession") != 0);
  char *name = get_pattern_name(patterns[0]);
  fail_if(strcmp(name, "1st pattern name") != 0);
  accession = get_pattern_accession(patterns[1]);
  fail_if(strcmp(accession, "2nd pattern accession") != 0);
  name = get_pattern_name(patterns[1]);
  fail_if(strcmp(name, "2nd pattern name") != 0);

  // Test adding multi_patterns to cisml
  MULTI_PATTERN_T *multi_pattern = allocate_multi_pattern();
  set_multi_pattern_score(multi_pattern, 10.0);
  set_multi_pattern_pvalue(multi_pattern, 0.1);
  add_cisml_multi_pattern(cisml, multi_pattern);
  num_multi_patterns = get_cisml_num_multi_patterns(cisml);
  fail_if(num_multi_patterns != 1);
  multi_pattern = allocate_multi_pattern();
  set_multi_pattern_score(multi_pattern, 20.0);
  set_multi_pattern_pvalue(multi_pattern, 0.2);
  add_cisml_multi_pattern(cisml, multi_pattern);
  num_multi_patterns = get_cisml_num_multi_patterns(cisml);
  fail_if(num_multi_patterns != 2);
  multi_patterns = get_cisml_multi_patterns(cisml);
  double score = get_multi_pattern_score(multi_patterns[0]);
  double pvalue = get_multi_pattern_pvalue(multi_patterns[0]);
  fail_if(score !=  10.0);
  fail_if(pvalue !=  0.1);
  score = get_multi_pattern_score(multi_patterns[1]);
  pvalue = get_multi_pattern_pvalue(multi_patterns[1]);
  fail_if(score !=  20.0);
  fail_if(pvalue !=  0.2);

  // Test freeing of cisml structure
  free_cisml(cisml);

}
END_TEST

/*******************************************************************
 * This functions tests the functions related to reading and
 * writing cisml files 
 ********************************************************************/
START_TEST(test_cisml_readwrite) {

  const double known_pvalue = 1e-6L;
  const double known_qvalue = 1e-3L;
  const double tolerence = 1e-10L;
	const char* location = "../../tests/common/tmp_cisml_single.xml";

	// Test allocation and default state.
  CISML_T *cisml = allocate_cisml("program name", "pattern file", "sequence file");
  fail_if(cisml == NULL);
  
  set_cisml_pattern_pvalue_cutoff(cisml, 1.0);
  set_cisml_sequence_pvalue_cutoff(cisml, 0.1);
  set_cisml_site_pvalue_cutoff(cisml, 0.001);
  
  int i,j,k;
  int numPatterns = 2;
  int numSequences = 3;
  int numMatches = 4;
  for (i=0;i<numPatterns;++i) {
    char name[50];
    char accession[50];
    char db[50];
    char lsid[50];
    // Create cisml pattern and add to cisml record
    sprintf(accession,"accession %d",i);
    sprintf(name,"name %d",i);
    sprintf(db,"db %d",i);
    sprintf(lsid,"lsid %d",i);
    PATTERN_T *pattern = allocate_pattern(accession, name);
    set_pattern_db(pattern, db);
    set_pattern_score(pattern, i);
    set_pattern_pvalue(pattern, i);
    set_pattern_lsid(pattern, lsid);
    add_cisml_pattern(cisml, pattern);
    
    for (j=0;j<numSequences;++j){
      char sname[50];
      char saccession[50];
      char sdb[50];
      char slsid[50];
      sprintf(saccession,"accession %d",j);
      sprintf(sname,"name %d",j);
      sprintf(sdb,"db %d",j);
      sprintf(slsid,"lsid %d",j);
            
      SCANNED_SEQUENCE_T *scanned_seq = 
        allocate_scanned_sequence(saccession, sname, pattern);
      set_scanned_sequence_length(scanned_seq, j);
      set_scanned_sequence_score(scanned_seq,(i*j));
      set_scanned_sequence_pvalue(scanned_seq,(i*j+1));
      set_scanned_sequence_db(scanned_seq, sdb);
      set_scanned_sequence_lsid(scanned_seq, slsid);
      
      for (k=0;k<numMatches;++k){
        char sequence[50];
        char cluster[50];
        sprintf(sequence,"sequence %d",k);
        sprintf(cluster,"cluster %d",k);
                
        MATCHED_ELEMENT_T *element = allocate_matched_element(k, k+10, scanned_seq);
        set_matched_element_score(element, (i*j*k));
        set_matched_element_pvalue(element, known_pvalue);
        // FIXME CEG mem:qvalue incompatible with DTD
        //set_matched_element_qvalue(element, known_qvalue);
        set_matched_element_clusterid(element,cluster);
        fail_if(add_pattern_matched_element(pattern, element) != TRUE);
        set_matched_element_sequence(element, "ACGT");
      }
    }
    set_pattern_is_complete(pattern);
  }
  
  FILE *fp ;
  fail_if((fp = fopen (location, "w" )) == NULL);
  print_cisml(
    fp, 
    cisml, 
    TRUE, /* Don't print header */
    NULL,  /* No stylesheet used */ 
    FALSE   /* Print namespace */
  );
  fail_if(fclose(fp));
  free_cisml(cisml);
  
  // load file and check for identity
  cisml = NULL;
  // test read in function
  cisml = read_cisml(location);
  fail_if(cisml ==  NULL);
  
  char *program_name = get_cisml_program_name(cisml);
  fail_if(strcmp(program_name, "program name") != 0);
  char *pattern_file = get_cisml_pattern_file(cisml);
  fail_if(strcmp(pattern_file, "pattern file") != 0);
  char *sequence_file = get_cisml_sequence_file(cisml);
  fail_if(strcmp(sequence_file, "sequence file") != 0);
  char *background_file = get_cisml_background_file(cisml);
  fail_if(background_file != NULL);
  char *sequence_filter = get_cisml_sequence_filter(cisml);
  fail_if(sequence_filter != NULL);
  
  // test cutoffs
  BOOLEAN_T has_pattern_pvalue_cutoff = has_cisml_pattern_pvalue_cutoff(cisml);
  fail_if(has_pattern_pvalue_cutoff != TRUE);
  double pattern_pvalue_cutoff = get_cisml_pattern_pvalue_cutoff(cisml);
  fail_if( (pattern_pvalue_cutoff) != 1.0);
  BOOLEAN_T has_sequence_pvalue_cutoff = has_cisml_sequence_pvalue_cutoff(cisml);
  fail_if(has_sequence_pvalue_cutoff != TRUE);
  double sequence_pvalue_cutoff = get_cisml_sequence_pvalue_cutoff(cisml);
  fail_if( (sequence_pvalue_cutoff) != 1.1);
  BOOLEAN_T has_site_pvalue_cutoff = has_cisml_site_pvalue_cutoff(cisml);
  fail_if(has_site_pvalue_cutoff != TRUE);
  double site_pvalue_cutoff = get_cisml_site_pvalue_cutoff(cisml);
  fail_if( (site_pvalue_cutoff) != 1.2);
  
  int num_multi_patterns = get_cisml_num_multi_patterns(cisml);
  fail_if(num_multi_patterns != 0);
  MULTI_PATTERN_T **multi_patterns = get_cisml_multi_patterns(cisml);
  fail_if(multi_patterns != NULL);
  int num_patterns = get_cisml_num_patterns(cisml);
  fail_if(num_patterns != numPatterns);
  PATTERN_T **patterns = get_cisml_patterns(cisml);
  fail_if(patterns == NULL);
  for (i=0; i<num_patterns; ++i) {
    char name[50];
    char accession[50];
    char db[50];
    char lsid[50];
    sprintf(accession,"accession %d",i);
    sprintf(name,"name %d",i);
    sprintf(db,"db %d",i);
    sprintf(lsid,"lsid %d",i);
    char *r_accession = get_pattern_accession(patterns[i]);
    fail_if(strcmp(r_accession, accession) != 0);
    char *r_name = get_pattern_name(patterns[i]);
    fail_if(strcmp(r_name, name) != 0);
    double r_score = get_pattern_score(patterns[i]);
    fail_if(r_score != i);
    double r_pvalue = get_pattern_pvalue(patterns[i]);
    fail_if(r_pvalue != i);
    char* r_db = get_pattern_db(patterns[i]);
    fail_if(strcmp(r_db, db) != 0);
    char* r_lsid = get_pattern_lsid(patterns[i]);
    fail_if(strcmp(r_lsid, lsid) != 0);
    
    // Test sequences
    int num_sequences = get_pattern_num_scanned_sequences(patterns[i]);
    fail_if(num_sequences != numSequences);
    SCANNED_SEQUENCE_T ** sequences = get_pattern_scanned_sequences(patterns[i]);
    fail_if(sequences == NULL);     
    for (j=0;j<num_sequences;++j) {

      char sname[50];
      char saccession[50];
      char sdb[50];
      char slsid[50];
      sprintf(saccession,"accession %d",j);
      sprintf(sname,"name %d",j);
      sprintf(sdb,"db %d",j);
      sprintf(slsid,"lsid %d",j);
    
      r_accession = get_scanned_sequence_accession(sequences[j]);
      fail_if(strcmp(r_accession, saccession) != 0);
      r_name = get_scanned_sequence_name(sequences[j]);
      fail_if(strcmp(r_name, sname) != 0);
      r_score = get_scanned_sequence_score(sequences[j]);
      fail_if(r_score != i*j);
      r_pvalue = get_scanned_sequence_pvalue(sequences[j]);
      fail_if(r_pvalue != i*j+1);
      int r_length = get_scanned_sequence_length(sequences[j]);
      fail_if(r_length != j);
      r_db = get_scanned_sequence_db(sequences[j]);
      fail_if(strcmp(r_db, sdb) != 0);
      r_lsid = get_scanned_sequence_lsid(sequences[j]);
      fail_if(strcmp(r_lsid, slsid) != 0);
      
      // test matches
      int num_matches = get_scanned_sequence_num_matched_elements(sequences[j]);
      fail_if(num_matches != numMatches);
      MATCHED_ELEMENT_T ** matches = get_scanned_sequence_matched_elements(sequences[j]);
      fail_if(matches == NULL);
      for (k=0;k<num_matches;++k) {
        char sequence[50];
        char cluster[50];
        sprintf(sequence,"ACGT");
        sprintf(cluster,"cluster %d",k);
        
        int start = get_matched_element_start(matches[k]);
        fail_if(start != k);
        int stop = get_matched_element_stop(matches[k]);
        fail_if(stop != k+10);
        double score = get_matched_element_score(matches[k]);
        fail_if(score != i*j*k);
        double pvalue = get_matched_element_pvalue(matches[k]);
        fail_if(!almost_equal(pvalue, known_pvalue, tolerence));
        // FIXME CEG mem:qvalue incompatible with DTD
        // double qvalue = get_matched_element_qvalue(matches[k]);
        // fail_if(!almost_equal(qvalue, known_qvalue, tolerence));
        char* r_cluster = get_matched_element_clusterid(matches[k]);
        fail_if(strcmp(r_cluster, cluster) != 0);
        const char* r_sequence = get_matched_element_sequence(matches[k]);
        fail_if(strcmp(r_sequence, sequence) != 0);
      }
    }
  }
  
  free_cisml(cisml);
  remove(location);

}
END_TEST

static void setup (void) {
  // Setup alphabet hash tables from MEME
  // Needed for invcomp_dna()
  setup_hash_alph(DNAB);
  setalph(0);
}

static void teardown (void) {
}

Suite *make_cisml_suite (void) {
  Suite *s = suite_create("\nUnit tests for cisml\n");
  TCase *standard = tcase_create("standard");
  suite_add_tcase(s, standard);
  tcase_add_test(standard, test_pattern);
  tcase_add_test(standard, test_multi_pattern);
  tcase_add_test(standard, test_scanned_sequence);
  tcase_add_test(standard, test_matched_element);
  tcase_add_test(standard, test_cisml);
  // tcase_add_test(standard, test_cisml_readwrite);
  tcase_add_checked_fixture(standard, setup, teardown);
  return s;
}
