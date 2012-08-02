
#include <errno.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <unistd.h>

#include "binomial.h"
#include "spamo-matches.h"


#define min(a,b)      ((a)<(b))?(a):(b)

/**************************************************************************
 * Compares two keys of a secondary motif for equality.
 * First compares based on the motif database and second compares
 * based on the name of the motif.
 **************************************************************************/
int secondary_key_compare(const void *p1, const void *p2) {
  const SECONDARY_KEY_T *k1, *k2;
  k1 = (SECONDARY_KEY_T*)p1;
  k2 = (SECONDARY_KEY_T*)p2;
  if (k1->db_id == k2->db_id) {
    return strcmp(k1->motif_id, k2->motif_id);
  } else if (k1->db_id < k2->db_id) {
    return -1;
  } else {
    return 1;
  }
}

/**************************************************************************
 * Copies a key of a secondary motif
 **************************************************************************/
void* secondary_key_copy(void *p) {
  SECONDARY_KEY_T *source, *dest;
  source = (SECONDARY_KEY_T*)p;
  dest = mm_malloc(sizeof(SECONDARY_KEY_T));
  dest->db_id = source->db_id;
  dest->motif_id = source->motif_id;
  return dest;
}

/**************************************************************************
 * Creates a structure to hold the sequence database information.
 * All strings are copied.
 **************************************************************************/
SEQUENCE_DB_T* create_sequence_db(char *file) {
  SEQUENCE_DB_T* db;
  struct stat stbuf;
  char *c;
  int len, i, stat_result;
  //allocate memory
  db = (SEQUENCE_DB_T*)mm_malloc(sizeof(MOTIF_DB_T));
  //copy the source
  copy_string(&(db->source), file);
  //copy the name, assumes unix style file separator
  copy_string(&(db->name), ((c = strrchr(file, '/')) ? c+1 : file));
  //clean up the name
  len = strlen(db->name);
  //if it ends with .fasta or .fa then truncate the string
  if (len > 6 && strcmp(db->name+(len - 6), ".fasta") == 0) db->name[len-6] = '\0';
  else if (len > 3 && strcmp(db->name+(len - 3), ".fa") == 0) db->name[len-3] = '\0';
  //replace underscores
  for (c = db->name; *c != '\0'; c++) if (*c == '_') *c = ' ';
  //stat the file and get the last modified date
  if (stat(file, &stbuf) < 0) {
    //an error occured
    die("Failed to stat file \"%s\", error given as: %s\n", file, strerror(errno));
  }
  db->last_mod =stbuf.st_mtime;
  //initilize defaults
  db->loaded = 0;
  db->excluded_nomatch = 0;
  db->excluded_similar = 0;
  return db;
}

/**************************************************************************
 * Destroy the sequence db
 **************************************************************************/
void destroy_sequence_db(SEQUENCE_DB_T *db) {
  free(db->source);
  free(db->name);
  free(db);
}

/**************************************************************************
 * Creates a structure to hold the motif database information.
 * All strings are copied.
 **************************************************************************/
MOTIF_DB_T* create_motif_db(int id, char *file, char *cisml) {
  MOTIF_DB_T* db;
  struct stat stbuf;
  char *c;
  int len, i, stat_result;
  //allocate memory
  db = (MOTIF_DB_T*)mm_malloc(sizeof(MOTIF_DB_T));
  //copy the id
  db->id = id;
  //copy the source
  copy_string(&(db->source), file);
  //copy the cisml
  copy_string(&(db->cisml), cisml);
  //copy the name, assumes unix style file separator
  copy_string(&(db->name), ((c = strrchr(file, '/')) ? c+1 : file));
  //clean up the name
  len = strlen(db->name);
  //if it ends with .meme then truncate the string
  if (len > 5 && strcmp(db->name+(len - 5), ".meme") == 0) db->name[len-5] = '\0';
  //replace underscores
  for (c = db->name; *c != '\0'; c++) if (*c == '_') *c = ' ';
  //stat the file and get the last modified date
  if (stat(file, &stbuf) < 0) {
    //an error occured
    die("Failed to stat file \"%s\", error given as: %s\n", file, strerror(errno));
  }
  db->last_mod = stbuf.st_mtime;
  //initilize defaults
  db->loaded = 0;
  db->excluded = 0;
  return db;
}

/**************************************************************************
 * Destroy the motif db.
 **************************************************************************/
void destroy_motif_db(void *secondary_db) {
  MOTIF_DB_T *db;

  db = (MOTIF_DB_T*)secondary_db;
  free(db->source);
  free(db->name);
  free(db->cisml);
  free(db);
}

/**************************************************************************
 * Destroy the sequence (including the name attribute)
 * Note that the data attribute is destroyed seperately
 **************************************************************************/
void destroy_sequence(void *sequence) {
  SEQUENCE_T *seq;

  seq = (SEQUENCE_T*)sequence;
  free(seq->name);
  free(seq);
}

/**************************************************************************
 * Used by create_secondary_motif to simplify the initilization of the
 * spacings array for each of the 4 spacing types.
 **************************************************************************/
static void init_spacings(SPACING_T *frequencies, int bin_count) {
  int i;
  frequencies->bins = (int*)mm_malloc(sizeof(int) * bin_count);
  frequencies->pvalues = (double*)mm_malloc(sizeof(double) * bin_count);
  for (i = 0; i < bin_count; ++i) {
    frequencies->bins[i] = 0;
    frequencies->pvalues[i] = 1;
  }
}

/**************************************************************************
 * Used by destroy_secondary_motif to deallocate memory for the spacings
 * array of the 4 spacing types.
 **************************************************************************/
static void destroy_spacings(SPACING_T *frequencies) {
  free(frequencies->bins);
  free(frequencies->pvalues);
}

/**************************************************************************
 * Create a secondary motif. As the number of sequences is unknown at this
 * point the sequence_matches array is left unallocated. All pvalues are
 * initilized to 1.
 **************************************************************************/
SECONDARY_MOTIF_T* create_secondary_motif(int margin, int bin, 
    MOTIF_DB_T *db, MOTIF_T *motif) {
  int bin_count, i;
  SECONDARY_MOTIF_T *smotif;
  smotif = mm_malloc(sizeof(SECONDARY_MOTIF_T));
  smotif->db = db;
  smotif->motif = motif;
  //set loaded to false
  smotif->loaded = FALSE;
  //calculate the number of bins needed for this motif
  bin_count = (int)((margin - get_motif_trimmed_length(motif) + 1) / bin) + 1;
  //allocate spacings
  for (i = 0; i < 4; ++i) init_spacings((smotif->spacings)+i, bin_count);
  smotif->total_spacings = 0;
  smotif->max_in_one_bin = 0;
  //these will be allocated after we've filled the spacings tables
  //and calculated the most significant spacings
  smotif->sigs = NULL;
  smotif->sig_count = 0;
  smotif->min_pvalue = 1;
  smotif->seqs = NULL;
  smotif->seq_count = 0;
  return smotif;
}

/**************************************************************************
 * Destroys a secondary motif. 
 * It takes a void * pointer so it can be used in the collection objects.
 **************************************************************************/
void destroy_secondary_motif(void *p) {
  int i;
  SECONDARY_MOTIF_T *smotif = (SECONDARY_MOTIF_T*)p;
  free_motif(smotif->motif);
  free(smotif->motif);
  for (i = 0; i < 4; ++i) destroy_spacings((smotif->spacings)+i);
  if (smotif->sigs) free(smotif->sigs);
  if (smotif->seqs) free(smotif->seqs);
  free(smotif);
}

/**************************************************************************
 * Create a group with a good secondary motif and a group
 * of redundant secondary motifs.
 **************************************************************************/
GROUPED_MOTIF_T* create_grouped_motif(SECONDARY_MOTIF_T* best) {
  GROUPED_MOTIF_T *group;
  group = (GROUPED_MOTIF_T*)mm_malloc(sizeof(GROUPED_MOTIF_T));
  group->best = best;
  group->others = linklst_create();
  return group;
}

/**************************************************************************
 * Destroys a grouped motif
 * 
 * Relies on the secondary motifs begin destroyed elsewhere.
 **************************************************************************/
void destroy_grouped_motif(void *p) {
  GROUPED_MOTIF_T *group = (GROUPED_MOTIF_T*)p;
  linklst_destroy(group->others);
  free(group);
}

/**************************************************************************
 * Puts counts into the spacing bins.
 **************************************************************************/
void bin_matches(int margin, int bin_size, RBTREE_T *sequences, MOTIF_T *primary_motif, SECONDARY_MOTIF_T *secondary_motif, int *matches) {
  int primary_len, secondary_len, secondary, secondary_pos, primary_rc, secondary_rc, quad, distance, max_distance;
  RBNODE_T *node;
  SECONDARY_MOTIF_T *smotif;
  SEQUENCE_T *sequence;
  SPACING_T *spacing;

  primary_len = get_motif_trimmed_length(primary_motif);

  smotif = secondary_motif;
  secondary_len = get_motif_trimmed_length(smotif->motif);

  // Note that distance counts from zero
  max_distance = margin - secondary_len;

  // for each sequence
  for (node = rbtree_first(sequences); node != NULL; node = rbtree_next(node)) {
    sequence = (SEQUENCE_T*)rbtree_value(node);
    secondary = matches[sequence->index];
    // check for a match
    if (!secondary) continue;
    // convert the encoded form into easier to use form
    primary_rc = sequence->primary_match < 0;
    secondary_rc = secondary < 0;
    secondary_pos = (secondary_rc ? -secondary : secondary);
    // calculate the distance (counts from zero) and side
    if (secondary_pos <= margin) {
      distance = margin - secondary_pos - secondary_len + 1;
      if (primary_rc) {//rotate reference direction
        quad = RIGHT;
      } else {
        quad = LEFT;
      }
    } else {
      distance = secondary_pos - margin - primary_len - 1;
      if (primary_rc) {//rotate reference direction
        quad = LEFT;
      } else {
        quad = RIGHT;
      }
    }
    // check that we're within the acceptable range
    if (distance < 0 || distance > max_distance) {
      die("Secondary motif match not within margin as it should be due to prior checks!");
    }
    // calculate the strand
    if (secondary_rc == primary_rc) {
      quad |= SAME;
    } else {
      quad |= OPPO;
    }
    // add a count to the frequencies
    spacing = smotif->spacings+(quad);
    spacing->bins[(int)(distance / bin_size)] += 1;
    smotif->total_spacings += 1;
  }
}

/**************************************************************************
 * Compute a pvalue for a particular bin and quadrant. 
 * Store the location of the bin if the pvalue is significant.
 **************************************************************************/
static void compute_spacing_pvalue(int tests, double threshold, 
   int quad, int bin, int test_max, double prob, SECONDARY_MOTIF_T *smotif) {
  double pvalue;
  int counts;
  
  counts = smotif->spacings[quad].bins[bin];

  //keep track of the maximum count for the histogram.
  if (counts > smotif->max_in_one_bin) {
    smotif->max_in_one_bin = counts;
  }
  //printf("quad %d and bin %d\n",quad,bin);
  //printf("testmax %d and count %d\n", test_max,counts);
  //printf("prob %f and total_spacing %d\n", prob,smotif->total_spacings);
  if (bin < test_max) {
    pvalue = one_minus_binomial_cdf(prob, counts, smotif->total_spacings);
    //printf("pvalue %f and bin %d\n", pvalue,bin);
    // adjust p-value for multiple tests
    pvalue = exp(LOGEV(log(tests), log(pvalue)));
    //printf("pvalue %f and bin %d\n", pvalue,bin);

    smotif->spacings[quad].pvalues[bin] = pvalue;

    // record minimum pvalue over all possible spacings of secondary motif
    if (pvalue < smotif->min_pvalue) smotif->min_pvalue = pvalue;

    if (pvalue <= threshold) {
      SIGSPACE_T *sig;
      smotif->sig_count += 1;
      smotif->sigs = mm_realloc(smotif->sigs, sizeof(SIGSPACE_T) * smotif->sig_count);
      sig = smotif->sigs+(smotif->sig_count - 1);
      sig->pvalue = pvalue;
      sig->bin = bin;
      sig->quad = quad;
    }
  } else {
    //don't test this bin, set pvalue to special value to indicate it is untested
    pvalue = 2;
    smotif->spacings[quad].pvalues[bin] = pvalue;
  }
}

/**************************************************************************
 * compare the pvalues for two significant spacings
 **************************************************************************/
int compare_sigs(const void *p1, const void *p2) {
  SIGSPACE_T *s1 = (SIGSPACE_T*)p1;
  SIGSPACE_T *s2 = (SIGSPACE_T*)p2;
  if (s1->pvalue < s2->pvalue) {
    return -1;
  } else if (s1->pvalue == s2->pvalue) {
    if (s1->quad < s2->quad) {
      return -1;
    } else if (s1->quad == s2->quad) {
      if (s1->bin < s2->bin) {
        return -1;
      } else if (s1->bin == s2->bin) {
        return 0; // shouldn't happen as they should be unique
      } else {
        return 1;
      }
    } else {
      return 1;
    }
  } else {
    return 1;
  }
}

/**************************************************************************
 * compute the pvalues for the frequencies of each spacing
 **************************************************************************/
void compute_spacing_pvalues(int margin, int bin_size, int n_secondary_motifs, int test_max, 
  double threshold, double motif_evalue_cutoff, SECONDARY_MOTIF_T *smotif) {
  int quad_opt_count, quad_bin_count, quad_leftover, total_opt_count, i, j;
  double general_prob, leftover_prob;
  //the number of possible values for spacings in one quadrant
  quad_opt_count = margin - get_motif_trimmed_length(smotif->motif) + 1;
  //printf("quad_opt %d\n",quad_opt_count);
  //the number of bins in one quadrant (excluding a possible leftover bin)
  quad_bin_count = (int)(quad_opt_count / bin_size);
  //the number of spacings that don't fit in the full bins (the number that would go into the leftover bin)
  quad_leftover = quad_opt_count % bin_size;
 //printf("quad_left_over %d\n",quad_leftover);
  //the total number of possible values for spacings
  total_opt_count = quad_opt_count * 4;
  //prior probability of a bin that has bin_size possible spacings that could go into it
  general_prob = (double)bin_size / total_opt_count;
  //prior probability of the final bin that has less than bin_size possible spacings that could go into it
  leftover_prob = (double)quad_leftover / total_opt_count;
  //calculate the number of independent tests
  int independent_tests = 4 * (min(quad_bin_count,test_max) + (quad_leftover == 0 ? 0 : 1));
 //printf("ind_test %d\n",independent_tests);
  //calculate the significance of each bin
  for (i = 0; i < 4; ++i) {
    for (j = 0; j < quad_bin_count; ++j) {
      compute_spacing_pvalue(independent_tests, threshold, i, j, test_max, general_prob, smotif);
    }
    if (quad_leftover) { //bin only exists if quad_leftover is non-zero
      compute_spacing_pvalue(independent_tests, threshold, i, j, test_max, leftover_prob, smotif);
    }
  }
  //sort the significant finds
  qsort(smotif->sigs, smotif->sig_count, sizeof(SIGSPACE_T), compare_sigs);
  smotif->passes_evalue_cutoff = ((smotif->min_pvalue * n_secondary_motifs) <= motif_evalue_cutoff);
}
/**************************************************************************
 * compute the pvalues for the frequencies of each spacing
 **************************************************************************/
void compute_spacing_pvalues2(int margin, int bin_size, int n_secondary_motifs, int test_max,
  double threshold, double motif_evalue_cutoff, SECONDARY_MOTIF_T *smotif) {
  int quad_opt_count, quad_bin_count, quad_leftover, total_opt_count, i, j;
  double general_prob, leftover_prob;
  //the number of possible values for spacings in one quadrant
  quad_opt_count = margin - get_motif_trimmed_length(smotif->motif) + 1;
  //printf("quad_opt %d\n",quad_opt_count);
  //the number of bins in one quadrant (excluding a possible leftover bin)
  quad_bin_count = (int)(quad_opt_count / bin_size);
  //the number of spacings that don't fit in the full bins (the number that would go into the leftover bin)
  quad_leftover = quad_opt_count % bin_size;
  //printf("quad_left_over %d\n",quad_leftover);
  //the total number of possible values for spacings
  total_opt_count = quad_opt_count * 4;
  //prior probability of a bin that has bin_size possible spacings that could go into it
  general_prob = (double)bin_size / total_opt_count;
  //prior probability of the final bin that has less than bin_size possible spacings that could go into it
  leftover_prob = (double)quad_leftover / total_opt_count;
  //calculate the number of independent tests
  int independent_tests = 4 * (min(quad_bin_count,test_max) + (quad_leftover == 0 ? 0 : 1));
 //printf("ind_test %d\n",independent_tests);
  //calculate the significance of each bin
  for (i = 0; i < 4; ++i) {
    for (j = 0; j < quad_bin_count; ++j) {
      compute_spacing_pvalue(independent_tests, threshold, i, j, test_max, general_prob, smotif);
    }
    if (quad_leftover) { //bin only exists if quad_leftover is non-zero
      compute_spacing_pvalue(independent_tests, threshold, i, j, test_max, leftover_prob, smotif);
    }
  }
  //sort the significant finds
  qsort(smotif->sigs, smotif->sig_count, sizeof(SIGSPACE_T), compare_sigs);
  smotif->passes_evalue_cutoff = ((smotif->min_pvalue * n_secondary_motifs) <= motif_evalue_cutoff);
}

/**************************************************************************
 * compute the list of ids for the most significant spacing
 **************************************************************************/
void compute_idset(int margin, int bin_size, RBTREE_T *sequences, MOTIF_T *primary_motif, SECONDARY_MOTIF_T *secondary_motif, int *matches) {
  int primary_len, secondary_len, secondary, secondary_pos, primary_rc, secondary_rc, quad, distance;
  RBNODE_T *node;
  SEQUENCE_T *sequence;

  if (secondary_motif->sig_count == 0) return;

  primary_len = get_motif_trimmed_length(primary_motif);
  secondary_len = get_motif_trimmed_length(secondary_motif->motif);

  // for each sequence
  for (node = rbtree_first(sequences); node != NULL; node = rbtree_next(node)) {
    sequence = (SEQUENCE_T*)rbtree_value(node);
    secondary = matches[sequence->index];
    // check for a match
    if (!secondary) continue;
    // convert the encoded form into easier to use form
    primary_rc = sequence->primary_match < 0;
    secondary_rc = secondary < 0;
    secondary_pos = (secondary_rc ? -secondary : secondary);
    // calculate the distance and side
    // note that distance can be zero meaning the primary is next to the secondary
    if (secondary_pos <= margin) {
      distance = margin - secondary_pos - secondary_len + 1;
      quad = LEFT;
    } else {
      distance = secondary_pos - margin - primary_len;
      quad = RIGHT;
    }
    // calculate the strand
    if (secondary_rc == primary_rc) {
      quad |= SAME;
    } else {
      quad |= OPPO;
    }
    // add the sequence id to the set if the bin matches    
    if (quad == secondary_motif->sigs->quad && (distance / bin_size) == secondary_motif->sigs->bin) {
      secondary_motif->seq_count += 1;
      secondary_motif->seqs = (int*)mm_realloc(secondary_motif->seqs, sizeof(int) * secondary_motif->seq_count);
      secondary_motif->seqs[secondary_motif->seq_count-1] = sequence->index;
    }
  }
}

/**************************************************************************
 * Calculate the total number of pvalue calculations that will be done
 * by the program. This number is used to correct the pvalues for multiple
 * tests using a bonferoni correction.
 **************************************************************************/
int calculate_test_count(int margin, int bin, int test_max, RBTREE_T *secondary_motifs) {
  int total_tests, quad_opt_count, quad_bin_count;
  SECONDARY_MOTIF_T *smotif;
  RBNODE_T *node;

  total_tests = 0;
  for (node = rbtree_first(secondary_motifs); node != NULL; node = rbtree_next(node)) {
    smotif = (SECONDARY_MOTIF_T*)rbtree_value(node);
    //the number of possible values for spacings in one quadrant
    quad_opt_count = margin - get_motif_trimmed_length(smotif->motif) + 1;
    //the number of bins in one quadrant (excluding a possible leftover bin)
    quad_bin_count = (int)(quad_opt_count / bin) + (quad_opt_count % bin ? 1 : 0);
    //add the number of tested bins
    total_tests += (test_max < quad_bin_count ? test_max : quad_bin_count) * 4;
  }
  return total_tests;
}

/**************************************************************************
 * This does most of the calculation steps after the matching
 * positions of the motifs have been derived from either a scan or a cisml
 * file. The steps undertaken are:
 * 1) bin the matches
 * 2) compute the pvalues of the tested region around the primary
 * 3) compute the sequence id set of the most significant peak
 * 4) set the state of the motif to loaded.
 *
 **************************************************************************/
void process_matches(
  int margin, 
  int bin, 
  double significance_threshold, 
  double motif_evalue_cutoff,
  int test_max,
  MOTIF_T *primary_motif, 
  RBTREE_T *sequences,
  SECONDARY_MOTIF_T *secondary_motif,
  int n_secondary_motifs,
  int *secondary_matches
) {
  bin_matches(margin, bin, sequences, primary_motif, secondary_motif, secondary_matches);
  compute_spacing_pvalues(margin, bin, n_secondary_motifs, test_max, significance_threshold,
    motif_evalue_cutoff,secondary_motif);
  compute_idset(margin, bin, sequences, primary_motif, secondary_motif, secondary_matches);
  secondary_motif->loaded = TRUE; 
}

/**************************************************************************
 * Calculate distance between each shuffled matches, and calculates Random p-value.
 *
 **************************************************************************/

double process_shuffled_distance(
		ARRAYLST_T **shuffled_index






) {
	double random_p_value=0.0;
	return random_p_value;
}

/**************************************************************************
 * Calculate distance between each matches, also calculates strand, and side
 * to create the histogram output.
 *
 **************************************************************************/
SECONDARY_MOTIF_T* process_distances(
  ARRAYLST_T **sequence_trees,
  ARRAYLST_T **motifs,
  ARRAYLST_T **motifs_db,
  int x_axis,
  int bin_size,
  double pvalue_cutoff,
  double motif_evalue_cutoff,
  int test_max,
  BOOLEAN_T test

) {

  RBNODE_T *node, *node2, *next;
  int i,j,distance,distance2,pos1,pos2,quad,overlap;
  SEQUENCE_T *sequence, *sequence2;
  MOTIF_T  *motif1;
  SECONDARY_MOTIF_T *smotif;
  SPACING_T *spacing;
  BOOLEAN_T match=FALSE;

  smotif=create_secondary_motif(x_axis, bin_size, (MOTIF_DB_T*)arraylst_get(1,*motifs_db), (MOTIF_T*)arraylst_get(1,*motifs));
  motif1=(MOTIF_T*)arraylst_get(0,*motifs);
  overlap=0;
  //for each sequences in first set , search for a motif in sequences in second set with a spacing <150 bp (x-axis defined by user).
  for (node = rbtree_first(arraylst_get(0,*sequence_trees)); node != NULL; node = rbtree_next(node)) {
  	sequence = (SEQUENCE_T*)rbtree_value(node);
  	//if ((sequence->number_match >=3)&&(test==TRUE)){
  	//	printf("chrom=%s start %d\n",sequence->chrom,sequence->start);
  	//}
    for (node2 = rbtree_first(arraylst_get(1,*sequence_trees)); node2 != NULL; node2 = rbtree_next(node2)) {
    	sequence2 = (SEQUENCE_T*)rbtree_value(node2);
    	//if ((sequence2->number_match >=3)&&(test==TRUE)){
    	//  printf("chrom=%s start %d\n",sequence2->chrom,sequence2->start);
    	//}
    	//for each match in sequence A, search for a match in sequence B at the right distance
    	for (i = 0; i < sequence->number_match; i++){

      	for (j = 0; j < sequence2->number_match; j++){

        	pos1=fabs(sequence->matches[i])+sequence->start;
        	pos2=fabs(sequence2->matches[j])+sequence2->start;


        	if (pos1>pos2){
          	pos1+=1;
          }
          else{
          	pos2+=1;
          }
        	//define the sign of distance to know if the motif to compare is upstream or downstream of the first motif.
          distance=((pos1)-(pos2));

          //test if they are on the same chromosome
          if (strcmp(sequence->chrom, sequence2->chrom) == 0){
          	//test if they are both on positive strand
          	if(sequence->matches[i]>0 && sequence2->matches[j]>0){
          		//test the relative position of a motif with respect to the other.
          	  if (distance>0){
          	  	//test if distance is shorter than the length of the second motif, means that there is no overlap.
          	    if(fabs(distance)>get_motif_trimmed_length(smotif->motif)){
          	    	//no overlap, and distance >0, so motif 2 is upstream of motif1 and distance need to be trimmed of motif2 length.
          	      distance-=get_motif_trimmed_length(smotif->motif);
          	      //test if absolute value of distance is between 0 and (distance defined by user - secondary motif size)
          	      if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
          	      	//here motif2 is upstream and on the same strand as motif1.
          	      	quad = LEFT;
          	      	quad |= SAME;
          	      	spacing = smotif->spacings+(quad);
          	      	spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
          	      	//printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);
          	      	smotif->total_spacings += 1; //keep it to count how many spacings has been found.
          	      	match=TRUE;
          	      }
          	    }
          	    //overlap, distance is smaller than the motif2 size
          	    else{
          	    	overlap+=1;//get_motif_trimmed_length(smotif->motif)-fabs(distance);

          	    }
          	  }
          	  //distance < 0 so motif2 is downstream
          	  else{
          	  	//test if distance is shorter than the length of the first motif, means that there is no overlap.
          	  	if(fabs(distance)>get_motif_trimmed_length(motif1)){
          	  		//no overlap, and distance <0, so motif 2 is downstream of motif1 and distance need to be trimmed of motif1 length.
          	  		distance+=get_motif_trimmed_length(motif1);
          	  		//test if absolute value of distance is between 0 and (distance defined by user - secondary motif size)
          	  		if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
          	  			//here motif2 is downstream and on the same strand as motif1.
          	  			quad = RIGHT;
          	  			quad |= SAME;
          	  			spacing = smotif->spacings+(quad);
          	  			spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
          	  			//printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);

          	  			smotif->total_spacings += 1;// keep it to count how many spacings has been found.
          	  			match=TRUE;

          	  		}
          	  	}
          	  	else{
          	  		//overlap, distance is smaller than the motif1 size
          	  	  overlap+=1;

          	  	}
          	  }
          	}
          	//test if they are both on negative strand
          	else if(sequence->matches[i]<0 && sequence2->matches[j]<0){
          		if (distance>0){
          			if(fabs(distance)>get_motif_trimmed_length(smotif->motif)){
          				distance-=get_motif_trimmed_length(smotif->motif);
          				if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
          					//here motif2 is downstream and on the same strand as motif1.
          					quad = RIGHT;
          					quad |= SAME;
          					spacing = smotif->spacings+(quad);
          					spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
          					//printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);
          					smotif->total_spacings += 1;
          					match=TRUE;

          				}
          			}
          			else{
          				overlap+=1;
          			}
          		}
          		else{
          			if(fabs(distance)>get_motif_trimmed_length(motif1)){
          				distance+=get_motif_trimmed_length(motif1);
          				if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
          					//here motif2 is upstream and on the same strand as motif1.
          					quad = LEFT;
          					quad |= SAME;
          					spacing = smotif->spacings+(quad);
          					spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
          					//printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);
          					smotif->total_spacings += 1;
          					match=TRUE;

          				}
          			}
          			else{
          				overlap+=1;
          			}
          		}
          	}
          	else if(sequence->matches[i]<0 && sequence2->matches[j]>0){
          		if (distance>0){
          			if(fabs(distance)>get_motif_trimmed_length(smotif->motif)){
          				distance-=get_motif_trimmed_length(smotif->motif);
          				if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
          					quad = RIGHT;
          					quad |= OPPO;
          					spacing = smotif->spacings+(quad);
          					spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
          					//printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);
          					smotif->total_spacings += 1;
          					match=TRUE;
          				}
          			}
          			else{
          				overlap+=1;
          			}
          		}
          		else{
          			if(fabs(distance)>get_motif_trimmed_length(motif1)){
          				distance+=get_motif_trimmed_length(motif1);
          				if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
          					//here motif2 is upstream and on the opposite strand as motif1.
          					quad = LEFT;
          					quad |= OPPO;
          					spacing = smotif->spacings+(quad);
          					spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
          					//printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);
          					smotif->total_spacings += 1;
          					match=TRUE;
          				}
          			}
          			else{
          				overlap+=1;
          			}
          		}
          	}
          	else{
          		if (distance>0){
          			if(fabs(distance)>get_motif_trimmed_length(smotif->motif)){
          				distance-=get_motif_trimmed_length(smotif->motif);
          				if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
          					quad = LEFT;
          					quad |= OPPO;
          					spacing = smotif->spacings+(quad);
          					spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
          					//printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);
          					smotif->total_spacings += 1;
          					match=TRUE;
          				}
          			}
          			else{
          				overlap+=1;
          			}
          		}
          		else{
          			if(fabs(distance)>get_motif_trimmed_length(motif1)){
          				distance+=get_motif_trimmed_length(motif1);
          				if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
          					quad = RIGHT;
          					quad |= OPPO;
          					spacing = smotif->spacings+(quad);
          					spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
          					//printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);
          					smotif->total_spacings += 1;
          					match=TRUE;
          				}
          			}
          			else{
          				overlap+=1;
          			}
          		}
          	}
          }
        }
      }
    }
    //if a match was found in a sequence in first set, total spacings++
    if(match){
    	//smotif->total_spacings+=1;
    }
    match=FALSE;
  }
  int counts=0;
  int quad_opt_count = x_axis - get_motif_trimmed_length(smotif->motif) + 1;
  int quad_bin_count = (int)(quad_opt_count / bin_size);
  //printf("overlap %d\n",overlap);
  //for (i = 0; i < 4; ++i) {
    //  for (j = 0; j < quad_bin_count; ++j){
    //	  counts = smotif->spacings[i].bins[j];
    	  //keep track of the maximum count for the histogram.
    	//  if (counts > smotif->max_in_one_bin) {
    		//  smotif->max_in_one_bin = counts;
    	 // }
     // }
  //}


  compute_spacing_pvalues(x_axis, bin_size, 1, test_max, pvalue_cutoff,
      motif_evalue_cutoff,smotif);
  //smotif->sig_count=1;
  //smotif->sigs = mm_realloc(smotif->sigs, sizeof(SIGSPACE_T) * smotif->sig_count);
  //SIGSPACE_T *sig;
  //sig = smotif->sigs+(smotif->sig_count - 1);
  //sig->pvalue = 0;
  //sig->bin = 1;
  //sig->quad = 1;
  smotif->loaded = TRUE;
  return smotif;
}
/**************************************************************************
 * Calculate distance between each matches, also calculates strand, and side
 * to create the histogram output.
 *
 **************************************************************************/

SECONDARY_MOTIF_T* calculate_distance(
	ARRAYLST_T *set1,
	ARRAYLST_T *set2,
	SECONDARY_MOTIF_T *smotif,
	MOTIF_T  *motif1,
	int x_axis,
	int bin_size,
	int start1,
	int start2,
	int end1,
	int end2
){
	RBNODE_T *node, *node2, *next;
	int i,j,k,l,size,distance,distance2,pos1,pos2,quad,overlap,test_max,max_size;
	SEQUENCE_T *sequence, *sequence2;
	SPACING_T *spacing;

	for(k=start1;k<end1;k++){
	  sequence = (SEQUENCE_T*)arraylst_get(k,set1);
	  for(l=start2;l<end2;l++){
	  	sequence2 = (SEQUENCE_T*)arraylst_get(l,set2);
	  	pos1=fabs(sequence->primary_match)+sequence->start;
	  	pos2=fabs(sequence2->primary_match)+sequence2->start;
	  		//if (pos1>pos2){
	  		//	pos1+=1;
	  		//}
	  		//else{
	  		//	pos2+=1;
	  		//}
	  		//define the sign of distance to know if the motif to compare is upstream or downstream of the first motif.
	  	distance=((pos1)-(pos2));

	  		//test if they are on the same chromosome
	  	if (strcmp(sequence->chrom, sequence2->chrom) == 0){
	  			//test if they are both on positive strand
	  		if(sequence->primary_match>0 && sequence2->primary_match>0){
	  				//test the relative position of a motif with respect to the other.
	  			if (distance>0){
	  					//test if distance is shorter than the length of the second motif, means that there is no overlap.
	  				if(fabs(distance)>get_motif_trimmed_length(smotif->motif)){
	  						//no overlap, and distance >0, so motif 2 is upstream of motif1 and distance need to be trimmed of motif2 length.
	  					distance-=get_motif_trimmed_length(smotif->motif);
	  						//test if absolute value of distance is between 0 and (distance defined by user - secondary motif size)
	  					if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
	  							//here motif2 is upstream and on the same strand as motif1.
	  						quad = LEFT;
	  						quad |= SAME;
	  						spacing = smotif->spacings+(quad);
	  						spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
	  							//printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);
	  						smotif->total_spacings += 1; //keep it to count how many spacings has been found.
	  							//match=TRUE;
	  					}
	  				}
	  					//overlap, distance is smaller than the motif2 size
	  				else{
	  					overlap+=1;//get_motif_trimmed_length(smotif->motif)-fabs(distance);

	  				}
	  			}
	  				//distance < 0 so motif2 is downstream
	  			else{
	  					//test if distance is shorter than the length of the first motif, means that there is no overlap.
	  				if(fabs(distance)>get_motif_trimmed_length(motif1)){
	  						//no overlap, and distance <0, so motif 2 is downstream of motif1 and distance need to be trimmed of motif1 length.
	  					distance+=get_motif_trimmed_length(motif1);
	  						//test if absolute value of distance is between 0 and (distance defined by user - secondary motif size)
	  					if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
	  							//here motif2 is downstream and on the same strand as motif1.
	  						quad = RIGHT;
	  						quad |= SAME;
	  						spacing = smotif->spacings+(quad);
	  						spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
	  							//printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);

	  						smotif->total_spacings += 1;// keep it to count how many spacings has been found.
	  							//match=TRUE;

	  					}
	  				}
	  				else{
	  						//overlap, distance is smaller than the motif1 size
	  					overlap+=1;

	  				}
	  			}
	  		}
	  			//test if they are both on negative strand
	  		else if(sequence->primary_match<0 && sequence2->primary_match<0){
	  			if (distance>0){
	  				if(fabs(distance)>get_motif_trimmed_length(smotif->motif)){
	  					distance-=get_motif_trimmed_length(smotif->motif);
	  					if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
	  							//here motif2 is downstream and on the same strand as motif1.
	  						quad = RIGHT;
	  						quad |= SAME;
	  						spacing = smotif->spacings+(quad);
	  						spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
	  							//printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);
	  						smotif->total_spacings += 1;
	  							//match=TRUE;

	  					}
	  				}
	  				else{
	  					overlap+=1;
	  				}
	  			}
	  			else{
	  				if(fabs(distance)>get_motif_trimmed_length(motif1)){
	  					distance+=get_motif_trimmed_length(motif1);
	  					if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
	  							//here motif2 is upstream and on the same strand as motif1.
	  						quad = LEFT;
	  						quad |= SAME;
	  						spacing = smotif->spacings+(quad);
	  						spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
	  							//printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);
	  						smotif->total_spacings += 1;
	  							//match=TRUE;

	  					}
	  				}
	  				else{
	  					overlap+=1;
	  				}
	  			}
	  		}
	  		else if(sequence->primary_match<0 && sequence2->primary_match>0){
	  			if (distance>0){
	  				if(fabs(distance)>get_motif_trimmed_length(smotif->motif)){
	  					distance-=get_motif_trimmed_length(smotif->motif);
	  					if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
	  						quad = RIGHT;
	  						quad |= OPPO;
	  						spacing = smotif->spacings+(quad);
	  						spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
	  						//printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);
	  						smotif->total_spacings += 1;
	  						//match=TRUE;
	  					}
	  				}
	  				else{
	  					overlap+=1;
	  				}
	  			}
	  			else{
	  				if(fabs(distance)>get_motif_trimmed_length(motif1)){
	  					distance+=get_motif_trimmed_length(motif1);
	  					if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
	  						//here motif2 is upstream and on the opposite strand as motif1.
	  						quad = LEFT;
	  						quad |= OPPO;
	  						spacing = smotif->spacings+(quad);
	  						spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
	  						//printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);
	  						smotif->total_spacings += 1;
	  						//match=TRUE;
	  					}
	  				}
	 					else{
	 						overlap+=1;
	 					}
	 				}
	  		}
	  		else{
	  			if (distance>0){
	  				if(fabs(distance)>get_motif_trimmed_length(smotif->motif)){
	  					distance-=get_motif_trimmed_length(smotif->motif);
	  					if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
	  			  		quad = LEFT;
	  						quad |= OPPO;
	  						spacing = smotif->spacings+(quad);
	  						spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
	  						//printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);
	  						smotif->total_spacings += 1;
	  						//match=TRUE;
	  					}
	  				}
	  				else{
	  					overlap+=1;
	  				}
	  			}
	  			else{
	  				if(fabs(distance)>get_motif_trimmed_length(motif1)){
	  					distance+=get_motif_trimmed_length(motif1);
	  	  			if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
	  						quad = RIGHT;
	  						quad |= OPPO;
	  						spacing = smotif->spacings+(quad);
	  						spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
	  						//printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);
	  						smotif->total_spacings += 1;
	  						//match=TRUE;
	  					}
	  				}
	  				else{
	    				overlap+=1;
	  				}
	  			}
	  		}

	 		}

	 	}
  }
	return smotif;
}
/**************************************************************************
 * Calculate the best bin_size for the histogram .
 *
 **************************************************************************/
int optimize_binsize(
	SECONDARY_MOTIF_T* smotif,
	double *tmp_pvalue,
	double pvalue_cutoff,
	double motif_evalue_cutoff,
	int test_range,
	ARRAYLST_T *motifs,
	ARRAYLST_T *motifs_db,
	int x_axis



){
	SECONDARY_MOTIF_T* smotif_test;
  SPACING_T *spacing,*spacing2;
  int test_max,w,z,best_bin_size;

  int size;
  best_bin_size=1;
	  	//int init_bin;
	for(size=2;size<=(x_axis-get_motif_trimmed_length(smotif->motif)+1);size++){
	  smotif_test=create_secondary_motif(x_axis, size, (MOTIF_DB_T*)arraylst_get(1,motifs_db), (MOTIF_T*)arraylst_get(1,motifs));
	  test_max = (int)(test_range / size) + (test_range % size ? 1 : 0);
	  //printf("size %d\n",size);
	  for (w=0;w<4;w++){
	  	spacing = smotif->spacings+(w);
	  	spacing2 = smotif_test->spacings+(w);
	  	//init_bin=0;
	  	int b =0;
	  	int k=0;
	  	//printf("max_bin%d\n",(int)((x_axis-get_motif_trimmed_length(smotif->motif)+1)/size));
	  	for (z=0;z<(int)((x_axis-get_motif_trimmed_length(smotif->motif)+1)/size);z++){
	  		//printf("k %d and b %d\n",k,b);
	  		//printf("1 quad %d == bin%d\n",w,spacing->bins[z]);
	  		for(k=b;k<b+size;k++){
	  			spacing2->bins[z]+=spacing->bins[k];
	  			//smotif_test->total_spacings += 1;
	  		}
	  		//printf("k %d and b %d\n",k,b);
	  		b+=size;
	  		//printf("k %d and b %d\n",k,b);
	  		//printf("2 quad %d == bin%d\n",w,spacing2->bins[z]);
	  		//init_bin+=size;
	  	}
	  }


	  smotif_test->total_spacings=smotif->total_spacings;
	  compute_spacing_pvalues(x_axis, size, 1, test_max, pvalue_cutoff,motif_evalue_cutoff,smotif_test);
	  //printf("size %d,bestp_value%.75f\n",size,smotif_test->min_pvalue);
	  //printf("total spacing %d\n",smotif_test->total_spacings);
	  if(smotif_test->min_pvalue < *tmp_pvalue){
	  	*tmp_pvalue=smotif_test->min_pvalue;
	  	//printf("tmp_pvalue %.75f\n",*tmp_pvalue);
	  	best_bin_size=size;

	  }
	}
	return best_bin_size;
}
/**************************************************************************
 * Calculate distance between each matches, also calculates strand, and side
 * to create the histogram output.
 *
 **************************************************************************/
SECONDARY_MOTIF_T* process_distances2(
  ARRAYLST_T **sequence_trees,
  ARRAYLST_T **motifs,
  ARRAYLST_T **motifs_db,
  int x_axis,
  int bin_size,
  double pvalue_cutoff,
  double motif_evalue_cutoff,
  int test_range,
  BOOLEAN_T test,
  ARRAYLST_T *best_score,
  BOOLEAN_T optimize,
  BOOLEAN_T optimize_score
) {
	ARRAYLST_T *set1,*set2;
	ARRAYLST_T *setone,*settwo;
  RBNODE_T *node, *node2, *next;
  int i,j,k,l,size,distance,distance2,pos1,pos2,quad,overlap,test_max,max_size;
  SEQUENCE_T *sequence, *sequence2;
  MOTIF_T  *motif1;
  SECONDARY_MOTIF_T *smotif,*smotif_test;
  SPACING_T *spacing;
  BOOLEAN_T match=FALSE;
  set1=(ARRAYLST_T*)arraylst_get(0,best_score);
  set2=(ARRAYLST_T*)arraylst_get(1,best_score);
  max_size=150;
  //bin_size=50;

  smotif=create_secondary_motif(x_axis, bin_size, (MOTIF_DB_T*)arraylst_get(1,*motifs_db), (MOTIF_T*)arraylst_get(1,*motifs));
  //smotif=create_secondary_motif(x_axis, bin_size, (MOTIF_DB_T*)arraylst_get(1,*motifs_db), (MOTIF_T*)arraylst_get(1,*motifs));
  test_max = (int)(test_range / bin_size) + (test_range % bin_size ? 1 : 0);
  motif1=(MOTIF_T*)arraylst_get(0,*motifs);
  overlap=0;
  int best_bin_size=0;
  double tmp_pvalue=1.0;
  double tmp_score_t=0.0;
  //double tmp_current_score_t=0.0;
  double tmp_score_t2=0.0;
  //double tmp_current_score_t2=0.0;
  int cpt1=0;

  setone=arraylst_create_sized(arraylst_size(set1));
  settwo=arraylst_create_sized(arraylst_size(set2));
  int w=0;
  int z=0;
  int s=0;
  int u=0;
  BOOLEAN_T change=FALSE;
  sequence = (SEQUENCE_T*)arraylst_get(w,set1);
  sequence2 = (SEQUENCE_T*)arraylst_get(z,set1);
  tmp_score_t=sequence->best_score;
  tmp_score_t2=sequence2->best_score;
  change=TRUE;
  BOOLEAN_T end1=FALSE;
  BOOLEAN_T end2=FALSE;
  int previous_index1;
  int previous_index2;
  int current_index1;
  int current_index2;
  if(optimize_score){
  	while(change){
  	//if((w==0)&&(z==0)){
  		//sequence = (SEQUENCE_T*)arraylst_get(w,set1);
  		//sequence2 = (SEQUENCE_T*)arraylst_get(z,set2);
  		//tmp_score_t=sequence->best_score;
  		//tmp_score_t2=sequence2->best_score;
  		//arraylst_add((SEQUENCE_T*)arraylst_get(w,set1),setone);
  		//arraylst_add((SEQUENCE_T*)arraylst_get(z,set2),settwo);
  	//}
  	//else{
  	///	sequence = (SEQUENCE_T*)arraylst_get(w+1,set1);
  		//sequence2 = (SEQUENCE_T*)arraylst_get(z+1,set1);
  	//	tmp_score_t=sequence->best_score;
  	//	tmp_score_t2=sequence2->best_score;
  	//}
  		//printf("arraylst1%d\n",arraylst_size(set1));
  		for (s=0;s<arraylst_size(set1)-1;s++){
  			sequence = (SEQUENCE_T*)arraylst_get(s,set1);
  			tmp_score_t=sequence->best_score;
  			w=s;
  			//printf("s%d\n",s);
  			arraylst_add((SEQUENCE_T*)arraylst_get(w,set1),setone);
  			previous_index1=s;
  			while(((((SEQUENCE_T*)arraylst_get(w+1,set1))->best_score==((SEQUENCE_T*)arraylst_get(w,set1))->best_score))&&(end1!=TRUE)){
  				arraylst_add((SEQUENCE_T*)arraylst_get(w+1,set1),setone);
  				//end of the first list with value in last index is equal to value in the previous index
  				if(w==arraylst_size(set1)-2){
  					printf("calculation of pvalue w %d and z %d for score_t1 %f and score_t2 %f\n",w,z,tmp_score_t,tmp_score_t2);
  					printf("arraylstone%d,arraylsttwo%d\n",arraylst_size(setone),arraylst_size(settwo));
  					end1=TRUE;
  					//printf("TRUE1\n");
  					arraylst_add((SEQUENCE_T*)arraylst_get(w+1,set1),setone);
  					sequence = (SEQUENCE_T*)arraylst_get(w+1,set1);
  					tmp_score_t=sequence->best_score;
  					w=w+1;
  					current_index1=w;
  					//smotif=calculate_distance(setone,settwo,smotif,motif1,x_axis,bin_size,previous_index1,previous_index2,current_index1,current_index2);
  					compute_spacing_pvalues(x_axis, bin_size, 1, test_max, pvalue_cutoff,
  					  					  				        motif_evalue_cutoff,smotif);
  					tmp_pvalue=smotif->min_pvalue;
  					printf("best_pvalue %.75f\n",smotif->min_pvalue);
  					double *best_pvalue=&tmp_pvalue;
  					if(optimize){
  					  best_bin_size=optimize_binsize(smotif,best_pvalue,pvalue_cutoff,motif_evalue_cutoff,test_range,*motifs,*motifs_db,x_axis);
  					}
  					printf("best bin_size %d best_pvalue %.75f\n",best_bin_size,*best_pvalue);
  					break;
  				//printf("calculation of pvalue w %d and z %d for score_t1 %f and score_t2 %f\n",w+1,z,tmp_score_t,tmp_score_t2);
  				//s=w;
  				}
  				else{
  					w++;
  					//printf("scoreones %f and w %d\n",((SEQUENCE_T*)arraylst_get(w,set1))->best_score,w);
  			//s=w;
  				}

  			}
  			//end of the first list with value in last index is not equal to value in the previous index
  			if(w==arraylst_size(set1)-2){
  				printf("calculation of pvalue w %d and z %d for score_t1 %f and score_t2 %f\n",w,z,tmp_score_t,tmp_score_t2);
  				printf("arraylstone%d,arraylsttwo%d\n",arraylst_size(setone),arraylst_size(settwo));
  				arraylst_add((SEQUENCE_T*)arraylst_get(w+1,set1),setone);
  				sequence = (SEQUENCE_T*)arraylst_get(w+1,set1);
  				tmp_score_t=sequence->best_score;

  				//printf("cool1\n");
  				w=w+1;
  				current_index1=w;
  				//smotif=calculate_distance(setone,settwo,smotif,motif1,x_axis,bin_size,previous_index1,previous_index2,current_index1,current_index2);
  				compute_spacing_pvalues(x_axis, bin_size, 1, test_max, pvalue_cutoff,
  				  					  				        motif_evalue_cutoff,smotif);
  				tmp_pvalue=smotif->min_pvalue;
  				printf("best_pvalue %.75f\n",smotif->min_pvalue);
  				double *best_pvalue=&tmp_pvalue;
  				if(optimize){
  				  best_bin_size=optimize_binsize(smotif,best_pvalue,pvalue_cutoff,motif_evalue_cutoff,test_range,*motifs,*motifs_db,x_axis);
  				}
  				printf("best bin_size %d best_pvalue %.75f\n",best_bin_size,*best_pvalue);
  			}
  			s=w;
  			current_index1=s;

  			//printf("arraylst2%d\n",arraylst_size(set2));
  			for (u=0;u<arraylst_size(set2)-1;u++){
  				//printf("u1 %d\n",u);
  				sequence2 = (SEQUENCE_T*)arraylst_get(u,set2);
  				//printf("u3 %d\n",u);
  				tmp_score_t2=sequence2->best_score;
  				z=u;
  				previous_index2=u;
  				arraylst_add((SEQUENCE_T*)arraylst_get(z,set2),settwo);
  				while(((((SEQUENCE_T*)arraylst_get(z+1,set2))->best_score==((SEQUENCE_T*)arraylst_get(z,set2))->best_score))&&(end2!=TRUE)){
  					arraylst_add((SEQUENCE_T*)arraylst_get(z+1,set2),settwo);
  					printf("z %d\n",z);
  				//end of the second list with value in last index is equal to value in the previous index
  					if(z==arraylst_size(set2)-2){
  						//printf("egal");
  						end2=TRUE;
  						//printf("TRUE2 u%d\n",u);
  						printf("calculations of pvalue w %d and z %d for score_t1 %f and score_t2 %f\n",w,z,tmp_score_t,tmp_score_t2);
  						printf("arraylstone%d,arraylsttwo%d\n",arraylst_size(setone),arraylst_size(settwo));
  						arraylst_add((SEQUENCE_T*)arraylst_get(z+1,set2),settwo);
  						sequence2 = (SEQUENCE_T*)arraylst_get(z+1,set2);
  						tmp_score_t2=sequence2->best_score;
  						z=z+1;
  						current_index2=z;
  						//smotif=calculate_distance(setone,settwo,smotif,motif1,x_axis,bin_size,previous_index1,previous_index2,current_index1,current_index2);
  						compute_spacing_pvalues(x_axis, bin_size, 1, test_max, pvalue_cutoff,
  						  					  				        motif_evalue_cutoff,smotif);
  						tmp_pvalue=smotif->min_pvalue;
  						printf("best_pvalue %.75f\n",smotif->min_pvalue);
  						double *best_pvalue=&tmp_pvalue;
  						if(optimize){
  						  best_bin_size=optimize_binsize(smotif,best_pvalue,pvalue_cutoff,motif_evalue_cutoff,test_range,*motifs,*motifs_db,x_axis);
  						}
  						printf("best bin_size %d best_pvalue %.75f\n",best_bin_size,*best_pvalue);
  						//sequence2 = (SEQUENCE_T*)arraylst_get(z,set2);
  					  //printf("calculation of pvalue w %d and z %d for score_t1 %f and score_t2 %f\n",w,z,tmp_score_t,sequence2->best_score);
  					  break;

  					  //u=z;
  					}
  					else{
  						z++;
  						//printf("scoretwos %f and z %d\n",((SEQUENCE_T*)arraylst_get(z,set2))->best_score,z);
  						//u=z+1;
  						//printf("u2 %d\n",u);


  					}
  				//u=z;
  				}
  				//printf("z%d\n",z);
  			//end of the second list with value in last index is not equal to value in the previous index
  				if(z==arraylst_size(set2)-2){
  					printf("calculations of pvalue w %d and z %d for score_t1 %f and score_t2 %f\n",w,z,tmp_score_t,tmp_score_t2);
  					printf("arraylstone%d,arraylsttwo%d\n",arraylst_size(setone),arraylst_size(settwo));
  					arraylst_add((SEQUENCE_T*)arraylst_get(z+1,set2),settwo);
  					sequence2 = (SEQUENCE_T*)arraylst_get(z+1,set2);
  					tmp_score_t2=sequence2->best_score;
  					//printf("cool2\n");
  					z=z+1;
  					current_index2=z;
  					//smotif=calculate_distance(setone,settwo,smotif,motif1,x_axis,bin_size,previous_index1,previous_index2,current_index1,current_index2);
  					compute_spacing_pvalues(x_axis, bin_size, 1, test_max, pvalue_cutoff,
  					  				        motif_evalue_cutoff,smotif);
  					tmp_pvalue=smotif->min_pvalue;
  					printf("best_pvalue %.75f\n",smotif->min_pvalue);
  					double *best_pvalue=&tmp_pvalue;
  					if(optimize){
  					  best_bin_size=optimize_binsize(smotif,best_pvalue,pvalue_cutoff,motif_evalue_cutoff,test_range,*motifs,*motifs_db,x_axis);
  					}
  					printf("best bin_size %d best_pvalue %.75f\n",best_bin_size,*best_pvalue);
  					//printf("calculation of pvalue w %d and z %d for score_t1 %f and score_t2 %f\n",w,z+1,tmp_score_t,tmp_score_t2);
  				}
  				u=z;
  				current_index2=u;
  				printf("s%d and u%d \n",s,u);
  				smotif=calculate_distance(setone,settwo,smotif,motif1,x_axis,bin_size,previous_index1,previous_index2,current_index1,current_index2);
  				printf("pre1 %d cur1 %d pre2 %d cur2 %d\n",previous_index1,current_index1,previous_index2,current_index2);
  				compute_spacing_pvalues(x_axis, bin_size, 1, test_max, pvalue_cutoff,
  				        motif_evalue_cutoff,smotif);
  				tmp_pvalue=smotif->min_pvalue;
  				printf("best_pvalue %.75f\n",smotif->min_pvalue);
  				double *best_pvalue=&tmp_pvalue;
  				if(optimize){
  				  	best_bin_size=optimize_binsize(smotif,best_pvalue,pvalue_cutoff,motif_evalue_cutoff,test_range,*motifs,*motifs_db,x_axis);
  				}
  				printf("best bin_size %d best_pvalue %.75f\n",best_bin_size,*best_pvalue);
  				printf("calculations of pvalue w %d and z %d for score_t1 %f and score_t2 %f\n",w,z,tmp_score_t,tmp_score_t2);
  				printf("arraylstone%d,arraylsttwo%d\n",arraylst_size(setone),arraylst_size(settwo));
  			}
  			settwo=arraylst_create_sized(arraylst_size(set2));
  			end2=FALSE;

  			//previous_index1=current_index1
  		//printf("calculation of pvalue w %d and z %d for score_t1 %f and score_t2 %f\n",w,z,tmp_score_t,tmp_score_t2);
  		}
  	//change=FALSE;



  	//printf("calculation of pvalue w %d and z %d for score_t1 %f and score_t2 %f\n",w,z,tmp_score_t,tmp_score_t2);

  	//change=TRUE;
  	//sequence = (SEQUENCE_T*)arraylst_get(w+1,set1);
  	//sequence2 = (SEQUENCE_T*)arraylst_get(z+1,set1);
  	//tmp_score_t=sequence->best_score;
  	//tmp_score_t2=sequence2->best_score;
 //if((w>600)&&(z>600)){
  		change=FALSE;
  	}
  }
  	//if((w<arraylst_size(set1)-1)&&(z<arraylst_size(set2)-1)){
  	//	change=TRUE;
  	//}
  //}
  //for(k=0;k<17;k++){
  //	sequence = (SEQUENCE_T*)arraylst_get(k,setone);
  	//printf("scoreone %f\n",sequence->best_score);
  	//tmp_score_t=sequence->best_score;
 // }

  //for(l=0;l<17;l++){
  	//sequence2 = (SEQUENCE_T*)arraylst_get(l,settwo);
  	//printf("scoretwo %f\n",sequence2->best_score);
  	//tmp_score_t2=sequence2->best_score;

  //}
  /*
  for(size=1;size<=(x_axis-get_motif_trimmed_length(smotif->motif)+1);size++){
  	smotif=create_secondary_motif(x_axis, size, (MOTIF_DB_T*)arraylst_get(1,*motifs_db), (MOTIF_T*)arraylst_get(1,*motifs));
  	test_max = (int)(test_range / size) + (test_range % size ? 1 : 0);

  	for(k=0;k<arraylst_size(set1);k++){
  		sequence = (SEQUENCE_T*)arraylst_get(k,set1);
  		tmp_score_t=sequence->best_score;
  		for(l=0;l<arraylst_size(set2);l++){
  			sequence2 = (SEQUENCE_T*)arraylst_get(l,set2);
  			tmp_current_score_t2=sequence2->best_score;
  			//if(((SEQUENCE_T*)arraylst_get(l+1,set2))->best_score!=tmp_current_score_t2){

  			pos1=fabs(sequence->primary_match)+sequence->start;
  			pos2=fabs(sequence2->primary_match)+sequence2->start;
  			//if (pos1>pos2){
  			 // pos1+=1;
  			//}
  			//else{
  			//  pos2+=1;
  			//}
  			//define the sign of distance to know if the motif to compare is upstream or downstream of the first motif.
  			distance=((pos1)-(pos2));

  			//test if they are on the same chromosome
  			if (strcmp(sequence->chrom, sequence2->chrom) == 0){
  				//test if they are both on positive strand
  				if(sequence->primary_match>0 && sequence2->primary_match>0){
  			    //test the relative position of a motif with respect to the other.
  					if (distance>0){
  			      //test if distance is shorter than the length of the second motif, means that there is no overlap.
  						if(fabs(distance)>get_motif_trimmed_length(smotif->motif)){
  							//no overlap, and distance >0, so motif 2 is upstream of motif1 and distance need to be trimmed of motif2 length.
  			        distance-=get_motif_trimmed_length(smotif->motif);
  			        //test if absolute value of distance is between 0 and (distance defined by user - secondary motif size)
  			        if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
  			        	//here motif2 is upstream and on the same strand as motif1.
  			        	quad = LEFT;
  			          quad |= SAME;
  			          spacing = smotif->spacings+(quad);
  			          spacing->bins[(int)(fabs(distance) / size)] += 1;
  			          //printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);
  			          smotif->total_spacings += 1; //keep it to count how many spacings has been found.
  			          match=TRUE;
  			        }
  			      }
  						//overlap, distance is smaller than the motif2 size
  			      else{
  			      	overlap+=1;//get_motif_trimmed_length(smotif->motif)-fabs(distance);

  			      }
  					}
  			    //distance < 0 so motif2 is downstream
  			    else{
  			      //test if distance is shorter than the length of the first motif, means that there is no overlap.
  			      if(fabs(distance)>get_motif_trimmed_length(motif1)){
  			        //no overlap, and distance <0, so motif 2 is downstream of motif1 and distance need to be trimmed of motif1 length.
  			        distance+=get_motif_trimmed_length(motif1);
  			        //test if absolute value of distance is between 0 and (distance defined by user - secondary motif size)
  			        if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
  			          //here motif2 is downstream and on the same strand as motif1.
  			          quad = RIGHT;
  			          quad |= SAME;
  			          spacing = smotif->spacings+(quad);
  			          spacing->bins[(int)(fabs(distance) / size)] += 1;
  			          //printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);

  			          smotif->total_spacings += 1;// keep it to count how many spacings has been found.
  			          match=TRUE;

  			        }
  			      }
  			      else{
  			        //overlap, distance is smaller than the motif1 size
  			        overlap+=1;

  			      }
  			    }
  			  }
  			  //test if they are both on negative strand
  			  else if(sequence->primary_match<0 && sequence2->primary_match<0){
  			    if (distance>0){
  			      if(fabs(distance)>get_motif_trimmed_length(smotif->motif)){
  			        distance-=get_motif_trimmed_length(smotif->motif);
  			        if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
  			          //here motif2 is downstream and on the same strand as motif1.
  			          quad = RIGHT;
  			          quad |= SAME;
  			          spacing = smotif->spacings+(quad);
  			          spacing->bins[(int)(fabs(distance) / size)] += 1;
  			          //printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);
  			          smotif->total_spacings += 1;
  			          match=TRUE;

  			        }
  			      }
  			      else{
  			        overlap+=1;
  			      }
  			    }
  			    else{
  			      if(fabs(distance)>get_motif_trimmed_length(motif1)){
  			        distance+=get_motif_trimmed_length(motif1);
  			        if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
  			          //here motif2 is upstream and on the same strand as motif1.
  			          quad = LEFT;
  			          quad |= SAME;
  			          spacing = smotif->spacings+(quad);
  			          spacing->bins[(int)(fabs(distance) / size)] += 1;
  			          //printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);
  			          smotif->total_spacings += 1;
  			          match=TRUE;

  			        }
  			      }
  			      else{
  			        overlap+=1;
  			      }
  			    }
  			  }
  			  else if(sequence->primary_match<0 && sequence2->primary_match>0){
  			  	if (distance>0){
  			  		if(fabs(distance)>get_motif_trimmed_length(smotif->motif)){
  			  			distance-=get_motif_trimmed_length(smotif->motif);
  			  			if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
  			  				quad = RIGHT;
  			  				quad |= OPPO;
  			  				spacing = smotif->spacings+(quad);
  			  				spacing->bins[(int)(fabs(distance) / size)] += 1;
  			  				//printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);
  			  				smotif->total_spacings += 1;
  			  				match=TRUE;
  			  			}
  			  		}
  			  		else{
  			  			overlap+=1;
  			  		}
  			  	}
  			  	else{
  			  		if(fabs(distance)>get_motif_trimmed_length(motif1)){
  			  			distance+=get_motif_trimmed_length(motif1);
  			  			if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
  			  				//here motif2 is upstream and on the opposite strand as motif1.
  			  				quad = LEFT;
  			  				quad |= OPPO;
  			  				spacing = smotif->spacings+(quad);
  			  				spacing->bins[(int)(fabs(distance) / size)] += 1;
  			  				//printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);
  			  				smotif->total_spacings += 1;
  			  				match=TRUE;
  			  			}
  			  		}
  			  		else{
  			  			overlap+=1;
  			  		}
  			  	}
  			  }
  			  else{
  			  	if (distance>0){
  			  		if(fabs(distance)>get_motif_trimmed_length(smotif->motif)){
  			  			distance-=get_motif_trimmed_length(smotif->motif);
  			  			if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
  			  				quad = LEFT;
  			  				quad |= OPPO;
  			  				spacing = smotif->spacings+(quad);
  			  				spacing->bins[(int)(fabs(distance) / size)] += 1;
  			  				//printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);
  			  				smotif->total_spacings += 1;
  			  				match=TRUE;
  			  			}
  			  		}
  			  		else{
  			  			overlap+=1;
  			  		}
  			  	}
  			  	else{
  			  		if(fabs(distance)>get_motif_trimmed_length(motif1)){
  			  			distance+=get_motif_trimmed_length(motif1);
  			  			if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
  			  				quad = RIGHT;
  			  				quad |= OPPO;
  			  				spacing = smotif->spacings+(quad);
  			  				spacing->bins[(int)(fabs(distance) / size)] += 1;
  			  				//printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);
  			  				smotif->total_spacings += 1;
  			  				match=TRUE;
  			  			}
  			  		}
  			  		else{
  			  			overlap+=1;
  			  		}
  			  	}
  			  }

  			}

  		}


  	}

  	//int counts=0;
  	//int quad_opt_count = x_axis - get_motif_trimmed_length(smotif->motif) + 1;
  	//int quad_bin_count = (int)(quad_opt_count / size);

  	compute_spacing_pvalues(x_axis, size, 1, test_max, pvalue_cutoff,
  	      motif_evalue_cutoff,smotif);
  	printf("size %d,bestp_value%.75f\n",size,smotif->min_pvalue);


  	if((smotif->min_pvalue<tmp_pvalue)&&(smotif->min_pvalue!=0)){
  		tmp_pvalue=smotif->min_pvalue;
  		printf("tmp_pvalue %.75f\n",tmp_pvalue);
  		best_bin_size=size;

  	}
  }

  printf("best bin_size %d\n",best_bin_size);
  */
  //for each sequences in first set , search for a motif in sequences in second set with a spacing <150 bp (x-axis defined by user).
  smotif=create_secondary_motif(x_axis, bin_size, (MOTIF_DB_T*)arraylst_get(1,*motifs_db), (MOTIF_T*)arraylst_get(1,*motifs));
  test_max = (int)(test_range / bin_size) + (test_range % bin_size ? 1 : 0);

  /*
  for(k=0;k<arraylst_size(set1);k++){
  	sequence = (SEQUENCE_T*)arraylst_get(k,set1);
  	for(l=0;l<arraylst_size(set2);l++){
  		sequence2 = (SEQUENCE_T*)arraylst_get(l,set2);
  		pos1=fabs(sequence->primary_match)+sequence->start;
  		pos2=fabs(sequence2->primary_match)+sequence2->start;
  		//if (pos1>pos2){
  		//	pos1+=1;
  		//}
  		//else{
  		//	pos2+=1;
  		//}
  		//define the sign of distance to know if the motif to compare is upstream or downstream of the first motif.
  		distance=((pos1)-(pos2));

  		//test if they are on the same chromosome
  		if (strcmp(sequence->chrom, sequence2->chrom) == 0){
  			//test if they are both on positive strand
  			if(sequence->primary_match>0 && sequence2->primary_match>0){
  				//test the relative position of a motif with respect to the other.
  				if (distance>0){
  					//test if distance is shorter than the length of the second motif, means that there is no overlap.
  					if(fabs(distance)>get_motif_trimmed_length(smotif->motif)){
  						//no overlap, and distance >0, so motif 2 is upstream of motif1 and distance need to be trimmed of motif2 length.
  						distance-=get_motif_trimmed_length(smotif->motif);
  						//test if absolute value of distance is between 0 and (distance defined by user - secondary motif size)
  						if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
  							//here motif2 is upstream and on the same strand as motif1.
  							quad = LEFT;
  							quad |= SAME;
  							spacing = smotif->spacings+(quad);
  							spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
  							//printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);
  							smotif->total_spacings += 1; //keep it to count how many spacings has been found.
  							match=TRUE;
  						}
  					}
  					//overlap, distance is smaller than the motif2 size
  					else{
  						overlap+=1;//get_motif_trimmed_length(smotif->motif)-fabs(distance);

  					}
  				}
  				//distance < 0 so motif2 is downstream
  				else{
  					//test if distance is shorter than the length of the first motif, means that there is no overlap.
  					if(fabs(distance)>get_motif_trimmed_length(motif1)){
  						//no overlap, and distance <0, so motif 2 is downstream of motif1 and distance need to be trimmed of motif1 length.
  						distance+=get_motif_trimmed_length(motif1);
  						//test if absolute value of distance is between 0 and (distance defined by user - secondary motif size)
  						if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
  							//here motif2 is downstream and on the same strand as motif1.
  							quad = RIGHT;
  							quad |= SAME;
  							spacing = smotif->spacings+(quad);
  							spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
  							//printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);

  							smotif->total_spacings += 1;// keep it to count how many spacings has been found.
  							match=TRUE;

  						}
  					}
  					else{
  						//overlap, distance is smaller than the motif1 size
  						overlap+=1;

  					}
  				}
  			}
  			//test if they are both on negative strand
  			else if(sequence->primary_match<0 && sequence2->primary_match<0){
  				if (distance>0){
  					if(fabs(distance)>get_motif_trimmed_length(smotif->motif)){
  						distance-=get_motif_trimmed_length(smotif->motif);
  						if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
  							//here motif2 is downstream and on the same strand as motif1.
  							quad = RIGHT;
  							quad |= SAME;
  							spacing = smotif->spacings+(quad);
  							spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
  							//printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);
  							smotif->total_spacings += 1;
  							match=TRUE;

  						}
  					}
  					else{
  						overlap+=1;
  					}
  				}
  				else{
  					if(fabs(distance)>get_motif_trimmed_length(motif1)){
  						distance+=get_motif_trimmed_length(motif1);
  						if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
  							//here motif2 is upstream and on the same strand as motif1.
  							quad = LEFT;
  							quad |= SAME;
  							spacing = smotif->spacings+(quad);
  							spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
  							//printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);
  							smotif->total_spacings += 1;
  							match=TRUE;

  						}
  					}
  					else{
  						overlap+=1;
  					}
  				}
  			}
  			else if(sequence->primary_match<0 && sequence2->primary_match>0){
  				if (distance>0){
  					if(fabs(distance)>get_motif_trimmed_length(smotif->motif)){
  						distance-=get_motif_trimmed_length(smotif->motif);
  						if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
  							quad = RIGHT;
  							quad |= OPPO;
  							spacing = smotif->spacings+(quad);
  							spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
  							//printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);
  							smotif->total_spacings += 1;
  							match=TRUE;
  						}
  					}
  					else{
  						overlap+=1;
  					}
  				}
  				else{
  					if(fabs(distance)>get_motif_trimmed_length(motif1)){
  						distance+=get_motif_trimmed_length(motif1);
  						if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
  							//here motif2 is upstream and on the opposite strand as motif1.
  							quad = LEFT;
  							quad |= OPPO;
  							spacing = smotif->spacings+(quad);
  							spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
  							//printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);
  							smotif->total_spacings += 1;
  							match=TRUE;
  						}
  					}
  					else{
  						overlap+=1;
  					}
  				}
  			}
  			else{
  				if (distance>0){
  					if(fabs(distance)>get_motif_trimmed_length(smotif->motif)){
  						distance-=get_motif_trimmed_length(smotif->motif);
  						if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
  							quad = LEFT;
  							quad |= OPPO;
  							spacing = smotif->spacings+(quad);
  							spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
  							//printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);
  							smotif->total_spacings += 1;
  							match=TRUE;
  						}
  					}
  					else{
  						overlap+=1;
  					}
  				}
  				else{
  					if(fabs(distance)>get_motif_trimmed_length(motif1)){
  						distance+=get_motif_trimmed_length(motif1);
  						if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))&&fabs(distance)>0){
  							quad = RIGHT;
  							quad |= OPPO;
  							spacing = smotif->spacings+(quad);
  							spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
  							//printf("distance %f between match1:%d (locus1:%d) and match2:%d (locus2:%d)\n", fabs(distance),sequence->matches[i],pos1,sequence2->matches[j],pos2);
  							smotif->total_spacings += 1;
  							match=TRUE;
  						}
  					}
  					else{
  						overlap+=1;
  					}
  				}
  			}

  		}

  	}
  }
  */
  smotif=calculate_distance(set1,set2,smotif,motif1,x_axis,bin_size,0,0,arraylst_size(set1),arraylst_size(set2));
  compute_spacing_pvalues(x_axis, bin_size, 1, test_max, pvalue_cutoff,
        motif_evalue_cutoff,smotif);
  tmp_pvalue=smotif->min_pvalue;
  double *best_pvalue=&tmp_pvalue;
  //best_bin_size=bin_size;
  //printf("total spacing %d\n",smotif->total_spacings);
/*
  for (w=0;w<4;w++){
  	spacing = smotif->spacings+(w);
  	for (z=0;z<(int)((x_axis-get_motif_trimmed_length(smotif->motif)+1)/bin_size);z++){
  		printf("1 quad %d == bin%d\n",w,spacing->bins[z]);
  	}
  }
*/
/******************************************************
 * Optimize bin_size by building a new histogram
 * for each bin size by fuse the bin using the
 * histogram of bin size 1
 ******************************************************/

  if(optimize){
  	best_bin_size=optimize_binsize(smotif,best_pvalue,pvalue_cutoff,motif_evalue_cutoff,test_range,*motifs,*motifs_db,x_axis);
  	/*
  	SPACING_T *spacing2;
  	//int init_bin;
  	for(size=2;size<=(x_axis-get_motif_trimmed_length(smotif->motif)+1);size++){
  		smotif_test=create_secondary_motif(x_axis, size, (MOTIF_DB_T*)arraylst_get(1,*motifs_db), (MOTIF_T*)arraylst_get(1,*motifs));
  		test_max = (int)(test_range / size) + (test_range % size ? 1 : 0);
  		//printf("size %d\n",size);
  		for (w=0;w<4;w++){
  			spacing = smotif->spacings+(w);
  			spacing2 = smotif_test->spacings+(w);
  			//init_bin=0;
  			int b =0;
  			int k=0;
  			//printf("max_bin%d\n",(int)((x_axis-get_motif_trimmed_length(smotif->motif)+1)/size));
  			for (z=0;z<(int)((x_axis-get_motif_trimmed_length(smotif->motif)+1)/size);z++){
  				//printf("k %d and b %d\n",k,b);
  				//printf("1 quad %d == bin%d\n",w,spacing->bins[z]);
  				for(k=b;k<b+size;k++){
  					spacing2->bins[z]+=spacing->bins[k];
  					//smotif_test->total_spacings += 1;
  				}
  				//printf("k %d and b %d\n",k,b);
  				b+=size;
  				//printf("k %d and b %d\n",k,b);
  				//printf("2 quad %d == bin%d\n",w,spacing2->bins[z]);
  				//init_bin+=size;
  			}
  		}


  		smotif_test->total_spacings=smotif->total_spacings;
  		compute_spacing_pvalues(x_axis, size, 1, test_max, pvalue_cutoff,motif_evalue_cutoff,smotif_test);
  		//printf("size %d,bestp_value%.75f\n",size,smotif_test->min_pvalue);
  		//printf("total spacing %d\n",smotif_test->total_spacings);
  		if(smotif_test->min_pvalue < tmp_pvalue){
  			tmp_pvalue=smotif_test->min_pvalue;
  			//printf("tmp_pvalue %.75f\n",tmp_pvalue);
  			best_bin_size=size;

  		}
  		//printf("tmp_pvalue %.75f\n",tmp_pvalue);
  		//printf("best bin_size %d\n",best_bin_size);
  		 *
  		 */
  	//}
  	printf("best bin_size %d best_pvalue %.75f\n",best_bin_size,*best_pvalue);
  }
  //printf("best bin_size %d\n",best_bin_size);
  /*
  smotif_test=create_secondary_motif(x_axis, best_bin_size, (MOTIF_DB_T*)arraylst_get(1,*motifs_db), (MOTIF_T*)arraylst_get(1,*motifs));
  test_max = (int)(test_range / best_bin_size) + (test_range % best_bin_size ? 1 : 0);
  //printf("size %d\n",size);
  for (w=0;w<4;w++){
    spacing = smotif->spacings+(w);
    spacing2 = smotif_test->spacings+(w);
    //init_bin=0;
    int b =0;
    int k=0;
    //printf("max_bin%d\n",(int)((x_axis-get_motif_trimmed_length(smotif->motif)+1)/size));
    for (z=0;z<(int)((x_axis-get_motif_trimmed_length(smotif->motif)+1)/best_bin_size);z++){
    	//printf("k %d and b %d\n",k,b);
    	//printf("1 quad %d == bin%d\n",w,spacing->bins[z]);
    	for(k=b;k<b+best_bin_size;k++){
    		spacing2->bins[z]+=spacing->bins[k];
    		//smotif_test->total_spacings += 1;
    	}
    	//printf("k %d and b %d\n",k,b);
    	b+=best_bin_size;
    	//printf("k %d and b %d\n",k,b);
    	//printf("2 quad %d == bin%d\n",w,spacing2->bins[z]);
    	//init_bin+=size;
    }
  }
  smotif_test->total_spacings=smotif->total_spacings;
  compute_spacing_pvalues(x_axis, best_bin_size, 1, test_max, pvalue_cutoff,motif_evalue_cutoff,smotif_test);
  */



  //compute_spacing_pvalues(x_axis, bin_size, 1, test_max, pvalue_cutoff,
    //  motif_evalue_cutoff,smotif);

  smotif->loaded = TRUE;
  return smotif;
}



