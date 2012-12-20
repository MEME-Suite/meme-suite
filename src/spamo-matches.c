
#include <errno.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <unistd.h>

#include "binomial.h"
//#include "binary-search.h"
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
 * Note that the data attribute is destroyed separately
 **************************************************************************/
void destroy_sequence(void *sequence) {
  SEQUENCE_T *seq;

  seq = (SEQUENCE_T*)sequence;
  free(seq->name);
  free(seq);
}

/**************************************************************************
 * Used by create_secondary_motif to simplify the initialization of the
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
 * point the sequence_matches array is left unallocated. All p-values are
 * initialized to 1.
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
  if (bin < test_max) {
    pvalue = one_minus_binomial_cdf(prob, counts, smotif->total_spacings);
    // adjust p-value for multiple tests
    pvalue = exp(LOGEV(log(tests), log(pvalue)));
    smotif->spacings[quad].pvalues[bin] = pvalue;

    // record minimum pvalue over all possible spacings of secondary motif
    if (pvalue < smotif->min_pvalue) {
    	smotif->min_pvalue = pvalue;
    }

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
  //the number of bins in one quadrant (excluding a possible leftover bin)
  quad_bin_count = (int)(quad_opt_count / bin_size);
  //the number of spacings that don't fit in the full bins (the number that would go into the leftover bin)
  quad_leftover = quad_opt_count % bin_size;
  //the total number of possible values for spacings
  total_opt_count = quad_opt_count * 4;
  //prior probability of a bin that has bin_size possible spacings that could go into it
  general_prob = (double)bin_size / total_opt_count;
  //prior probability of the final bin that has less than bin_size possible spacings that could go into it
  leftover_prob = (double)quad_leftover / total_opt_count;
  //calculate the number of independent tests
  int independent_tests = 4 * (min(quad_bin_count,test_max) + (quad_leftover == 0 ? 0 : 1));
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
  double threshold, double motif_evalue_cutoff, SECONDARY_MOTIF_T *smotif, int num_score_test,int num_bin_test) {
  int quad_opt_count, quad_bin_count, quad_leftover, total_opt_count, i, j;
  double general_prob, leftover_prob;
  //the number of possible values for spacings in one quadrant
  quad_opt_count = margin - get_motif_trimmed_length(smotif->motif) + 1;
  //the number of bins in one quadrant (excluding a possible leftover bin)
  quad_bin_count = (int)(quad_opt_count / bin_size);
  //the number of spacings that don't fit in the full bins (the number that would go into the leftover bin)
  quad_leftover = quad_opt_count % bin_size;
  //the total number of possible values for spacings
  total_opt_count = quad_opt_count * 4;
  //prior probability of a bin that has bin_size possible spacings that could go into it
  general_prob = (double)bin_size / total_opt_count;
  //prior probability of the final bin that has less than bin_size possible spacings that could go into it
  leftover_prob = (double)quad_leftover / total_opt_count;
  //calculate the number of independent tests
  int independent_tests = (4 * (min(quad_bin_count,test_max) + (quad_leftover == 0 ? 0 : 1)))*num_score_test*num_bin_test;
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
 * Random_generator in a specific range
 **************************************************************************/
int GetRandom(int min, int max)
{
  static int Init = 0;
  int rc;

  if (Init == 0)
  {
    /*
     *  As Init is static, it will remember it's value between
     *  function calls.  We only want srand() run once, so this
     *  is a simple way to ensure that happens.
     */
    srand(time(NULL));
    Init = 1;
  }

  /*
   * Formula:
   *    rand() % N   <- To get a number between 0 - N-1
   *    Then add the result to min, giving you
   *    a random number between min - max.
   */
  rc = (rand() % (max - min + 1) + min);

  return (rc);
}
/**************************************************************************
 * convert matches into random matches
 **************************************************************************/
void convert_matches(
	ARRAYLST_T **random_sequence_trees,
	ARRAYLST_T *motifs,
	int num_set
) {
	RBTREE_T *random_matches_sequence;
	ARRAYLST_T *random_tree;
	ARRAY_T *prime_A, *prime_B;
	RBNODE_T *node, *node2, *next;
	int size_motif1,size_motif2,number_matches,range,i;
	SEQUENCE_T *sequence, *sequence2;
	sequence = (SEQUENCE_T*)mm_malloc(sizeof(SEQUENCE_T));
	random_tree=arraylst_create();

	for (node = rbtree_first(arraylst_get(num_set,*random_sequence_trees)); node != NULL; node = rbtree_next(node)) {
		size_motif1=get_motif_trimmed_length(arraylst_get(num_set,motifs));

		sequence = (SEQUENCE_T*)rbtree_value(node);
		range=(sequence->length)-get_motif_trimmed_length(arraylst_get(num_set,motifs));
	  for (i=0 ; i < sequence->number_match ; i++){
			int r;
			r = GetRandom(-range, range);
			sequence->matches[i]=r;

    }

	}
}

/**************************************************************************
 * Compares a key with an entry. The key is expected to be a pointer
 * to a double representing a spamo2 score. The entry is expected to be a
 * pointer to a double which also contains a spamo2 score. The two spamo2 scores
 * are compared and the function returns -1, 0 or 1 respectively if the
 * key's spamo2 score is smaller, equal to, or greater, than the entry's spamo2
 * score.
 **************************************************************************/
int bin_bsearch_compar_double(const void *key, const void *entry) {
  double score = *((double*)key);
  double score2 = *((double*)entry);
  if (score < score2) {
    return -1;
  } else if (score == score2) {
    return 0;
  }
  return 1;
}

/**************************************************************************
 * binary search for Spamo 2 to find a run that has the same score
 * or a score just larger than the key in entry in ARRAY_T.
 **************************************************************************/
int binary_search_array(double *key, ARRAY_T *array, int sizes, size_t size, int (*compar)(const void *, const void *)) {
  int low, high, mid, cmp;
  low = 0;
  high = sizes-1;
  while (low < high) {
    mid = low + ((high - low) / 2);
    if (compar(key, &(get_array_item(mid, array))) > 0) {
      low = mid + 1;
    } else {
      high = mid;
    }
  }
  if ((low < sizes) && (compar(key, &(get_array_item(low, array))) == 0)) {
    return low;
  } else {
    return -(low + 1);
  }
}
/**************************************************************************
 * Calculate distance between each matches, also calculates strand, and side
 * to create the histogram output. Used when the option --keepbestmatch is not
 * mentioned.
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
  BOOLEAN_T test,
  int shuffle

) {

  RBNODE_T *node, *node2, *next;
  int i,j,k,l,distance,distance2,pos1,pos2,quad,overlap;
  SEQUENCE_T *sequence, *sequence2;
  MOTIF_T  *motif1;
  ARRAY_T *prime_A;
  SECONDARY_MOTIF_T *smotif,*smotif1;
  SPACING_T *spacing;
  BOOLEAN_T match=FALSE;
  SECONDARY_MOTIF_T* smotif_for_test;

  smotif=create_secondary_motif(x_axis, bin_size, (MOTIF_DB_T*)arraylst_get(1,*motifs_db), (MOTIF_T*)arraylst_get(1,*motifs));
  motif1=(MOTIF_T*)arraylst_get(0,*motifs);
  overlap=0;
  if(shuffle!=0){
  	prime_A=allocate_array(shuffle);
  }
  for (k=0;k<1+shuffle;k++){

  	//fprintf(stderr, "shuffle=%d\n", shuffle);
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
		//fprintf(stderr, "k %d\n", k);
		if(k==0){

			compute_spacing_pvalues(x_axis, bin_size, 1, test_max, pvalue_cutoff,motif_evalue_cutoff,smotif);
			smotif1=smotif;
			//fprintf(stderr, "pv %.15f\n", smotif->min_pvalue);
		}
		else{

			compute_spacing_pvalues(x_axis, bin_size, 1, test_max, pvalue_cutoff,motif_evalue_cutoff,smotif);
			//fprintf(stderr, "pv %.15f\n", smotif->min_pvalue);
			set_array_item(i,smotif->min_pvalue,prime_A);

		}
		for (l=0;l<2;l++){
			convert_matches(sequence_trees,*motifs,l);
		}
		smotif=create_secondary_motif(x_axis, bin_size, (MOTIF_DB_T*)arraylst_get(1,*motifs_db), (MOTIF_T*)arraylst_get(1,*motifs));
  }

  if(shuffle!=0){
  	sort_array(FALSE,prime_A);
  	int index=binary_search_array(&smotif->min_pvalue,prime_A,shuffle,sizeof(ARRAY_T),bin_bsearch_compar_double);
  	smotif1->rank_pvalue=((double)(-index)/shuffle);
  	printf("rank_p_value %.2g",smotif1->rank_pvalue);
  	free_array(prime_A);
  }
  //smotif->sig_count=1;
  //smotif->sigs = mm_realloc(smotif->sigs, sizeof(SIGSPACE_T) * smotif->sig_count);
  //SIGSPACE_T *sig;
  //sig = smotif->sigs+(smotif->sig_count - 1);
  //sig->pvalue = 0;
  //sig->bin = 1;
  //sig->quad = 1;
  smotif1->loaded = TRUE;
  return smotif1;
}
/***************************************************************************
 * arraylst_compar_double
 * Can be passed to arraylst_qsort  as a comparator when
 * the items in the array are Sequence structure and key are int.
 ***************************************************************************/
int arraylst_compar_position(const void *v1, const void *v2) {
	const SEQUENCE_T *s1,*s2;
  s1 = *((SEQUENCE_T**)v1);
  s2 = *((SEQUENCE_T**)v2);
  if(s2->start>s1->start){
  	return -1;
  }
  else if(s2->start<s1->start){
  	return 1;
  }
  else{
  	return 0;
  }

}

/**************************************************************************
 * Compares a key with an entry. The key is expected to be a pointer
 * to a int representing a seauence start position. The entry is expected to be a
 * pointer to a int which also contains a sequence start position . The two spamo2 values
 * are compared and the function returns -1, 0 or 1 respectively if the
 * key's spamo2 score is smaller, equal to, or greater, than the entry's spamo2
 * score.
 **************************************************************************/
static int bin_bsearch_compar(const void *key, const void *entry) {
  int pos1 = *((int*)key);
  int pos2 = *((int*)entry);

  if (pos1 < pos2) {
    return -1;
  } else if (pos1 == pos2) {
    return 0;
  }
  return 1;
}


/**************************************************************************
 * binary search for Spamo to find a run that has the same score
 * or a score just larger in sequence in ARRAYLST.
 **************************************************************************/
static int binary_search(SEQUENCE_T *key, ARRAYLST_T *array, int sizes, size_t size, int (*compar)(const void *, const void *)) {
  int low, high, mid, cmp;
  low = 0;
  high = sizes-1;

  while (low < high) {

    mid = low + ((high - low) / 2);
    SEQUENCE_T *tmp=(SEQUENCE_T*)arraylst_get(mid, array);
    if (compar(&key->start, &tmp->start) > 0) {
      low = mid + 1;
    } else {
      high = mid;
    }

  }
  SEQUENCE_T *tmp2=(SEQUENCE_T *)arraylst_get(low, array);
  if ((low < sizes) && (compar(&key->start,&tmp2->start) == 0)) {
    return low;
  } else {
    return -(low + 1);
  }
}
static int arraylst_bin_Search(SEQUENCE_T *key,int(*compar)(const void *, const void *), ARRAYLST_T *arraylst){
	int index=binary_search(key,arraylst,arraylst_size(arraylst), sizeof(void*),compar);


	return index;

}
/**************************************************************************
 * Calculate distance between each matches, also calculates strand, and side
 * to create the histogram output.
 *
 **************************************************************************/

static SECONDARY_MOTIF_T* calculate_distance(
	ARRAYLST_T *initial_set1,
	ARRAYLST_T *initial_set2,
	SECONDARY_MOTIF_T *smotif,
	MOTIF_T  *motif1,
	int x_axis,
	int bin_size,
	int start1,
	int start2,
	int end1,
	int end2
){
	int h=0;
	//arraylst_qsort(arraylst_compar_position, initial_set1);
	//arraylst_qsort(arraylst_compar_position, initial_set2);
	//for (; h < arraylst_size(initial_set1); ++h) {
		// SEQUENCE_T *seq_tmp=(SEQUENCE_T*)arraylst_get(h,initial_set1);
		 //printf("start %d chrom%s\n",seq_tmp->start,seq_tmp->chrom);
	//}
	RBNODE_T *node, *node2, *next;
	int i,j,k,l,size,distance,distance2,pos1,pos2,quad,overlap,test_max,max_size;
	int sp=0;
	int r=0;
	SEQUENCE_T *sequence, *sequence2;
	SPACING_T *spacing;
	///*
	ARRAYLST_T *tmp = arraylst_create_sized(end2-start2);
	for(l=start2;l<end2;l++){
	arraylst_add((SEQUENCE_T*)arraylst_get(l,initial_set2),tmp);
	}
	l=0;
	arraylst_qsort(arraylst_compar_position, tmp);
	//*/
	for(k=start1;k<end1;k++){

	  sequence = (SEQUENCE_T*)arraylst_get(k,initial_set1);
	  ///*
	  int index=arraylst_bin_Search(sequence,bin_bsearch_compar,tmp);
	  if (index<0){
	  	index=-index-1;
	  }
	  if (index==0){
	  	index=1;
	  }

	  //printf("index %d size %d \n",index,arraylst_size(tmp));
	//*/
	  //for(l=start2;l<end2;l++){
	  for(l=index;l>index-2;l--){

	  	sequence2 = (SEQUENCE_T*)arraylst_get(l,tmp);
      pos1=fabs(sequence->primary_match)+sequence->start;
	  	pos2=fabs(sequence2->primary_match)+sequence2->start;

	  	//define the sign of distance to know if the motif to compare is upstream or downstream of the first motif.
	  	distance=((pos1)-(pos2));
	  	if (fabs(distance)<150){
	  		//printf("distance %d and \n pos1 %d and prim match %d and start1 %d \n pos2 %d and second match %d and start2 %d\n",distance, pos1, sequence->primary_match,sequence->start, pos2,sequence2->primary_match,sequence2->start);
	  		//printf("distance %d\n",distance);
	  	}


	    //test if they are on the same chromosome
	  	if (strcmp(sequence->chrom, sequence2->chrom) == 0){
	  			//test if they are both on positive strand
	  		if(sequence->primary_match>0 && sequence2->primary_match>0){
	  				//test the relative position of a motif with respect to the other.
	  			if (distance>0){
	  					//test if distance is shorter than the length of the second motif, means that there is no overlap.
	  				if(fabs(distance)>=get_motif_trimmed_length(smotif->motif)){
	  						//no overlap, and distance >0, so motif 2 is upstream of motif1 and distance need to be trimmed of motif2 length.
	  					distance-=get_motif_trimmed_length(smotif->motif)-1;
	  					//printf("distance %d\n",distance);
	  						//test if absolute value of distance is between 0 and (distance defined by user - secondary motif size)
	  					if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))){//&&fabs(distance)>0){
	  							//here motif2 is upstream and on the same strand as motif1.
	  						quad = LEFT;
	  						quad |= SAME;
	  						spacing = smotif->spacings+(quad);
	  						spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
                smotif->total_spacings += 1; //keep it to count how many spacings has been found.
	  						sp++;
	  						//printf("distance %d\n",distance);
	  							//match=TRUE;
	  					}
	  				}
	  					//overlap, distance is smaller than the motif2 size
	  				else{
	  					overlap+=1;

	  				}
	  			}
	  			//distance < 0 so motif2 is downstream
	  			else{
	  				//test if distance is shorter than the length of the first motif, means that there is no overlap.
	  				if(fabs(distance)>=get_motif_trimmed_length(motif1)){
	  					//no overlap, and distance <0, so motif 2 is downstream of motif1 and distance need to be trimmed of motif1 length.
	  					distance+=get_motif_trimmed_length(motif1)-1;
	  					//test if absolute value of distance is between 0 and (distance defined by user - secondary motif size)
	  					if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))){//&&fabs(distance)>0){
	  						//here motif2 is downstream and on the same strand as motif1.
	  						quad = RIGHT;
	  						quad |= SAME;
	  						spacing = smotif->spacings+(quad);
	  						spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
	  						smotif->total_spacings += 1;// keep it to count how many spacings has been found.
	  						sp++;
	  						//printf("distance %d\n",distance);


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
	  				if(fabs(distance)>=get_motif_trimmed_length(smotif->motif)){
	  					distance-=get_motif_trimmed_length(smotif->motif)-1;
	  					if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))){//&&fabs(distance)>0){
	  						//here motif2 is downstream and on the same strand as motif1.
	  						quad = RIGHT;
	  						quad |= SAME;
	  						spacing = smotif->spacings+(quad);
	  						spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
	  						smotif->total_spacings += 1;
	  						sp++;
	  						//printf("distance %d\n",distance);


	  					}
	  				}
	  				else{
	  					overlap+=1;
	  				}
	  			}
	  			else{
	  				if(fabs(distance)>=get_motif_trimmed_length(motif1)){
	  					distance+=get_motif_trimmed_length(motif1)-1;
	  					if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))){//&&fabs(distance)>0){
	  						//here motif2 is upstream and on the same strand as motif1.
	  						quad = LEFT;
	  						quad |= SAME;
	  						spacing = smotif->spacings+(quad);
	  						spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
	  						smotif->total_spacings += 1;
	  						//printf("distance %d\n",distance);
	  						sp++;


	  					}
	  				}
	  				else{
	  					overlap+=1;
	  				}
	  			}
	  		}
	  		else if(sequence->primary_match<0 && sequence2->primary_match>0){
	  			if (distance>0){
	  				if(fabs(distance)>=get_motif_trimmed_length(smotif->motif)){
	  					distance-=get_motif_trimmed_length(smotif->motif)-1;
	  					if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))){//&&fabs(distance)>0){
	  						quad = RIGHT;
	  						quad |= OPPO;
	  						spacing = smotif->spacings+(quad);
	  						spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
	  						smotif->total_spacings += 1;
	  						sp++;

	  					}
	  				}
	  				else{
	  					overlap+=1;
	  				}
	  			}
	  			else{
	  				if(fabs(distance)>=get_motif_trimmed_length(motif1)){
	  					distance+=get_motif_trimmed_length(motif1)-1;
	  					if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))){
	  						//here motif2 is upstream and on the opposite strand as motif1.
	  						quad = LEFT;
	  						quad |= OPPO;
	  						spacing = smotif->spacings+(quad);
	  						spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
	  						smotif->total_spacings += 1;
	  						sp++;
	  						//printf("distance %d\n",distance);

	  					}
	  				}
	 					else{
	 						overlap+=1;
	 					}
	 				}
	  		}
	  		else{
	  			if (distance>0){
	  				if(fabs(distance)>=get_motif_trimmed_length(smotif->motif)){
	  					distance-=get_motif_trimmed_length(smotif->motif)-1;
	  					if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))){
	  			  		quad = LEFT;
	  						quad |= OPPO;
	  						spacing = smotif->spacings+(quad);
	  						spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
	  						smotif->total_spacings += 1;
	  						sp++;
	  						//printf("distance %d\n",distance);

	  					}
	  				}
	  				else{
	  					overlap+=1;
	  				}
	  			}
	  			else{
	  				if(fabs(distance)>=get_motif_trimmed_length(motif1)){
	  					distance+=get_motif_trimmed_length(motif1)-1;
	  	  			if (fabs(distance)<=(x_axis-get_motif_trimmed_length(smotif->motif))){//&&fabs(distance)>0){
	  						quad = RIGHT;
	  						quad |= OPPO;
	  						spacing = smotif->spacings+(quad);
	  						spacing->bins[(int)(fabs(distance) / bin_size)] += 1;
	  						smotif->total_spacings += 1;
	  						sp++;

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
 * optimize the bin_size for the histogram output.
 *
 **************************************************************************/
int optimize_binsize(
	SECONDARY_MOTIF_T* smotif,
	double *tmp_pvalue,
	double pvalue_cutoff,
	double motif_evalue_cutoff,
	int test_range,
	int test_max,
	ARRAYLST_T *motifs,
	ARRAYLST_T *motifs_db,
	int x_axis,
	int number_of_score_tested,
	int number_of_bin_tested
){
	SECONDARY_MOTIF_T* smotif_test;
  SPACING_T *spacing,*spacing2;
  int w,z,best_bin_size;
  int size;
  best_bin_size=1;
  int numbin=0;

	for(size=1;size<(x_axis-get_motif_trimmed_length(smotif->motif)+1);size++){
	  smotif_test=create_secondary_motif(x_axis, size, (MOTIF_DB_T*)arraylst_get(1,motifs_db), (MOTIF_T*)arraylst_get(1,motifs));
	  //test_max = (int)(test_range / size) + (test_range % size ? 1 : 0);

	  for (w=0;w<4;w++){
	  	spacing = smotif->spacings+(w);
	  	spacing2 = smotif_test->spacings+(w);

	  	int b=0;
	  	int k=0;

	  	for (z=0;z<(int)((x_axis-get_motif_trimmed_length(smotif->motif)+1)/size);z++){
	  		numbin+=1;
	  		for(k=b;k<b+size;k++){
	  			//numbin+=1;
	  			spacing2->bins[z]+=spacing->bins[k];
	  		}
	  		b+=size;
	  	}
	  }

    smotif_test->total_spacings=smotif->total_spacings;
    //printf("numbin %d",numbin);
    compute_spacing_pvalues2(x_axis, size, 1, test_max, pvalue_cutoff,motif_evalue_cutoff,smotif_test,number_of_score_tested,number_of_bin_tested);
    /**/
    if (size==1){
    	*tmp_pvalue=smotif_test->min_pvalue;
    	best_bin_size=size;
    }
    /**/
	  if(smotif_test->min_pvalue < *tmp_pvalue){
	  	*tmp_pvalue=smotif_test->min_pvalue;
	  	best_bin_size=size;
    }
	}
	number_of_bin_tested=numbin;
	return best_bin_size;
}
/***************************************************************************
 * arraylst_compar_double
 * Can be passed to arraylst_qsort  as a comparator when
 * the items in the array are Sequence structure and key are double.
 ***************************************************************************/
int arraylst_compar_score(const void *v1, const void *v2) {
	const SEQUENCE_T *s1,*s2;
  s1 = *((SEQUENCE_T**)v1);
  s2 = *((SEQUENCE_T**)v2);
  if(s2->best_score>s1->best_score){
  	return 1;
  }
  else if(s2->best_score<s1->best_score){
  	return -1;
  }
  else{
  	return 0;
  }

}
int calculate_multiple_score_correction(ARRAYLST_T *best_score){
	double tmp_score=0.00;
  int numscore1=0;
	int numscore2=0;
	int i=0;
	int j=0;
	//sort the list of sequence by score using arraylst_qsort
	for (; i < arraylst_size(best_score); ++i) {
		int cpt=0;
		j=0;
	 	arraylst_qsort(arraylst_compar_score, (ARRAYLST_T*)arraylst_get(i,best_score));
	 	//calculate the number of different score tested in each sequence contained in each set for Bonferroni Correction
	 	for (; j < arraylst_size((ARRAYLST_T*)arraylst_get(i,best_score)); ++j) {
	 		SEQUENCE_T *seq_tmp=(SEQUENCE_T*)arraylst_get(j,(ARRAYLST_T*)arraylst_get(i,best_score));
		  	if (j!=0){
		 			if (tmp_score!=seq_tmp->best_score){
		 				cpt+=1;
	  				tmp_score=seq_tmp->best_score;
	  			}
		  	}
		  	else{
		  		double tmp_score= seq_tmp->best_score;
		  	}
	 	}
	 	if (i==0){
	 		numscore1=cpt;
		}
	 	else{
	 		numscore2=cpt;		 	}
	  }
	int numscoretested=numscore1*numscore2;

	return numscoretested;


}
/**************************************************************************
 * Calculate distance between each matches and compute Spacing p-value,
 * also optimize score and binsize if these options are declared.
 *
 **************************************************************************/
SECONDARY_MOTIF_T* process_distances_and_optimization(
	ARRAYLST_T **sequences_db,
  ARRAYLST_T **motifs,
  ARRAYLST_T **motifs_db,
  int x_axis,
  int *bin_size,
  double pvalue_cutoff,
  double motif_evalue_cutoff,
  int test_range,
  BOOLEAN_T test,
  ARRAYLST_T *best_score,
  BOOLEAN_T optimizeBinSize,
  BOOLEAN_T optimize_score,
  double *score1,
  double *score2
) {
	ARRAYLST_T *initial_set1,*initial_set2,*optimized_set1,*optimized_set2;
	MOTIF_T  *motif1;
	SECONDARY_MOTIF_T *smotif;
	int i,j,test_max,numscore,total_bin_tested;
	//boolean for the three while loop.
	BOOLEAN_T change=TRUE;
	BOOLEAN_T end_list1=FALSE;
	BOOLEAN_T end_list2=FALSE;
	//get the two arraylists sorted by match score.
  initial_set1=(ARRAYLST_T*)arraylst_get(0,best_score);
  initial_set2=(ARRAYLST_T*)arraylst_get(1,best_score);
  motif1=(MOTIF_T*)arraylst_get(0,*motifs);
  int best_bin_size=0;
  //variables to store each value relative to the tmp optimized point.
  double tmp_pvalue=1.0;
  double best_of_best_pvalue=1.0;
  int index1=arraylst_size(initial_set1)-1;
  int index2=arraylst_size(initial_set2)-1;
  //array list containing the sequences over a certain score threshold.
  optimized_set1=arraylst_create_sized(arraylst_size(initial_set1));
  optimized_set2=arraylst_create_sized(arraylst_size(initial_set2));
  //counter to perform score optimization
  int w=0;
  int z=0;
  int s=0;
  int u=0;
  //the start and the end index for each set to estimate where the optimization algorithm is stopped.
  int previous_index1=0;
  int previous_index2=0;
  int current_index1=0;
  int current_index2=0;
  int best_bin=1;



  test_max = (int)(test_range / *bin_size) + (test_range % *bin_size ? 1 : 0);


  if(optimizeBinSize){
    	int cnt=1;
    	total_bin_tested=0;
    	for(cnt=1; cnt<x_axis-get_motif_trimmed_length((MOTIF_T*)arraylst_get(1,*motifs))+1;cnt++){
    		//harmonic series
    		total_bin_tested+=((4*x_axis-get_motif_trimmed_length((MOTIF_T*)arraylst_get(1,*motifs))+1)/cnt)+((x_axis-get_motif_trimmed_length((MOTIF_T*)arraylst_get(1,*motifs))+1)%cnt==0 ? 0 : 1);
    	}
  }
  else{
  	total_bin_tested=1;
  }


  if(optimize_score){
  	numscore=calculate_multiple_score_correction(best_score);
  	//printf("score_correction %d \n",numscore);
  	//while set1 is not finished
  	while(change){
  		//read through array list for set1
  		for (s=0;s<arraylst_size(initial_set1)-1;s++){

  			w=s;
  			arraylst_add((SEQUENCE_T*)arraylst_get(w,initial_set1),optimized_set1);
  			previous_index1=0;
  			smotif=create_secondary_motif(x_axis,*bin_size, (MOTIF_DB_T*)arraylst_get(1,*motifs_db), (MOTIF_T*)arraylst_get(1,*motifs));
  			//continue while scores are identical.
  			while(((((SEQUENCE_T*)arraylst_get(w+1,initial_set1))->best_score==((SEQUENCE_T*)arraylst_get(w,initial_set1))->best_score))&&(end_list1!=TRUE)){
  				//end of the first list with value in last index is equal to value in the previous index
  				if(w==arraylst_size(initial_set1)-2){
  					end_list1=TRUE;
  					arraylst_add((SEQUENCE_T*)arraylst_get(w+1,initial_set1),optimized_set1);
  					w=w+1;
  					current_index1=w;
  					break;
  				}
  				//add the sequence with same score in optimized set1
  				else{
  					arraylst_add((SEQUENCE_T*)arraylst_get(w+1,initial_set1),optimized_set1);
  					w++;
  				}
        }
  			//end of the first list with value in last index is not equal to value in the previous index
  			if(w==arraylst_size(initial_set1)-2){
  				arraylst_add((SEQUENCE_T*)arraylst_get(w+1,initial_set1),optimized_set1);
  				w=w+1;
  				current_index1=w;
  			}
  			s=w;
  			//keep the index where the while in loop 1 stopped
  			current_index1=s;
  			//read through array list for set2
  			for (u=0;u<arraylst_size(initial_set2)-1;u++){

  		    z=u;
  				previous_index2=u;
  				arraylst_add((SEQUENCE_T*)arraylst_get(z,initial_set2),optimized_set2);
  				//continue while scores are identical.
  				while(((((SEQUENCE_T*)arraylst_get(z+1,initial_set2))->best_score==((SEQUENCE_T*)arraylst_get(z,initial_set2))->best_score))&&(end_list2!=TRUE)){

  				//end of the second list with value in last index is equal to value in the previous index
  					if(z==arraylst_size(initial_set2)-2){
  						end_list2=TRUE;
  						arraylst_add((SEQUENCE_T*)arraylst_get(z+1,initial_set2),optimized_set2);
  						z=z+1;
  						current_index2=z;
  						break;
  					}
  					//add the sequence with same score in optimized set 2
  					else{
  						arraylst_add((SEQUENCE_T*)arraylst_get(z+1,initial_set2),optimized_set2);
  						z++;
  					}
  				}
  				//end of the second list with value in last index is not equal to value in the previous index
  				if(z==arraylst_size(initial_set2)-2){
  					arraylst_add((SEQUENCE_T*)arraylst_get(z+1,initial_set2),optimized_set2);
  					z=z+1;
  					current_index2=z;
  				}
  				u=z;
  				//keep tracks of the last index for the next run
  				current_index2=u;
  				smotif=calculate_distance(optimized_set1,optimized_set2,smotif,motif1,x_axis,*bin_size,0,previous_index2,arraylst_size(optimized_set1),arraylst_size(optimized_set2));
  				compute_spacing_pvalues2(x_axis, *bin_size, 1, test_max, pvalue_cutoff, motif_evalue_cutoff, smotif,numscore, total_bin_tested);
  				tmp_pvalue=smotif->min_pvalue;
  				smotif->min_pvalue=BIG;
  				double *best_pvalue=&tmp_pvalue;

  				if(optimizeBinSize){
  				  	best_bin_size=optimize_binsize(smotif,best_pvalue,pvalue_cutoff,motif_evalue_cutoff,test_range,test_max,*motifs,*motifs_db,x_axis,numscore, total_bin_tested);
  				}
  				//after p-value calculation, compare with the best p-value found until now.
  				if (*best_pvalue<best_of_best_pvalue){

  					best_of_best_pvalue=*best_pvalue;
  					*score1=((SEQUENCE_T*)arraylst_get(s,initial_set1))->best_score;
  					*score2=((SEQUENCE_T*)arraylst_get(s,initial_set1))->best_score;


  				  if(optimizeBinSize){
  				  	best_bin=best_bin_size;
  				  }
  				  //else{
  				  	//best_bin=*bin_size;
  				  //}

  				  //memorize the two index in each set where the best p-value was found.
  				  index1=arraylst_size(optimized_set1);
  				  index2=arraylst_size(optimized_set2);
  				}

  			}


  			//reset the second array list optimized set 2 to restart with new threshold in set 1.
  			optimized_set2=arraylst_create_sized(arraylst_size(initial_set2));
  			end_list2=FALSE;

  		}
  		change=FALSE;
  	}
  	//create a new motif structure
  	smotif=create_secondary_motif(x_axis, best_bin, (MOTIF_DB_T*)arraylst_get(1,*motifs_db), (MOTIF_T*)arraylst_get(1,*motifs));

  	test_max = (int)(test_range / best_bin) + (test_range % best_bin ? 1 : 0);

  	//calculate the number of sequences to remove after optimization using the new subset of sequence
  	int nomatch1=arraylst_size(initial_set1)-(index1);
  	int nomatch2=arraylst_size(initial_set2)-(index2);

  	//modify the number of sequences excluded in sequence database for each set.
  	((SEQUENCE_DB_T*)arraylst_get(0,*sequences_db))->excluded_nomatch += nomatch1;
  	((SEQUENCE_DB_T*)arraylst_get(1,*sequences_db))->excluded_nomatch += nomatch2;

  	//calculate distance between match in each sequence for each set.
  	smotif=calculate_distance(initial_set1,initial_set2,smotif,motif1,x_axis,best_bin,0,0,index1,index2);
    compute_spacing_pvalues2(x_axis, best_bin, 1, test_max, pvalue_cutoff,motif_evalue_cutoff,smotif,numscore, total_bin_tested);
  	*bin_size=best_bin;



  }
  else{

  	smotif=create_secondary_motif(x_axis, *bin_size, (MOTIF_DB_T*)arraylst_get(1,*motifs_db), (MOTIF_T*)arraylst_get(1,*motifs));
  	test_max = (int)(test_range / *bin_size) + (test_range % *bin_size ? 1 : 0);
  	smotif=calculate_distance(initial_set1,initial_set2,smotif,motif1,x_axis,*bin_size,0,0,arraylst_size(initial_set1),arraylst_size(initial_set2));
  	compute_spacing_pvalues(x_axis, *bin_size, 1, test_max, pvalue_cutoff,motif_evalue_cutoff,smotif);
  	tmp_pvalue=smotif->min_pvalue;
  	double *best_pvalue=&tmp_pvalue;



  	if(optimizeBinSize){


  		best_bin_size=optimize_binsize(smotif,best_pvalue,pvalue_cutoff,motif_evalue_cutoff,test_range,test_max,*motifs,*motifs_db,x_axis,1,total_bin_tested);
  	  //best_bin_size=optimize_binsize(smotif,best_pvalue,pvalue_cutoff,motif_evalue_cutoff,test_range,test_max,*motifs,*motifs_db,x_axis,num_bintested);
  	  smotif=create_secondary_motif(x_axis, best_bin_size, (MOTIF_DB_T*)arraylst_get(1,*motifs_db), (MOTIF_T*)arraylst_get(1,*motifs));
  	  //test_max = (int)(test_range / best_bin_size) + (test_range % best_bin_size ? 1 : 0);
  	  smotif=calculate_distance(initial_set1,initial_set2,smotif,motif1,x_axis,best_bin_size,0,0,arraylst_size(initial_set1),arraylst_size(initial_set2));
  	  compute_spacing_pvalues2(x_axis, best_bin_size, 1, test_max, pvalue_cutoff,motif_evalue_cutoff,smotif,1, total_bin_tested);
  	  *bin_size=best_bin_size;
  	  //adjust p-value only for total number bin size tested.
  	  //smotif->min_pvalue= exp(LOGEV(log(total_bin_tested), log(smotif->min_pvalue)));
  	}

  }
  smotif->rank_pvalue=1.0;
  smotif->loaded = TRUE;
  return smotif;
}



