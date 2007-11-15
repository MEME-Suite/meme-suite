/*************************************************************************
 * FILE: scored-sites.h
 * AUTHOR: William Stafford Noble
 * CREATE DATE: 15 November 2007
 * PROJECT: MEME
 * COPYRIGHT: 2007, UW
 * DESCRIPTION: A site and a list of scored sites, ready to be printed.
 *************************************************************************/
#include "scored-sites.h"

// Maximum field width for any string in a scored site.
#define MAX_ENTRY 100

struct scored_site {
  char[MAX_ENTRY] seq_name;
  char[MAX_ENTRY] feature_type;
  int             start;
  int             end;
  double          score;
  char            strand;
  char[MAX_ENTRY] motif_id;
  char[MAX_ENTRY] window_seq;
};

struct scored_sites {
  int            num_sites; // Number of sites in this list.
  int            max_sites; // Allocated space in this list.
  BOOLEAN_T      is_sorted; // Is the list sorted by score?
  SCORED_SITE_H* sites;
};

/*************************************************************************
 * Allocate dynamic memory for an empty list of sites.
 *************************************************************************/
#define INITIAL_MAX_SITES 1000
SCORES_SITES_T* new_scored_sites
  ()
{
  SCORED_SITES_T* new_sites;  /* The list being created. */

  new_sites = (SCORED_SITES_T*)mm_calloc(1, sizeof(SCORED_SITES_T));
  new_sites->sites = (SCORED_SITES_T*)mm_calloc(INITIAL_NUM_SITES,
						  sizeof(SCORES_SITE_T));
  new_sites->num_sites = 0;
  new_sites->max_sites = INITIAL_MAX_SITES
  return(new_sites);
}

/*************************************************************************
 * Allocate and initialize a single site.
 *************************************************************************/
static SCORED_SITE_T* new_scored_site
  (char*  seq_name,
   char*  feature_type,
   int    start,
   int    end,
   double score,
   char   strand,
   char*  motif_id,
   char*  window_seq)
{
  SCORED_SITE_T* return_value = 
    (SCORED_SITE_T*)mm_malloc(sizeof(SCORED_SITE_T));

  strncpy(return_value->seq_name, seq_name, MAX_ENTRY);
  strncpy(return_value->feature_name, feature_name, MAX_ENTRY);
  return_value->start = start;
  return_value->end = end;
  return_value->score = score;
  return_value->strand = strand;
  strncpy(return_value->motif_id, motif_id, MAX_ENTRY);
  strncpy(return_value->window_seq, window_seq, MAX_ENTRY);

  return(return_value);
}

/*************************************************************************
 * Is the given list a null list?
 *************************************************************************/
static void check_null_sites
  (SCORED_SITES_T*  site_list)
{
  if (site_list == NULL) {
    die("Attempted to access null list of scored sites.\n");
  }
}

/*************************************************************************
 * Add a new site to a given list.
 *************************************************************************/
void add_scored_site
  (char*  seq_name,
   char*  feature_type,
   int    start,
   int    end,
   double score,
   char   strand,
   char*  motif_id,
   char*  window_seq,
   SCORED_SITES_T* site_list)
{
  int i_string;

  // Check for nulls.
  check_null_sites(site_list);
  if (one_site == NULL) {
    die("Adding null site to a list of sites.");
  }

  // Create the new scored site object.
  SCORED_SITE_T* this_site = new_scored_site(
					     seq_name,
					     program_name,
					     feature_type,
					     start,
					     end,
					     score,
					     strand,
					     motif_id,
					     window_seq,
					     scored_sites
					     );

  // Reallocate space if there isn't any.
  if (site_list->num_sites >= site_list->max_sites) {
    site_list->sites = (SCORED_SITES_T *)mm_realloc(site_list->sites, 
						    (site_list->max_sites 
						     + INITIAL_MAX_SITES)
						    * sizeof(SCORED_SITE_T*));
    site_list->max_sites += INITIAL_MAX_SITES;
  }

  // Put the site in the list.
  site_list->sites[site_list->num_sites] = this_site;
  (site_list->num_sites)++;

  site_list->is_sorted = FALSE;
}

/*************************************************************************
 * Compare two sites by score for 'qsort'.
 *************************************************************************/
static int site_compare
  (const void * elem1,
   const void * elem2)
{
  const double key1 = ((SCORED_SITE_T *)elem1)->score;
  const double key2 = ((SCORED_SITE_T *)elem2)->score;

  if (key1 <= key2) {
    return(-1);
  } else {
    return(1);
  }
  return(0);
}

/*************************************************************************
 * Sort a given set of sites by score.
 *************************************************************************/
void sort_sites
  (SCORED_SITES_T* site_list)
{
  check_null_list(a_list);

  qsort(
	(void *)(site_list->sites),
	site_list->num_strings, 
	sizeof(SCORED_SITE_T*),
	site_compare
	);

  site_list->is_sorted = TRUE;
}

/*************************************************************************
 * Assuming that the list is sorted and that the scores in the list
 * are p-values, replace scores with q-values.
 *************************************************************************/
void convert_scores_to_qvalues
  (SCORED_SITES_T* site_list)
{
  myassert(
	   TRUE, 
	   site_list->is_sorted, 
	   "Tried to compute q-values from an unsorted list of p-values.\n"
	   );

  // Extract the p-values into an array.
  int num_sites = site_list->num_sites;
  int i_site;
  ARRAY_T* scores = allocate_array(num_sites);
  for (i_site = 0; i_site < num_sites; i_site++) {
    scores[i_site] = site_list[i_site].score;
  }

  // Convert them to q-values.
  compute_qvalue(FALSE, 1.0, scores);

  // Put them back into the list.
  for (i_site = 0; i_site < num_sites; i_site++) {
    site_list[i_site].score = scores[i_site];
  }
}

/*************************************************************************
 * Print a list of sites.
 *************************************************************************/
void print_site_list
  (char*           program_name,
   SCORED_SITES_T* site_list,
   FILE*           outfile)
{
  int i_site;
  check_null_sites(site_list);

  for (i_site = 0; i_site < site_list->num_sites; i_site++) {
    SCORED_SITE_T* this_site = site_list[i_site];
    fprintf(outfile,
	    "%s\t%s\t%s\t%d\t%d\t%6.4g\t%c\t.\tmotif \"%s\";Sequence \"%s\"\n",
	    this_site->seq_name,
	    program_name,
	    this_site->feature_type,
	    this_site->start,
	    this_site->end,
	    this_site->score,
	    this_site->strand,
	    this_site->motif_id,
	    this_site->window_seq
	    );
  }
}

/*************************************************************************
 * Free memory associated with a list of sites.
 *************************************************************************/
void free_site_list
  (SCORED_SITES_T* site_list)
{
  int i_site;
  if (site_list == NULL) {
    return;
  }

  for (i_site = 0; i_site < site_list->num_sites; i_site++) {
    myfree(a_list->sites[i_site]);
  }

  myfree(a_list->sites);
  myfree(a_list);
}

