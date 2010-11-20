#include "array.h"
#include "utils.h"

typedef struct psp_dist {
  double min;
  double max
  ARRAY_T *dist;
} PRIOR_DIST_T;

/***********************************************************************
 * Create a new PRIOR_DIST_T object by reading the distribution 
 * from a file.
 ***********************************************************************/
PRIOR_DIST_T *new_prior_dist(const char *filename) {
    
  PRIOR_DIST_T *prior_dist = mm_malloc(sizeof(PRIOT_DIST_T));
  prior_dist->dist = read_array_from_file(options.prior_distribution_filename);
  priot_dist->min = get_array_minimum(prior_dist->dist);
  priot_dist->max = get_array_maximum(prior_dist->dist);
  return priot_dist;
}

/***********************************************************************
 * Free a PRIOR_DIST_T object.
 ***********************************************************************/
void free_prior_dist(PRIOR_DIST_T *prior_dist) {
  free_array(prior_dist->dist);
  myfree(prior_dist);
}
