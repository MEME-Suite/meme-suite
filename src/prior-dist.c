#include "array.h"
#include "utils.h"

typedef struct psp_dist {
  double min;
  double max;
  ARRAY_T *dist;
} PRIOR_DIST_T;

/***********************************************************************
 * Create a new PRIOR_DIST_T object by reading the distribution 
 * from a file.
 ***********************************************************************/
PRIOR_DIST_T *new_prior_dist(const char *filename) {
    
  PRIOR_DIST_T *prior_dist = mm_malloc(sizeof(PRIOR_DIST_T));
  prior_dist->dist = read_array_from_file(filename);
  prior_dist->min = get_array_minimum(prior_dist->dist);
  prior_dist->max = get_array_maximum(prior_dist->dist);
  return prior_dist;
}

/***********************************************************************
 * Free a PRIOR_DIST_T object.
 ***********************************************************************/
void free_prior_dist(PRIOR_DIST_T *prior_dist) {
  free_array(prior_dist->dist);
  myfree(prior_dist);
}
