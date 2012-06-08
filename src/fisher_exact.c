/********************************************************************
 * FILE: fisher_exact.c
 * AUTHOR: Robert McLeay
 * CREATE DATE: 9/10/2008
 * PROJECT: MEME suite
 * COPYRIGHT: 2008, Robert McLeay
 *
 * This is a log space version of the fisher exact test.
 * It does not use a gamma table.
 * Algorithmic order is O( max(b-a ; d-c)*n + n)
********************************************************************/

#include "fisher_exact.h"
#include <math.h>
#include <stdlib.h>

// Global constants for hypergeometric computation
#define _log_zero (-1e10)		// Zero on the log scale.
#define _log_small (-0.5e10)		// Threshold below which everything is zero
double _log_sprob;
double _sn;
double _sn11;
double _sn1_;
double _sn_1;
double _log10;
double _log0_99999999;
double _log1_00000001;
double _mm_nats;

// Prototypes.
double logx(double loge_val, int prec);
double lngamm(int z);
double log_sum1(double logx, double logy);
double log_sum(double logx, double logy);
double lnfact(int n);
double lnbico(int n, int k);
double log_hyper_323(int n11, int n1_, int n_1, int n);
double log_hyper0(int n11i, int n1_i, int n_1i, int ni);
double log_hyper(int n11);

void fisher_exact_init(int len) {
  double* p;
  int i;

  p = malloc(sizeof(double) * (len + 1));
  p[0] = 0;
  for (i = 1; i <= len; i++) {
    p[i] = log(i) + p[i - 1];
    //fprintf(stderr, "%i: %g\n", i, p[i]);
  }
  log_factorial = p;
}

double* fisher_exact_get_log_factorials() {
  return log_factorial;
}

double fet(int a, int b, int c, int d) {
  return exp(log_factorial[a + b] + log_factorial[c + d] + log_factorial[a + c] + log_factorial[b + d] - (log_factorial[a + b + c + d] + log_factorial[a] + log_factorial[b] + log_factorial[c] + log_factorial[d]));
}

void fisher_exact(int a, //x[0,0]
    int b, //x[0,1]
    int c, //x[1,0]
    int d, //x[1,1]
    double* two, //two-tailed p-value (out)
    double* left, //one-tailed left p-value (out)
    double* right, //one-tailed right p-value (out)
    double* p //exact p-value of this matrix (out)
    ) {

  int tmpa, tmpb, tmpc, tmpd; //used for modifying the tables to be more 'extreme'.

  double tmpp;

  *two = *left = *right = *p = tmpp = 0;

  *p = fet(a, b, c, d);

  tmpa = a;
  tmpb = b;
  tmpc = c;
  tmpd = d;
  *left = *p; //for the current state
  while (tmpa != 0 && tmpd != 0) {
    tmpa--;
    tmpb++;
    tmpc++;
    tmpd--;
    tmpp = fet(tmpa, tmpb, tmpc, tmpd);
    if (tmpp <= *p)
      *left += tmpp;
  }

  //reset to go the other way (right)
  tmpa = a;
  tmpb = b;
  tmpc = c;
  tmpd = d;
  *two = *left;
  while (tmpb != 0 && tmpc != 0) {
    tmpa++;
    tmpb--;
    tmpc--;
    tmpd++;
    tmpp = fet(tmpa, tmpb, tmpc, tmpd);
    if (tmpp <= *p)
      *two += tmpp;
  }

  *right = 1 - *left + *p;
}

void fisher_exact_destruct() {
  free(log_factorial);
}

// Return the correct value of a log number
double logx(double loge_val, int prec) {
  double log10_val, e, m;
  log10_val = loge_val / log(10);
  e = floor(log10_val);
  m = pow(10.0, (log10_val - e));
  if ((m + (0.5 * pow(10, -prec))) >= 10) {
    m = 1;
    e += 1;
  }
  return m * pow(10, e);
}

// Log gamma function using continued fractions
double lngamm(int z) {
  double x = 0.0;
  x = x + 0.1659470187408462e-06 / (z + 7.0);
  x = x + 0.9934937113930748e-05 / (z + 6.0);
  x = x - 0.1385710331296526 / (z + 5.0);
  x = x + 12.50734324009056 / (z + 4.0);
  x = x - 176.6150291498386 / (z + 3.0);
  x = x + 771.3234287757674 / (z + 2.0);
  x = x - 1259.139216722289 / (z + 1.0);
  x = x + 676.5203681218835 / (z);
  x = x + 0.9999999999995183;
  return log(x) - 5.58106146679532777 - z + (z - 0.5) * log(z + 6.5);
}

//FIXME: log_sum, lnfact should be macros for speed!!!
// Routines for computing the logarithm of a sum in log space.
double my_exp(double x) {
  if (x < _log_small) {
    return(0.0);
  } else {
    return(exp(x));
  }
} 

double log_sum1(double logx, double logy) {
  if (logx - logy > _mm_nats) {
    return logx;
  }
  else {
    return logx + log(1 + my_exp(logy - logx));
  }
}

double log_sum(double logx, double logy) {
  if (logx > logy) {
    return log_sum1(logx, logy);
  }
  else {
    return log_sum1(logy, logx);
  }
}

// Log n! computed using gamma function
double lnfact(int n) {
  if (n <= 1) {
    return 0;
  }
  return lngamm(n + 1.0);
}

// Log binomial coefficient n choose k
double lnbico(int n, int k) {
  return lnfact(n) - lnfact(k) - lnfact(n - k);
}

double log_hyper_323(int n11, int n1_, int n_1, int n) {
  return lnbico(n1_, n11) + lnbico(n - n1_, n_1 - n11) - lnbico(n, n_1);
}

double log_hyper0(int n11i, int n1_i, int n_1i, int ni) {
  if (!((n1_i | n_1i | ni) != 0)) {
    if (!(n11i % 10 == 0)) {
      if (n11i == _sn11 + 1) {
        _log_sprob = _log_sprob + log(((_sn1_ - _sn11) / n11i) * ((_sn_1 - _sn11) / (n11i + _sn - _sn1_ - _sn_1)));
        _sn11 = n11i;
        return _log_sprob;
      }
      if (n11i == _sn11 - 1) {
        _log_sprob = _log_sprob + log(((_sn11) / (_sn1_ - n11i)) * ((_sn11 + _sn - _sn1_ - _sn_1) / (_sn_1 - n11i)));
        _sn11 = n11i;
        return _log_sprob;
      }
    }
    _sn11 = n11i;
  }
  else {
    _sn11 = n11i;
    _sn1_ = n1_i;
    _sn_1 = n_1i;
    _sn = ni;
  }
  _log_sprob = log_hyper_323(_sn11, _sn1_, _sn_1, _sn);
  return _log_sprob;
}

double log_hyper(int n11) {
  return log_hyper0(n11, 0, 0, 0);
}

/*
 * Main function for hypergeomteric computation with:
 *   a1: red balls - red balls drawn
 *   a2: red balls drawn
 *   b1: green balls - green balls drawn
 *   b2: green balls drawn
 * Returns Pr(green balls drawn >= b2)
 */
static double log_getFETprob(int a1, int a2, int b1, int b2) {
  _log_sprob = 0;
  _sn = 0;
  _sn11 = 0;
  _sn1_ = 0;
  _sn_1 = 0;
  _log10 = log(10);
  _log0_99999999 = log(0.9999999);
  _log1_00000001 = log(1.00000001);
  _mm_nats = log(-_log_zero);
  double log_sless = _log_zero;
  double log_sright = _log_zero;
  double log_sleft = _log_zero;
  double log_slarg = _log_zero;
  int n = a1 + a2 + b1 + b2;
  int row1 = a1 + a2;
  int col1 = a1 + b1;
  int max = row1;
  if (col1 < max) {
    max = col1;
  }
  int min = row1 + col1 - n;
  if (min < 0)
    min = 0;

  double log_prob_fisher = log_hyper0(a1, row1, col1, n);
  log_sleft = _log_zero;
  double log_p = log_hyper(min);

  int i = min + 1;
  while (log_p < _log0_99999999 + log_prob_fisher) {
    log_sleft = log_sum(log_sleft, log_p);
    log_p = log_hyper(i);
    i = i + 1;
  }
  i = i - 1;
  if (log_p < _log1_00000001 + log_prob_fisher) {
    log_sleft = log_sum(log_sleft, log_p);
  }
  else {
    i = i - 1;
  }

  log_sright = _log_zero;
  log_p = log_hyper(max);

  int j = max - 1;
  while (log_p < _log0_99999999 + log_prob_fisher) {
    log_sright = log_sum(log_sright, log_p);
    log_p = log_hyper(j);
    j = j - 1;
  }
  j = j + 1;
  if (log_p < _log1_00000001 + log_prob_fisher) {
    log_sright = log_sum(log_sright, log_p);
  }
  else {
    j = j + 1;
  }

  if (abs(i - a1) < abs(j - a1)) {
    log_sless = log_sleft;
    log_slarg = log_sum(1.0, -log_sleft);
    log_slarg = (log_slarg, log_prob_fisher);
  }
  else {
    log_sless = log_sum(1.0, -log_sright);
    log_sless = (log_sless, log_prob_fisher);
    log_slarg = log_sright;
  }
  return log_slarg;
}

/*
	getLogFETPvalue

    	Return log of hypergeometric pvalue of # pos successes >= p.
        Returns log(1) if log(pvalue) would be larger than log_pthresh.
*/
double getLogFETPvalue(
  double p, 	// positive successes
  double P, 	// positives
  double n, 	// negative successes
  double N, 	// negatives
  double log_pthresh	// short-circuit value
) {
  double log_pvalue; 
  // check that p-value is less than log_pthresh (short-circuit value)
  // if (p/P > n/N) {
  if (log_pthresh == 0 || ((p * N > n * P) && (log_hyper_323(p,P,n+p,N+P) < log_pthresh))) {
    //  apply Fisher Exact test (hypergeometric p-value)
    log_pvalue = log_getFETprob(N-n, n, P-p, p);
  } else {
    log_pvalue = 0;		// pvalue = 1
  }

  return(log_pvalue);
} // getLogFETPvalue
