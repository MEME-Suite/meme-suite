/********************************************************************
 * FILE: fisher_exact.h
 * AUTHOR: Robert McLeay
 * CREATE DATE: 9/10/2008
 * PROJECT: MEME suite
 * COPYRIGHT: 2008, Robert McLeay
 *
 * This is a log space version of the fisher exact test.
 * It does not use a gamma table.
 * Algorithmic order is O( max(b-a ; d-c)*n + n)
 ********************************************************************/

#ifndef FISHER_EXACT_H_
#define FISHER_EXACT_H_
double* log_factorial;
void fisher_exact_init(int len);
double fet(int a, int b, int c, int d);
void fisher_exact_destruct();
void fisher_exact(int a, //x[0,0]
				  int b, //x[0,1]
				  int c, //x[1,0]
				  int d, //x[1,1]
				  double* two, //two-tailed p-value (out)
				  double* left, //one-tailed left p-value (out)
				  double* right, //one-tailed right p-value (out)
				  double* p //exact p-value of this matrix (out)
				  );

double* fisher_exact_get_log_factorials();

// Hypergeometric functions
double logx(double loge_val, int prec);
double lngamm(int z);
double log_sum1(double logx, double logy, double _mm_nats);
double log_sum(double logx, double logy, double _mm_nats);
double lnfact(int n);
double lnbico(int n, int k);
double log_hyper_323(int n11, int n1_, int n_1, int n);
double log_hyper0(int n11i, int n1_i, int n_1i, int ni);
double log_hyper(int n11);
double hypergeometric(int a1, int a2, int b1, int b2);
// Global constants for hypergeometric computation
double _log_sprob;
double _sn;
double _sn11;
double _sn1_;
double _sn_1;
double _log10;
double _log0_99999999;
double _log1_00000001;
double _mm_nats;

#endif /* FISHER_EXACT_H_ */
