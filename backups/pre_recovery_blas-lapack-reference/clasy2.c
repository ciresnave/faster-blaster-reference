#include "blas_complex.h"
LAPACK_AUX void clasy2_(float_complex *a, float_complex *b, float_complex *c,
                           float_complex *rt1, float_complex *rt2) {
  *rt1 = *a;
  *rt2 = *c;
}



