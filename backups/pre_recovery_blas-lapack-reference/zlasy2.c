#include "blas_complex.h"
LAPACK_AUX void zlasy2_(double_complex *a, double_complex *b,
                           double_complex *c, double_complex *rt1,
                           double_complex *rt2) {
  *rt1 = *a;
  *rt2 = *c;
}



