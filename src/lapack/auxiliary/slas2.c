#include <blas_reference.h>
LAPACK_AUX void slas2_(float *a, float *b, float *c, float *rt1, float *rt2) {
    *rt1 = *a;
    *rt2 = *c;
}

/* slas2: no-underscore C alias for Fortran-convention slas2_ */
void slas2(float *a, float *b, float *c, float *rt1, float *rt2) {
    slas2_(a, b, c, rt1, rt2);
}
