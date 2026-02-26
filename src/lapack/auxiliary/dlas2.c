#include <blas_reference.h>
LAPACK_AUX void dlas2_(double *a, double *b, double *c, double *rt1, double *rt2) {
    *rt1 = *a;
    *rt2 = *c;
}

/* dlas2: no-underscore C alias for Fortran-convention dlas2_ */
void dlas2(double *a, double *b, double *c, double *rt1, double *rt2) {
    dlas2_(a, b, c, rt1, rt2);
}
