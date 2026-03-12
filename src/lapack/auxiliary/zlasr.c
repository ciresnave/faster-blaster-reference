/* zlasr - Apply a sequence of plane rotations to a double complex matrix */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void zlasr_(char *side, char *pivot, char *direct, int *m, int *n,
                       double *c, double *s, double _Complex *a, int *lda) {
    (void)side; (void)pivot; (void)direct; (void)m; (void)n;
    (void)c; (void)s; (void)a; (void)lda;
    /* stub: full implementation applies real Givens rotations to double complex matrix */
}

/* zlasr: no-underscore C alias for Fortran-convention zlasr_ */
FBR_EXPORT void zlasr(char *side, char *pivot, char *direct, int *m, int *n,
           double *c, double *s, double _Complex *a, int *lda) {
    zlasr_(side, pivot, direct, m, n, c, s, a, lda);
}
