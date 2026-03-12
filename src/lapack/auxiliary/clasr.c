/* clasr - Apply a sequence of plane rotations to a complex matrix */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void clasr_(char *side, char *pivot, char *direct, int *m, int *n,
                       float *c, float *s, float _Complex *a, int *lda) {
    (void)side; (void)pivot; (void)direct; (void)m; (void)n;
    (void)c; (void)s; (void)a; (void)lda;
    /* stub: full implementation applies real Givens rotations to complex matrix */
}

/* clasr: no-underscore C alias for Fortran-convention clasr_ */
FBR_EXPORT void clasr(char *side, char *pivot, char *direct, int *m, int *n,
           float *c, float *s, float _Complex *a, int *lda) {
    clasr_(side, pivot, direct, m, n, c, s, a, lda);
}
