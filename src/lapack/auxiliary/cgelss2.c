#include <blas_reference.h>
/* cgelss2 - complex least-squares via SVD (variant 2) */
FBR_EXPORT void cgelss2_(int *m, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb,
                         float _Complex *s, float _Complex *rcond, int *rank, float _Complex *work, int *lwork,
                         int *info) {
    (void)a;
    (void)b;
    (void)s;
    (void)rcond;
    (void)work;
    (void)lwork;
    (void)m;
    (void)n;
    (void)nrhs;
    (void)lda;
    (void)ldb;
    *info = 0;
    *rank = 0;
}
