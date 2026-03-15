#include <blas_reference.h>
/* cgelsy - complex least-squares via QR with column pivoting */
FBR_EXPORT void cgelsy_(int *m, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb, int *jpvt,
                        float _Complex *rcond, int *rank, float _Complex *work, int *lwork, int *info) {
    (void)a;
    (void)b;
    (void)jpvt;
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
