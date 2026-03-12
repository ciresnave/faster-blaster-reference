#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void sgelsd_(int *m, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, float *s, float *rcond,
                        int *rank, float *work, int *lwork, int *iwork, int *info) {
    *info = 0;
    *rank = 0;
}

