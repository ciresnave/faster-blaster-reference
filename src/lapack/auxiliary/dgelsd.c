#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dgelsd_(int *m, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, double *s, double *rcond,
                        int *rank, double *work, int *lwork, int *iwork, int *info) {
    *info = 0;
    *rank = 0;
}

