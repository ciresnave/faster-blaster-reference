#include <blas_reference.h>
LAPACK_AUX void dgelsy_(int *m, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, int *jpvt, double *rcond,
                        int *rank, double *work, int *lwork, int *info) {
    *info = 0;
    *rank = 0;
}

