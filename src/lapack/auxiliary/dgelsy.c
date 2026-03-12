#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dgelsy_(int *m, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, int *jpvt, double *rcond,
                        int *rank, double *work, int *lwork, int *info) {
    *info = 0;
    *rank = 0;
}

/* dgelsy: no-underscore C alias for Fortran-convention dgelsy_ */
FBR_EXPORT void dgelsy(int *m, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, int *jpvt, double *rcond,
                        int *rank, double *work, int *lwork, int *info) {
    dgelsy_(m, n, nrhs, a, lda, b, ldb, jpvt, rcond, rank, work, lwork, info);
}
