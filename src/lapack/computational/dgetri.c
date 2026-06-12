/**
 * @file dgetri.c
 * @brief Reference implementation of DGETRI (Double precision LU-based matrix
 * inversion)
 */

#include <blas_reference.h>
#include <stdlib.h>
#include <string.h>

extern void dgetrs_(const char *trans, const int *n, const int *nrhs, const double *a, const int *lda, const int *ipiv,
                    double *b, const int *ldb, int *info);

LAPACK_KERNEL FBR_EXPORT void dgetri_(const int *n, double *A, const int *lda, const int *ipiv, double *work,
                                      const int *lwork, int *info) {
    int nn = *n;
    int lda_val = *lda;
    int min_dimension = (nn > 1) ? nn : 1;
    int lwork_val = *lwork;
    char trans = 'N';
    int nrhs = nn;
    int ldb = (nn > 1) ? nn : 1;
    int solve_info = 0;
    double *inverse = NULL;

    *info = 0;
    if (nn < 0) {
        *info = -1;
    } else if (lda_val < min_dimension) {
        *info = -3;
    } else if (lwork_val < min_dimension && lwork_val != -1) {
        *info = -6;
    }

    if (*info != 0) {
        return;
    }

    if (work != NULL) {
        work[0] = (double)min_dimension;
    }

    if (lwork_val == -1) {
        return;
    }

    if (nn == 0) {
        return;
    }

    for (int index = 0; index < nn; ++index) {
        if (A[index + index * lda_val] == 0.0) {
            *info = index + 1;
            return;
        }
    }

    inverse = (double *)malloc((size_t)nn * (size_t)nn * sizeof(double));
    if (inverse == NULL) {
        *info = -6;
        return;
    }

    memset(inverse, 0, (size_t)nn * (size_t)nn * sizeof(double));
    for (int column = 0; column < nn; ++column) {
        inverse[column + column * ldb] = 1.0;
    }

    dgetrs_(&trans, &nn, &nrhs, A, &lda_val, ipiv, inverse, &ldb, &solve_info);
    if (solve_info == 0) {
        memcpy(A, inverse, (size_t)nn * (size_t)nn * sizeof(double));
    }

    free(inverse);
    *info = solve_info;
}
