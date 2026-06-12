/**
 * @file sgetri.c
 * @brief Reference implementation of SGETRI (LU-based matrix inversion)
 *
 * SGETRI computes the inverse of a matrix using the LU factorization
 * computed by SGETRF. This is a simplified reference implementation
 * using sequential updates (not optimized for cache).
 */

#include <blas_reference.h>
#include <stdlib.h>
#include <string.h>

extern void sgetrs_(const char *trans, const int *n, const int *nrhs, const float *a, const int *lda, const int *ipiv,
                    float *b, const int *ldb, int *info);

LAPACK_KERNEL FBR_EXPORT void sgetri_(const int *n, float *A, const int *lda, const int *ipiv, float *work,
                                      const int *lwork, int *info) {
    int nn = *n;
    int lda_val = *lda;
    int min_dimension = (nn > 1) ? nn : 1;
    int lwork_val = *lwork;
    char trans = 'N';
    int nrhs = nn;
    int ldb = (nn > 1) ? nn : 1;
    int solve_info = 0;
    float *inverse = NULL;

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
        work[0] = (float)min_dimension;
    }

    if (lwork_val == -1) {
        return;
    }

    if (nn == 0) {
        return;
    }

    for (int index = 0; index < nn; ++index) {
        if (A[index + index * lda_val] == 0.0F) {
            *info = index + 1;
            return;
        }
    }

    inverse = (float *)malloc((size_t)nn * (size_t)nn * sizeof(float));
    if (inverse == NULL) {
        *info = -6;
        return;
    }

    memset(inverse, 0, (size_t)nn * (size_t)nn * sizeof(float));
    for (int column = 0; column < nn; ++column) {
        inverse[column + column * ldb] = 1.0F;
    }

    sgetrs_(&trans, &nn, &nrhs, A, &lda_val, ipiv, inverse, &ldb, &solve_info);
    if (solve_info == 0) {
        memcpy(A, inverse, (size_t)nn * (size_t)nn * sizeof(float));
    }

    free(inverse);
    *info = solve_info;
}
