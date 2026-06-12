#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <stdlib.h>
#include <string.h>

/* CGETRI - Invert matrix using CGETRF factorization */
LAPACK_KERNEL FBR_EXPORT void cgetri_(int *n, float _Complex *a, int *lda,
    const int *ipiv, float _Complex *work, int *lwork, int *info) {
    int nn = *n;
    int lda_val = *lda;
    int min_dimension = (nn > 1) ? nn : 1;
    int lwork_val = *lwork;
    char trans = 'N';
    int nrhs = nn;
    int ldb = (nn > 1) ? nn : 1;
    int solve_info = 0;
    float _Complex *inverse = NULL;

    *info = 0;
    if (nn < 0) { *info = -1; return; }
    if (lda_val < min_dimension) {
        *info = -3;
        return;
    }
    if (lwork_val < min_dimension && lwork_val != -1) {
        *info = -6;
        return;
    }
    if (work != NULL) {
        work[0] = csetf((float)min_dimension, 0.0F);
    }
    if (lwork_val == -1) {
        return;
    }
    if (nn == 0) {
        return;
    }

    for (int index = 0; index < nn; ++index) {
        if (crealf(a[index + index * lda_val]) == 0.0F && cimagf(a[index + index * lda_val]) == 0.0F) {
            *info = index + 1;
            return;
        }
    }

    inverse = (float _Complex *)malloc((size_t)nn * (size_t)nn * sizeof(float _Complex));
    if (inverse == NULL) {
        *info = -6;
        return;
    }

    memset(inverse, 0, (size_t)nn * (size_t)nn * sizeof(float _Complex));
    for (int column = 0; column < nn; ++column) {
        inverse[column + column * ldb] = csetf(1.0F, 0.0F);
    }

    cgetrs_(&trans, &nn, &nrhs, a, &lda_val, ipiv, inverse, &ldb, &solve_info);
    if (solve_info == 0) {
        memcpy(a, inverse, (size_t)nn * (size_t)nn * sizeof(float _Complex));
    }

    free(inverse);
    *info = solve_info;
}
