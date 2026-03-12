#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>
#include <stdlib.h>

/* Forward declarations — must match actual function signatures exactly */
FBR_EXPORT int cpotrf_ref(char uplo, int n, float _Complex *a, int lda);
FBR_EXPORT void ctrsm_ref(char side, char uplo, char transa, char diag, int m, int n, float _Complex alpha,
               const float _Complex *a, int lda, float _Complex *b, int ldb);
FBR_EXPORT int cheev_ref(const char *jobz, const char *uplo, int n, float _Complex *a, int lda,
              float *w, float _Complex *z, int ldz);

/*
 * CHEGV — Generalized Hermitian eigenvalue problem (complex single precision).
 *
 * Solves: A * Z = B * Z * W  (itype == 1)
 * where A is Hermitian and B is Hermitian positive definite.
 *
 * Method:
 *   1. Cholesky factor B = L L^H via cpotrf_ref
 *   2. Transform A -> L^{-H} A L^{-1} via ctrsm_ref (itype 1)
 *   3. Solve standard eigenproblem via cheev_ref (Jacobi)
 *   4. Back-transform eigenvectors Z = L^{-1} Z (itype 1)
 */
FBR_EXPORT int chegv_ref(int itype, char jobz, char uplo, int n,
              float _Complex *a, int lda,
              float _Complex *b, int ldb,
              float *w,
              float _Complex *work, int lwork, float *rwork, int *info)
{
    (void)work; (void)lwork; (void)rwork;
    *info = 0;

    if ((itype < 1 || itype > 3)
        || (jobz != 'N' && jobz != 'n' && jobz != 'V' && jobz != 'v')
        || (uplo != 'U' && uplo != 'u' && uplo != 'L' && uplo != 'l')) {
        *info = -1;
        return *info;
    }

    float _Complex one = __builtin_complex(1.0f, 0.0f);

    /* Step 1: Cholesky factorisation of B */
    int rc = cpotrf_ref(uplo, n, b, ldb);
    if (rc != 0) { *info = rc; return *info; }

    /* Step 2: Reduce A -> L^{-H} A L^{-1}  (itype == 1) */
    if (itype == 1) {
        ctrsm_ref('L', uplo, 'C', 'N', n, n, one, b, ldb, a, lda);
        ctrsm_ref('R', uplo, 'N', 'N', n, n, one, b, ldb, a, lda);
    }

    /* Step 3: Standard Hermitian eigenproblem */
    float _Complex *z = NULL;
    if (jobz == 'V' || jobz == 'v') {
        z = (float _Complex *)malloc((size_t)n * (size_t)n * sizeof(float _Complex));
        if (!z) { *info = -11; return *info; }
    }

    rc = cheev_ref(&jobz, &uplo, n, a, lda, w, z, n);
    if (rc != 0) { *info = rc; free(z); return *info; }

    /* Step 4: Back-transform eigenvectors */
    if (jobz == 'V' || jobz == 'v') {
        if (itype == 1)
            ctrsm_ref('L', uplo, 'N', 'N', n, n, one, b, ldb, z, n);
        /* z is column-major: z[row + col*n]; copy to row-major a[row*lda + col] */
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                a[i * lda + j] = z[i + (long)j * n];
        free(z);
    }

    return 0;
}
