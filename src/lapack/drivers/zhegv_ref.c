#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>
#include <stdlib.h>

/* Forward declarations — must match actual function signatures exactly */
FBR_EXPORT int zpotrf_ref(char uplo, int n, double _Complex *a, int lda);
FBR_EXPORT void ztrsm_ref(char side, char uplo, char transa, char diag, int m, int n, double _Complex alpha,
               const double _Complex *a, int lda, double _Complex *b, int ldb);
FBR_EXPORT int zheev_ref(const char *jobz, const char *uplo, int n, double _Complex *a, int lda,
              double *w, double _Complex *z, int ldz);

/*
 * ZHEGV — Generalized Hermitian eigenvalue problem (complex double precision).
 *
 * Solves: A * Z = B * Z * W  (itype == 1)
 * where A is Hermitian and B is Hermitian positive definite.
 *
 * Method:
 *   1. Cholesky factor B = L L^H via zpotrf_ref
 *   2. Transform A -> L^{-H} A L^{-1} via ztrsm_ref (itype 1)
 *   3. Solve standard eigenproblem via zheev_ref (Jacobi)
 *   4. Back-transform eigenvectors Z = L^{-1} Z (itype 1)
 */
FBR_EXPORT int zhegv_ref(int itype, char jobz, char uplo, int n,
              double _Complex *a, int lda,
              double _Complex *b, int ldb,
              double *w,
              double _Complex *work, int lwork, double *rwork, int *info)
{
    (void)work; (void)lwork; (void)rwork;
    *info = 0;

    if ((itype < 1 || itype > 3)
        || (jobz != 'N' && jobz != 'n' && jobz != 'V' && jobz != 'v')
        || (uplo != 'U' && uplo != 'u' && uplo != 'L' && uplo != 'l')) {
        *info = -1;
        return *info;
    }

    double _Complex one = __builtin_complex(1.0, 0.0);

    /* Step 1: Cholesky factorisation of B */
    int rc = zpotrf_ref(uplo, n, b, ldb);
    if (rc != 0) { *info = rc; return *info; }

    /* Step 2: Reduce A -> L^{-H} A L^{-1}  (itype == 1) */
    if (itype == 1) {
        ztrsm_ref('L', uplo, 'C', 'N', n, n, one, b, ldb, a, lda);
        ztrsm_ref('R', uplo, 'N', 'N', n, n, one, b, ldb, a, lda);
    }

    /* Step 3: Standard Hermitian eigenproblem */
    double _Complex *z = NULL;
    if (jobz == 'V' || jobz == 'v') {
        z = (double _Complex *)malloc((size_t)n * (size_t)n * sizeof(double _Complex));
        if (!z) { *info = -11; return *info; }
    }

    rc = zheev_ref(&jobz, &uplo, n, a, lda, w, z, n);
    if (rc != 0) { *info = rc; free(z); return *info; }

    /* Step 4: Back-transform eigenvectors */
    if (jobz == 'V' || jobz == 'v') {
        if (itype == 1)
            ztrsm_ref('L', uplo, 'N', 'N', n, n, one, b, ldb, z, n);
        /* z is column-major: z[row + col*n]; copy to row-major a[row*lda + col] */
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                a[i * lda + j] = z[i + (long)j * n];
        free(z);
    }

    return 0;
}
