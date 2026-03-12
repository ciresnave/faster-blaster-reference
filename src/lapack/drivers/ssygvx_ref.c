#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations */
FBR_EXPORT int slanhe_ref(char norm, char uplo, int n, const float *a, int lda, float *work);
FBR_EXPORT int slansy_ref(char norm, char uplo, int n, const float *a, int lda, float *work);
FBR_EXPORT int spotrf_ref(char uplo, int n, float *a, int lda, int *info);
FBR_EXPORT int strsm_ref(char side, char uplo, char transa, char diag, int m, int n, float alpha, const float *a, int lda,
              float *b, int ldb);
FBR_EXPORT int ssytrd_ref(char uplo, int n, float *a, int lda, float *d, float *e, float *tau, float *work, int lwork, int *info);
FBR_EXPORT int sstebz_ref(char range, char order, int n, float vl, float vu, int il, int iu, float abstol, const float *d, const float *e, int *m, 
               int *nsplit, float *w, int *iblock, int *isplit, float *work, int *iwork, int *info);
FBR_EXPORT int sstein_ref(int n, const float *d, const float *e, int m, const float *w, const int *iblock, const int *isplit,
               float *z, int ldz, float *work, int *iwork, int *ifail, int *info);
FBR_EXPORT int sormtr_ref(char side, char uplo, char trans, int m, int n, float *a, int lda, const float *tau, float *c, int ldc,
               float *work, int lwork, int *info);

/* SSYGVX - Generalized symmetric eigenvalue solver with range selection (single) */
FBR_EXPORT int ssygvx_ref(int itype, char jobz, char range, char uplo, int n, float *a, int lda, float *b, int ldb, float vl, float vu,
               int il, int iu, float abstol, int *m, float *w, float *z, int ldz, float *work, int lwork, int *iwork, int *ifail, int *info)
{
    int i, j, k;
    float anorm, bnorm, scl;
    int iwork_temp;
    int status;
    float alpha = 1.0f;

    *info = 0;
    *m = 0;

    if (itype < 1 || itype > 3 || (jobz != 'N' && jobz != 'V') || (uplo != 'U' && uplo != 'L')) {
        *info = -1;
        return *info;
    }

    if ((range != 'A' && range != 'V' && range != 'I') || lwork < 8*n) {
        *info = -9;
        return *info;
    }

    status = spotrf_ref(uplo, n, b, ldb, &iwork_temp);
    if (status != 0) {
        *info = status;
        return *info;
    }

    if (itype == 1) {
        strsm_ref('L', uplo, 'C', 'N', n, n, alpha, b, ldb, a, lda);
        strsm_ref('R', uplo, 'N', 'N', n, n, alpha, b, ldb, a, lda);
    }

    status = ssytrd_ref(uplo, n, a, lda, w, work, work + n, work + 2*n, lwork - 2*n, &iwork_temp);
    if (status != 0) {
        *info = status;
        return *info;
    }

    status = sstebz_ref(range, 'E', n, vl, vu, il, iu, abstol, w, work, m, iwork, w + n,
                        iwork + n, iwork + 2*n, work + 3*n, iwork + 3*n, &iwork_temp);
    if (status != 0) {
        *info = status;
        return *info;
    }

    if (jobz == 'V' || jobz == 'v') {
        status = sstein_ref(n, w, work, *m, w + n, iwork + n, iwork + 2*n, z, ldz, work + 2*n, iwork + 3*n, ifail, &iwork_temp);
        if (status != 0) {
            *info = status;
            return *info;
        }

        status = sormtr_ref('L', uplo, 'N', n, *m, a, lda, work + 2*n, z, ldz, work + 3*n, lwork - 3*n, &iwork_temp);
        if (status != 0) {
            *info = status;
            return *info;
        }

        if (itype == 1) {
            strsm_ref('L', uplo, 'N', 'N', n, *m, alpha, b, ldb, z, ldz);
        }
    }

    return 0;
}


