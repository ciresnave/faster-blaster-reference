#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations */
FBR_EXPORT int cpotrf_ref(char uplo, int n, float _Complex *a, int lda, int *info);
FBR_EXPORT int ctrsm_ref(char side, char uplo, char transa, char diag, int m, int n, float _Complex alpha, const float _Complex *a, int lda,
              float _Complex *b, int ldb);
FBR_EXPORT int chetrd_ref(char uplo, int n, float _Complex *a, int lda, float *d, float *e, float _Complex *tau, float _Complex *work, int lwork, int *info);
FBR_EXPORT int sstebz_ref(char range, char order, int n, float vl, float vu, int il, int iu, float abstol, const float *d, const float *e, int *m, 
               int *nsplit, float *w, int *iblock, int *isplit, float *work, int *iwork, int *info);
FBR_EXPORT int sstein_ref(int n, const float *d, const float *e, int m, const float *w, const int *iblock, const int *isplit,
               float *z, int ldz, float *work, int *iwork, int *ifail, int *info);
FBR_EXPORT int cunmtr_ref(char side, char uplo, char trans, int m, int n, float _Complex *a, int lda, const float _Complex *tau,
               float _Complex *c, int ldc, float _Complex *work, int lwork, int *info);

/* CHEGVX - Generalized Hermitian eigenvalue solver with range selection (complex single) */
FBR_EXPORT int chegvx_ref(int itype, char jobz, char range, char uplo, int n, float _Complex *a, int lda, float _Complex *b, int ldb, float vl, float vu,
               int il, int iu, float abstol, int *m, float *w, float _Complex *z, int ldz, float _Complex *work, int lwork, float *rwork,
               int *iwork, int *ifail, int *info)
{
    int i, j, k;
    float anorm, bnorm, scl;
    int iwork_temp;
    int status;
    float _Complex alpha;

    *info = 0;
    *m = 0;

    *(float *)&alpha = 1.0f;
    *((float *)&alpha + 1) = 0.0f;

    if (itype < 1 || itype > 3 || (jobz != 'N' && jobz != 'V') || (uplo != 'U' && uplo != 'L')) {
        *info = -1;
        return *info;
    }

    if ((range != 'A' && range != 'V' && range != 'I') || lwork < 8*n) {
        *info = -9;
        return *info;
    }

    status = cpotrf_ref(uplo, n, b, ldb, &iwork_temp);
    if (status != 0) {
        *info = status;
        return *info;
    }

    if (itype == 1) {
        ctrsm_ref('L', uplo, 'C', 'N', n, n, alpha, b, ldb, a, lda);
        ctrsm_ref('R', uplo, 'N', 'N', n, n, alpha, b, ldb, a, lda);
    }

    status = chetrd_ref(uplo, n, a, lda, w, (float *)work, work + n, work + 2*n, lwork - 2*n, &iwork_temp);
    if (status != 0) {
        *info = status;
        return *info;
    }

    status = sstebz_ref(range, 'E', n, vl, vu, il, iu, abstol, w, (float *)work, m, iwork, w + n, 
                        (int *)work + n, (int *)work + 2*n, (float *)work + 3*n, iwork + n, &iwork_temp);
    if (status != 0) {
        *info = status;
        return *info;
    }

    if (jobz == 'V' || jobz == 'v') {
        status = sstein_ref(n, w, (float *)work, *m, w + n, iwork, (int *)work + n, 
                           (float *)z, ldz, (float *)work + 2*n, iwork + n, ifail, &iwork_temp);
        if (status != 0) {
            *info = status;
            return *info;
        }

        status = cunmtr_ref('L', uplo, 'N', n, *m, a, lda, work + 2*n, z, ldz, work + 3*n, lwork - 3*n, &iwork_temp);
        if (status != 0) {
            *info = status;
            return *info;
        }

        if (itype == 1) {
            ctrsm_ref('L', uplo, 'N', 'N', n, *m, alpha, b, ldb, z, ldz);
        }
    }

    return 0;
}


