#include "../include/complex_math_builtins.h"
/* Forward declarations */
int sgebrd_ref(int m, int n, float *a, int lda, float *d, float *e, float *tauq, float *taup, float *work, int lwork, int *info);
int sbdsqr_ref(char uplo, int n, int ncvt, int nru, int ncc, float *d, float *e, float *vt, int ldvt, float *u, int ldu, float *c, int ldc,
               float *work, int *info);
int sormbr_ref(char vect, char side, char trans, int m, int n, int k, const float *a, int lda, const float *tau, float *c, int ldc,
               float *work, int lwork, int *info);

/* SGESDD - Single-precision divide-and-conquer singular value decomposition */
int sgesdd_ref(char jobz, int m, int n, float *a, int lda, float *s, float *u, int ldu, float *vt, int ldvt,
               float *work, int lwork, int *iwork, int *info)
{
    int i, j, k, minmn, wantq, wantt;
    int status;
    float dummy;

    *info = 0;
    minmn = (m < n) ? m : n;
    wantq = (jobz == 'A' || jobz == 'a') ? 1 : ((jobz == 'S' || jobz == 's') ? 2 : 0);

    if ((jobz != 'A' && jobz != 'a' && jobz != 'S' && jobz != 's' && jobz != 'N' && jobz != 'n') ||
        (lwork < 5 * minmn)) {
        *info = -1;
        return *info;
    }

    status = sgebrd_ref(m, n, a, lda, s, work, work + minmn, work + 2*minmn, work + 3*minmn, lwork - 3*minmn, &dummy);
    if (status != 0) {
        *info = status;
        return *info;
    }

    status = sbdsqr_ref('U', minmn, wantq ? n : 0, wantq ? m : 0, 0, s, work, vt, ldvt, u, ldu, NULL, 1, work + 3*minmn, &dummy);
    if (status != 0) {
        *info = status;
        return *info;
    }

    if (wantq == 2) {
        status = sormbr_ref('Q', 'L', 'N', m, minmn, minmn, a, lda, work + minmn, u, ldu, work + 3*minmn, lwork - 3*minmn, &dummy);
        if (status != 0) {
            *info = status;
            return *info;
        }
    }

    if (wantq == 2) {
        status = sormbr_ref('P', 'R', 'T', minmn, n, minmn, a, lda, work + 2*minmn, vt, ldvt, work + 3*minmn, lwork - 3*minmn, &dummy);
        if (status != 0) {
            *info = status;
            return *info;
        }
    }

    return 0;
}


