#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations */
int sgebrd_ref(int m, int n, float *a, int lda, float *d, float *e, float *tauq, float *taup, float *work, int lwork, int *info);
int sbdsqr_ref(char uplo, int n, int ncvt, int nru, int ncc, float *d, float *e, float *vt, int ldvt, float *u, int ldu, float *c, int ldc,
               float *work, int *info);
int sormbr_ref(char vect, char side, char trans, int m, int n, int k, const float *a, int lda, const float *tau, float *c, int ldc,
               float *work, int lwork, int *info);

/* SGESVD - Single-precision singular value decomposition */
int sgesvd_ref(char jobu, char jobvt, int m, int n, float *a, int lda, float *s, float *u, int ldu, float *vt, int ldvt,
               float *work, int lwork, int *info)
{
    int i, j, k, minmn, wantq, wantt;
    int ncvt, ncu, nru, ncc;
    int iwork_idx;
    int dummy;
    int status;

    *info = 0;
    minmn = (m < n) ? m : n;
    wantq = (jobu == 'A' || jobu == 'a') ? 1 : ((jobu == 'S' || jobu == 's') ? 2 : 0);
    wantt = (jobvt == 'A' || jobvt == 'a') ? 1 : ((jobvt == 'S' || jobvt == 's') ? 2 : 0);

    if ((jobu != 'A' && jobu != 'a' && jobu != 'S' && jobu != 's' && jobu != 'N' && jobu != 'n') ||
        (jobvt != 'A' && jobvt != 'a' && jobvt != 'S' && jobvt != 's' && jobvt != 'N' && jobvt != 'n')) {
        *info = -1;
        return *info;
    }

    if (lwork == -1) {
        work[0] = (float)(5 * minmn + 1);
        return 0;
    }
    if (lwork < 5 * minmn) {
        *info = -8;
        return *info;
    }

    status = sgebrd_ref(m, n, a, lda, s, work, work + minmn, work + 2*minmn, work + 3*minmn, lwork - 3*minmn, &dummy);
    if (status != 0) {
        *info = status;
        return *info;
    }

    ncvt = wantt ? n : 0;
    nru = wantq ? m : 0;
    ncc = 0;

    status = sbdsqr_ref('U', minmn, ncvt, nru, ncc, s, work, vt, ldvt, u, ldu, NULL, 1, work + 3*minmn, &dummy);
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

    if (wantt == 2) {
        status = sormbr_ref('P', 'R', 'T', minmn, n, minmn, a, lda, work + 2*minmn, vt, ldvt, work + 3*minmn, lwork - 3*minmn, &dummy);
        if (status != 0) {
            *info = status;
            return *info;
        }
    }

    return 0;
}
