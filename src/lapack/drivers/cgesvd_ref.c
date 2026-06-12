#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations */
int cgebrd_ref(int m, int n, float _Complex *a, int lda, float *d, float *e, float _Complex *tauq, float _Complex *taup, 
               float _Complex *work, int lwork, int *info);
int sbdsqr_ref(char uplo, int n, int ncvt, int nru, int ncc, float *d, float *e, float *vt, int ldvt, float *u, int ldu, 
               float *c, int ldc, float *work, int *info);
int cunmbr_ref(char vect, char side, char trans, int m, int n, int k, const float _Complex *a, int lda, const float _Complex *tau, 
               float _Complex *c, int ldc, float _Complex *work, int lwork, int *info);

/* CGESVD - Complex single-precision singular value decomposition */
int cgesvd_ref(char jobu, char jobvt, int m, int n, float _Complex *a, int lda, float *s, float _Complex *u, int ldu, 
               float _Complex *vt, int ldvt, float _Complex *work, int lwork, int *info)
{
    int i, j, k, minmn, wantq, wantt;
    int ncvt, ncu, nru, ncc;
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
        work[0] = (float _Complex)(5 * minmn + 1);
        return 0;
    }
    if (lwork < 5 * minmn) {
        *info = -9;
        return *info;
    }

    status = cgebrd_ref(m, n, a, lda, s, (float *)work, work + minmn, work + 2*minmn, work + 3*minmn, lwork - 3*minmn, &dummy);
    if (status != 0) {
        *info = status;
        return *info;
    }

    ncvt = wantt ? n : 0;
    nru = wantq ? m : 0;
    ncc = 0;

    status = sbdsqr_ref('U', minmn, ncvt, nru, ncc, s, (float *)work, (float *)vt, ldvt, (float *)u, ldu, NULL, 1, 
                        (float *)work + 3*minmn, &dummy);
    if (status != 0) {
        *info = status;
        return *info;
    }

    if (wantq == 2) {
        status = cunmbr_ref('Q', 'L', 'N', m, minmn, minmn, a, lda, work + minmn, u, ldu, work + 3*minmn, lwork - 3*minmn, &dummy);
        if (status != 0) {
            *info = status;
            return *info;
        }
    }

    if (wantt == 2) {
        status = cunmbr_ref('P', 'R', 'C', minmn, n, minmn, a, lda, work + 2*minmn, vt, ldvt, work + 3*minmn, lwork - 3*minmn, &dummy);
        if (status != 0) {
            *info = status;
            return *info;
        }
    }

    return 0;
}
