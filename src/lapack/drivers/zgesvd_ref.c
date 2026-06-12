#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations */
int zgebrd_ref(int m, int n, double _Complex *a, int lda, double *d, double *e, double _Complex *tauq, double _Complex *taup, 
               double _Complex *work, int lwork, int *info);
int dbdsqr_ref(char uplo, int n, int ncvt, int nru, int ncc, double *d, double *e, double *vt, int ldvt, double *u, int ldu, 
               double *c, int ldc, double *work, int *info);
int zunmbr_ref(char vect, char side, char trans, int m, int n, int k, const double _Complex *a, int lda, const double _Complex *tau, 
               double _Complex *c, int ldc, double _Complex *work, int lwork, int *info);

/* ZGESVD - Complex double-precision singular value decomposition */
int zgesvd_ref(char jobu, char jobvt, int m, int n, double _Complex *a, int lda, double *s, double _Complex *u, int ldu, 
               double _Complex *vt, int ldvt, double _Complex *work, int lwork, int *info)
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
        work[0] = (double _Complex)(5 * minmn + 1);
        return 0;
    }
    if (lwork < 5 * minmn) {
        *info = -9;
        return *info;
    }

    status = zgebrd_ref(m, n, a, lda, s, (double *)work, work + minmn, work + 2*minmn, work + 3*minmn, lwork - 3*minmn, &dummy);
    if (status != 0) {
        *info = status;
        return *info;
    }

    ncvt = wantt ? n : 0;
    nru = wantq ? m : 0;
    ncc = 0;

    status = dbdsqr_ref('U', minmn, ncvt, nru, ncc, s, (double *)work, (double *)vt, ldvt, (double *)u, ldu, NULL, 1, 
                        (double *)work + 3*minmn, &dummy);
    if (status != 0) {
        *info = status;
        return *info;
    }

    if (wantq == 2) {
        status = zunmbr_ref('Q', 'L', 'N', m, minmn, minmn, a, lda, work + minmn, u, ldu, work + 3*minmn, lwork - 3*minmn, &dummy);
        if (status != 0) {
            *info = status;
            return *info;
        }
    }

    if (wantt == 2) {
        status = zunmbr_ref('P', 'R', 'C', minmn, n, minmn, a, lda, work + 2*minmn, vt, ldvt, work + 3*minmn, lwork - 3*minmn, &dummy);
        if (status != 0) {
            *info = status;
            return *info;
        }
    }

    return 0;
}
