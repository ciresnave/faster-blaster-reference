#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations */
int zgebrd_ref(int m, int n, double _Complex *a, int lda, double *d, double *e, double _Complex *tauq, double _Complex *taup, 
               double _Complex *work, int lwork, int *info);
int dbdsqr_ref(char uplo, int n, int ncvt, int nru, int ncc, double *d, double *e, double *vt, int ldvt, double *u, int ldu, 
               double *c, int ldc, double *work, int *info);
int zunmbr_ref(char vect, char side, char trans, int m, int n, int k, const double _Complex *a, int lda, const double _Complex *tau, 
               double _Complex *c, int ldc, double _Complex *work, int lwork, int *info);

/* ZGESDD - Complex double-precision divide-and-conquer singular value decomposition */
int zgesdd_ref(char jobz, int m, int n, double _Complex *a, int lda, double *s, double _Complex *u, int ldu, 
               double _Complex *vt, int ldvt, double _Complex *work, int lwork, int *iwork, int *info)
{
    int i, j, k, minmn, wantq, wantt;
    int status;
    int dummy;

    *info = 0;
    minmn = (m < n) ? m : n;
    wantq = (jobz == 'A' || jobz == 'a') ? 1 : ((jobz == 'S' || jobz == 's') ? 2 : 0);

    if (jobz != 'A' && jobz != 'a' && jobz != 'S' && jobz != 's' && jobz != 'N' && jobz != 'n') {
        *info = -1;
        return *info;
    }
    if (lwork == -1) {
        work[0] = (double _Complex)(5 * minmn + 1);
        return 0;
    }
    if (lwork < 5 * minmn) {
        *info = -11;
        return *info;
    }

    status = zgebrd_ref(m, n, a, lda, s, (double *)work, work + minmn, work + 2*minmn, work + 3*minmn, lwork - 3*minmn, &dummy);
    if (status != 0) {
        *info = status;
        return *info;
    }

    status = dbdsqr_ref('U', minmn, wantq ? n : 0, wantq ? m : 0, 0, s, (double *)work, (double *)vt, ldvt, (double *)u, ldu, NULL, 1, 
                        (double *)work + 3*minmn, &dummy);
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Match LAPACK's descending singular value convention.
     * The bidiagonal kernel may leave the values in ascending order. */
    for (int p = 1; p < minmn; p++) {
        double key = s[p];
        int q = p - 1;
        while (q >= 0 && s[q] < key) {
            s[q + 1] = s[q];
            q--;
        }
        s[q + 1] = key;
    }

    if (wantq == 2) {
        status = zunmbr_ref('Q', 'L', 'N', m, minmn, minmn, a, lda, work + minmn, u, ldu, work + 3*minmn, lwork - 3*minmn, &dummy);
        if (status != 0) {
            *info = status;
            return *info;
        }
    }

    if (wantq == 2) {
        status = zunmbr_ref('P', 'R', 'C', minmn, n, minmn, a, lda, work + 2*minmn, vt, ldvt, work + 3*minmn, lwork - 3*minmn, &dummy);
        if (status != 0) {
            *info = status;
            return *info;
        }
    }

    return 0;
}
