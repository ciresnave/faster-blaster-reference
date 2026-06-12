#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* Forward declarations */
int dgebrd_ref(int m, int n, double *a, int lda, double *d, double *e, double *tauq, double *taup);
int dbdsqr_ref(char uplo, int n, int ncvt, int nru, int ncc, double *d, double *e, double *vt, int ldvt, double *u, int ldu, double *c, int ldc,
               double *work, int *info);
int dormbr_ref(char vect, char side, char trans, int m, int n, int k, const double *a, int lda, const double *tau, double *c, int ldc,
               double *work, int lwork, int *info);

/* DGESDD - Double-precision divide-and-conquer singular value decomposition */
int dgesdd_ref(char jobz, int m, int n, double *a, int lda, double *s, double *u, int ldu, double *vt, int ldvt,
               double *work, int lwork, int *iwork, int *info)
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
        work[0] = (double)(5 * minmn + 1);
        return 0;
    }
    if (lwork < 5 * minmn) {
        *info = -11;
        return *info;
    }

    status = dgebrd_ref(m, n, a, lda, s, work, work + minmn, work + 2 * minmn);
    if (status != 0) {
        *info = status;
        return *info;
    }

    status = dbdsqr_ref('U', minmn, wantq ? n : 0, wantq ? m : 0, 0, s, work, vt, ldvt, u, ldu, NULL, 1, work + 3*minmn, &dummy);
    if (status != 0) {
        *info = status;
        return *info;
    }

    /* Sort singular values descending (insertion sort over minmn elements).
     * dbdsqr_ref may return them in ascending order; LAPACK convention is descending. */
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
        status = dormbr_ref('Q', 'L', 'N', m, minmn, minmn, a, lda, work + minmn, u, ldu, work + 3*minmn, lwork - 3*minmn, &dummy);
        if (status != 0) {
            *info = status;
            return *info;
        }
    }

    if (wantq == 2) {
        status = dormbr_ref('P', 'R', 'T', minmn, n, minmn, a, lda, work + 2*minmn, vt, ldvt, work + 3*minmn, lwork - 3*minmn, &dummy);
        if (status != 0) {
            *info = status;
            return *info;
        }
    }

    return 0;
}
