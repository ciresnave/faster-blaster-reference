#include <blas_reference.h>

/* ZGESDD - Complex double-precision SVD using divide-and-conquer.
   Delegates to zgesdd_ref (reference implementation in drivers). */
extern int zgesdd_ref(char jobz, int m, int n, double _Complex *a, int lda,
    double *s, double _Complex *u, int ldu, double _Complex *vt, int ldvt,
    double _Complex *work, int lwork, int *iwork, int *info);

static int fb_zgesdd_valid_jobz(char jobz) {
    return jobz == 'A' || jobz == 'a' || jobz == 'S' || jobz == 's' || jobz == 'O' || jobz == 'o' || jobz == 'N' ||
           jobz == 'n';
}

LAPACK_AUX FBR_EXPORT void zgesdd_(const char *jobz, int *m, int *n,
    double _Complex *a, int *lda, double *s,
    double _Complex *u, int *ldu, double _Complex *vt, int *ldvt,
    double _Complex *work, int *lwork, double *rwork, int *iwork, int *info) {
    int mm = *m;
    int nn = *n;
    int minmn = mm < nn ? mm : nn;
    int min_work = (5 * minmn) + 1;

    (void)rwork;  /* reference impl doesn't need real workspace */

    *info = 0;
    if (!fb_zgesdd_valid_jobz(*jobz)) {
        *info = -1;
        return;
    }
    if (mm < 0) {
        *info = -2;
        return;
    }
    if (nn < 0) {
        *info = -3;
        return;
    }
    if (*lda < (mm > 1 ? mm : 1)) {
        *info = -5;
        return;
    }
    if (*lwork == -1) {
        if (work != NULL) {
            work[0] = (double _Complex)((min_work > 1) ? min_work : 1);
        }
        return;
    }
    if (*lwork < ((min_work > 1) ? min_work : 1)) {
        *info = -12;
        return;
    }
    if (mm == 0 || nn == 0) {
        return;
    }

    int r = zgesdd_ref(*jobz, *m, *n, a, *lda, s, u, *ldu, vt, *ldvt,
                       work, *lwork, iwork, info);
    if (r != 0 && *info == 0) {
        *info = r;
    }
}