/* zheev - Compute eigenvalues (and optionally eigenvectors) of complex double Hermitian matrix. */
#include <blas_reference.h>

extern void zhetrd_(const char *uplo, int *n, double _Complex *a, int *lda,
    double *d, double *e, double _Complex *tau, double _Complex *work, int *lwork, int *info);
extern void zsteqr_(char *compz, int *n, double *d, double *e,
    double _Complex *z, int *ldz, double *work, int *info);
extern void zungtr_(char *uplo, int *n, double _Complex *a, int *lda,
    const double _Complex *tau, double _Complex *work, int *lwork, int *info);

LAPACK_KERNEL FBR_EXPORT void zheev_(const char *jobz, const char *uplo, int *n,
    double _Complex *a, int *lda, double *w,
    double _Complex *work, int *lwork, double *rwork, int *info)
{
    int nn = *n, la = *lda;
    *info = 0;
    if (nn < 0) { *info = -3; return; }
    if (*lwork == -1) { work[0] = (double _Complex)(nn * 64 + 1); return; }
    if (nn == 0) return;

    int iinfo = 0;
    int lw = *lwork;
    int want_vec = (jobz[0] == 'V' || jobz[0] == 'v');

    double *e = rwork;
    double _Complex *tau = work + nn;
    int lw2 = lw - nn;

    zhetrd_(uplo, n, a, lda, w, e, tau, work + 2*nn, &lw2, &iinfo);
    if (iinfo != 0) { *info = iinfo; return; }

    if (want_vec) {
        char uplo_c = uplo[0];
        zungtr_(&uplo_c, n, a, lda, tau, work + 2*nn, &lw2, &iinfo);
        char compz = 'V';
        zsteqr_(&compz, n, w, e, a, lda, rwork + nn, &iinfo);
    } else {
        char compz = 'N';
        zsteqr_(&compz, n, w, e, a, lda, rwork + nn, &iinfo);
    }
    if (iinfo != 0) *info = iinfo;

    (void)la;
}
