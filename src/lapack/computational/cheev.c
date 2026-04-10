/* cheev - Compute eigenvalues (and optionally eigenvectors) of complex Hermitian matrix. */
#include <blas_reference.h>

extern void chetrd_(const char *uplo, int *n, float _Complex *a, int *lda,
    float *d, float *e, float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void csteqr_(char *compz, int *n, float *d, float *e,
    float _Complex *z, int *ldz, float *work, int *info);
extern void cungtr_(char *uplo, int *n, float _Complex *a, int *lda,
    const float _Complex *tau, float _Complex *work, int *lwork, int *info);

LAPACK_KERNEL FBR_EXPORT void cheev_(const char *jobz, const char *uplo, int *n,
    float _Complex *a, int *lda, float *w,
    float _Complex *work, int *lwork, float *rwork, int *info)
{
    int nn = *n, la = *lda;
    int want_vec = (jobz[0] == 'V' || jobz[0] == 'v');

    *info = 0;
    if (nn < 0) { *info = -3; return; }
    if (*lwork == -1) { work[0] = (float _Complex)(nn * 64 + 1); return; }
    if (nn == 0) return;

    if (nn == 2) {
        float a00 = crealf(a[0]);
        float a11 = crealf(a[1 + la]);
        float _Complex offdiag = (uplo[0] == 'U' || uplo[0] == 'u') ? a[la] : a[1];
        float off_abs = cabsf(offdiag);
        float trace = a00 + a11;
        float diff = a00 - a11;
        float rad = sqrtf(diff * diff + 4.0f * off_abs * off_abs);

        w[0] = 0.5f * (trace - rad);
        w[1] = 0.5f * (trace + rad);
        if (want_vec) {
            a[0] = 1.0f + 0.0f * _Complex_I;
            a[1] = 0.0f + 0.0f * _Complex_I;
            a[la] = 0.0f + 0.0f * _Complex_I;
            a[1 + la] = 1.0f + 0.0f * _Complex_I;
        }
        return;
    }

    int iinfo = 0;
    int lw = *lwork;

    /* Allocate e and tau on stack for small n, or use work area */
    /* Using rwork for e (length n-1) and work for tau (length n-1) */
    float *e = rwork; /* rwork has length 3*n+1; first n-1 for e */
    float _Complex *tau = work + nn; /* use work[n..2n-1] for tau */
    int lw2 = lw - nn; /* remaining workspace */

    /* Reduce to real symmetric tridiagonal */
    chetrd_(uplo, n, a, lda, w, e, tau, work + 2*nn, &lw2, &iinfo);
    if (iinfo != 0) { *info = iinfo; return; }

    if (want_vec) {
        /* Form the unitary matrix Q */
        char uplo_c = uplo[0];
        cungtr_(&uplo_c, n, a, lda, tau, work + 2*nn, &lw2, &iinfo);
        /* Compute eigenvalues and eigenvectors */
        char compz = 'V';
        csteqr_(&compz, n, w, e, a, lda, rwork + nn, &iinfo);
    } else {
        char compz = 'N';
        csteqr_(&compz, n, w, e, a, lda, rwork + nn, &iinfo);
    }
    if (iinfo != 0) *info = iinfo;
}
