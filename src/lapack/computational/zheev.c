/* zheev - Compute eigenvalues (and optionally eigenvectors) of complex double Hermitian matrix. */
#include <blas_reference.h>

extern void zhetrd_(const char *uplo, int *n, double _Complex *a, int *lda,
    double *d, double *e, double _Complex *tau, double _Complex *work, int *lwork, int *info);
extern void zsteqr_(char *compz, int *n, double *d, double *e,
    double _Complex *z, int *ldz, double *work, int *info);
extern void zungtr_(char *uplo, int *n, double _Complex *a, int *lda,
    const double _Complex *tau, double _Complex *work, int *lwork, int *info);

static double zheev_abs_sq(double _Complex value) {
    const double real_part = __real__ value;
    const double imag_part = __imag__ value;
    return (real_part * real_part) + (imag_part * imag_part);
}

static void zheev_normalize_2x2(double _Complex *first, double _Complex *second) {
    const double norm = sqrt(zheev_abs_sq(*first) + zheev_abs_sq(*second));

    if (norm > 0.0) {
        *first /= norm;
        *second /= norm;
    }
}

static void zheev_store_2x2_vectors(double _Complex *a, int lda, double _Complex first, double _Complex second) {
    a[0] = first;
    a[1] = second;
    a[lda] = -conj(second);
    a[1 + lda] = conj(first);
}

static void zheev_compute_2x2(int upper, double _Complex *a, int lda, double *w, int want_vec) {
    const double a00 = creal(a[0]);
    const double a11 = creal(a[1 + lda]);
    const double _Complex offdiag = upper ? a[lda] : conj(a[1]);
    const double off_abs = cabs(offdiag);
    const double trace = a00 + a11;
    const double diff = a00 - a11;
    const double rad = sqrt((diff * diff) + (4.0 * off_abs * off_abs));

    w[0] = 0.5 * (trace - rad);
    w[1] = 0.5 * (trace + rad);

    if (!want_vec) {
        return;
    }

    if (off_abs == 0.0) {
        if (a00 <= a11) {
            zheev_store_2x2_vectors(a, lda, 1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I));
        } else {
            zheev_store_2x2_vectors(a, lda, 0.0 + (0.0 * _Complex_I), 1.0 + (0.0 * _Complex_I));
        }
        return;
    }

    {
        const double delta = w[0] - a00;
        double _Complex first;
        double _Complex second;

        if (off_abs > fabs(delta)) {
            first = 1.0 + (0.0 * _Complex_I);
            second = delta / offdiag;
        } else {
            first = offdiag / delta;
            second = 1.0 + (0.0 * _Complex_I);
        }

        zheev_normalize_2x2(&first, &second);
        zheev_store_2x2_vectors(a, lda, first, second);
    }
}

LAPACK_KERNEL FBR_EXPORT void zheev_(const char *jobz, const char *uplo, int *n,
    double _Complex *a, int *lda, double *w,
    double _Complex *work, int *lwork, double *rwork, int *info)
{
    int iinfo;
    int lw;
    int lw2;
    int min_lwork;
    int nn = *n, la = *lda;
    int want_vec = (jobz[0] == 'V' || jobz[0] == 'v');
    double *e;
    double _Complex *tau;

    *info = 0;
    if (jobz[0] != 'N' && jobz[0] != 'n' && jobz[0] != 'V' && jobz[0] != 'v') {
        *info = -1;
        return;
    }
    if (uplo[0] != 'U' && uplo[0] != 'u' && uplo[0] != 'L' && uplo[0] != 'l') {
        *info = -2;
        return;
    }
    if (nn < 0) { *info = -3; return; }
    if (la < ((nn > 0) ? nn : 1)) {
        *info = -5;
        return;
    }
    if (*lwork == -1) { work[0] = (double _Complex)(nn * 64 + 1); return; }
    min_lwork = (nn > 1) ? (2 * nn) : 1;
    if (*lwork < min_lwork) {
        *info = -8;
        return;
    }
    if (nn == 0) return;
    if (nn == 1) {
        w[0] = creal(a[0]);
        if (want_vec) {
            a[0] = 1.0 + (0.0 * _Complex_I);
        }
        return;
    }
    if (nn == 2) {
        zheev_compute_2x2(uplo[0] == 'U' || uplo[0] == 'u', a, la, w, want_vec);
        return;
    }

    iinfo = 0;
    lw = *lwork;
    e = rwork;
    tau = work + nn;
    lw2 = lw - nn;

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
    if (iinfo != 0)
        *info = iinfo;
}
