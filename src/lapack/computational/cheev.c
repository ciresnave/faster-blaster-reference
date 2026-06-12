/* cheev - Compute eigenvalues (and optionally eigenvectors) of complex Hermitian matrix. */
#include <blas_reference.h>

extern void chetrd_(const char *uplo, int *n, float _Complex *a, int *lda,
    float *d, float *e, float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void csteqr_(char *compz, int *n, float *d, float *e,
    float _Complex *z, int *ldz, float *work, int *info);

static float cheev_abs_sq(float _Complex value) {
    const float real_part = __real__ value;
    const float imag_part = __imag__ value;
    return (real_part * real_part) + (imag_part * imag_part);
}

static void cheev_normalize_2x2(float _Complex *first, float _Complex *second) {
    const float norm = sqrtf(cheev_abs_sq(*first) + cheev_abs_sq(*second));

    if (norm > 0.0F) {
        *first /= norm;
        *second /= norm;
    }
}

static void cheev_store_2x2_vectors(float _Complex *a, int lda, float _Complex first, float _Complex second) {
    a[0] = first;
    a[1] = second;
    a[lda] = -conjf(second);
    a[1 + lda] = conjf(first);
}

static void cheev_compute_2x2(int upper, float _Complex *a, int lda, float *w, int want_vec) {
    const float a00 = crealf(a[0]);
    const float a11 = crealf(a[1 + lda]);
    const float _Complex offdiag = upper ? a[lda] : conjf(a[1]);
    const float off_abs = cabsf(offdiag);
    const float trace = a00 + a11;
    const float diff = a00 - a11;
    const float rad = sqrtf((diff * diff) + (4.0F * off_abs * off_abs));

    w[0] = 0.5F * (trace - rad);
    w[1] = 0.5F * (trace + rad);

    if (!want_vec) {
        return;
    }

    if (off_abs == 0.0F) {
        if (a00 <= a11) {
            cheev_store_2x2_vectors(a, lda, 1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I));
        } else {
            cheev_store_2x2_vectors(a, lda, 0.0F + (0.0F * _Complex_I), 1.0F + (0.0F * _Complex_I));
        }
        return;
    }

    {
        const float delta = w[0] - a00;
        float _Complex first;
        float _Complex second;

        if (off_abs > fabsf(delta)) {
            first = 1.0F + (0.0F * _Complex_I);
            second = delta / offdiag;
        } else {
            first = offdiag / delta;
            second = 1.0F + (0.0F * _Complex_I);
        }

        cheev_normalize_2x2(&first, &second);
        cheev_store_2x2_vectors(a, lda, first, second);
    }
}

LAPACK_KERNEL FBR_EXPORT void cheev_(const char *jobz, const char *uplo, int *n,
    float _Complex *a, int *lda, float *w,
    float _Complex *work, int *lwork, float *rwork, int *info)
{
    int iinfo;
    int lw;
    int lw2;
    int min_lwork;
    int nn = *n;
    int la = *lda;
    int want_vec = (jobz[0] == 'V' || jobz[0] == 'v');
    float *e;
    float _Complex *tau;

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
    if (*lwork == -1) { work[0] = (float _Complex)(nn * 64 + 1); return; }
    min_lwork = (nn > 1) ? (2 * nn) : 1;
    if (*lwork < min_lwork) {
        *info = -8;
        return;
    }
    if (nn == 0) return;
    if (nn == 1) {
        w[0] = crealf(a[0]);
        if (want_vec) {
            a[0] = 1.0F + (0.0F * _Complex_I);
        }
        return;
    }

    if (nn == 2) {
        cheev_compute_2x2(uplo[0] == 'U' || uplo[0] == 'u', a, la, w, want_vec);
        return;
    }

    iinfo = 0;
    lw = *lwork;
    e = rwork;
    tau = work + nn;
    lw2 = lw - nn;

    chetrd_(uplo, n, a, lda, w, e, tau, work + 2*nn, &lw2, &iinfo);
    if (iinfo != 0) { *info = iinfo; return; }

    if (want_vec) {
        char uplo_c = uplo[0];
        cungtr_(&uplo_c, n, a, lda, tau, work + 2 * nn, &lw2, &iinfo);
        char compz = 'V';
        csteqr_(&compz, n, w, e, a, lda, rwork + nn, &iinfo);
    } else {
        char compz = 'N';
        csteqr_(&compz, n, w, e, a, lda, rwork + nn, &iinfo);
    }
    if (iinfo != 0) *info = iinfo;
}
