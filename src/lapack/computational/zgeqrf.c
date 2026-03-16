/* zgeqrf - QR factorization for complex double precision matrices */
#include <blas_reference.h>

FBR_EXPORT void zgeqrf_(int *m, int *n, double _Complex *a, int *lda,
             double _Complex *tau, double _Complex *work, int *lwork,
             int *info) {
    int mm = *m, nn = *n, la = *lda, lw = *lwork;
    *info = 0;

    if (mm < 0) { *info = -1; return; }
    if (nn < 0) { *info = -2; return; }
    if (la < (mm > 1 ? mm : 1)) { *info = -4; return; }
    if (lw != -1 && lw < (nn > 1 ? nn : 1)) { *info = -7; return; }
    if (lw == -1) { work[0] = (double _Complex)(nn > 1 ? nn * 32 : 1); return; }
    if (mm == 0 || nn == 0) return;

    int minmn = mm < nn ? mm : nn;
    for (int k = 0; k < minmn; k++) {
        double _Complex alpha = a[k + k * la];
        double norm_sq = 0.0;
        for (int i = k+1; i < mm; i++) {
            double re = creal(a[i + k*la]), im = cimag(a[i + k*la]);
            norm_sq += re*re + im*im;
        }

        double absa = cabs(alpha);
        if (norm_sq == 0.0 && absa == 0.0) { tau[k] = 0.0; continue; }

        double full_norm = sqrt(absa*absa + norm_sq);
        double _Complex sigma;
        if (absa < 1e-15) {
            sigma = -full_norm + 0.0 * _Complex_I;
        } else {
            sigma = -full_norm * (alpha / absa);
        }

        tau[k] = (sigma - alpha) / sigma;
        double _Complex inv_scale = 1.0 / (alpha - sigma);
        for (int i = k+1; i < mm; i++) a[i + k*la] *= inv_scale;
        a[k + k*la] = sigma;

        /* apply reflector H(k) to A[k:m, k+1:n] */
        for (int j = k+1; j < nn; j++) {
            double _Complex gamma = a[k + j*la];
            for (int i = k+1; i < mm; i++) gamma += conj(a[i + k*la]) * a[i + j*la];
            gamma *= tau[k];
            a[k + j*la] -= gamma;
            for (int i = k+1; i < mm; i++) a[i + j*la] -= gamma * a[i + k*la];
        }
    }
}

FBR_EXPORT void zgeqrf(int *m, int *n, double _Complex *a, int *lda,
             double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    zgeqrf_(m, n, a, lda, tau, work, lwork, info);
}

