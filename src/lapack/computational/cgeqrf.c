/* cgeqrf - QR factorization for complex single precision matrices */
#include <blas_reference.h>

FBR_EXPORT void cgeqrf_(int *m, int *n, float _Complex *a, int *lda,
             float _Complex *tau, float _Complex *work, int *lwork,
             int *info) {
    int mm = *m, nn = *n, la = *lda, lw = *lwork;
    *info = 0;

    if (mm < 0) { *info = -1; return; }
    if (nn < 0) { *info = -2; return; }
    if (la < (mm > 1 ? mm : 1)) { *info = -4; return; }
    if (lw != -1 && lw < (nn > 1 ? nn : 1)) { *info = -7; return; }
    if (lw == -1) { work[0] = (float _Complex)(nn > 1 ? nn * 32 : 1); return; }
    if (mm == 0 || nn == 0) return;

    int minmn = mm < nn ? mm : nn;
    for (int k = 0; k < minmn; k++) {
        float _Complex alpha = a[k + k * la];
        /* compute squared norm of subcolumn a[k+1:m, k] */
        float norm_sq = 0.0f;
        for (int i = k+1; i < mm; i++) {
            float re = crealf(a[i + k*la]), im = cimagf(a[i + k*la]);
            norm_sq += re*re + im*im;
        }

        float absa = cabsf(alpha);
        if (norm_sq == 0.0f && absa == 0.0f) { tau[k] = 0.0f; continue; }

        float full_norm = sqrtf(absa*absa + norm_sq);
        float _Complex sigma;
        if (absa < 1e-15f) {
            sigma = -full_norm + 0.0f * _Complex_I;
        } else {
            sigma = -full_norm * (alpha / absa);
        }

        tau[k] = (sigma - alpha) / sigma;
        float _Complex inv_scale = 1.0f / (alpha - sigma);
        for (int i = k+1; i < mm; i++) a[i + k*la] *= inv_scale;
        a[k + k*la] = sigma;

        /* apply reflector H(k) to A[k:m, k+1:n] */
        for (int j = k+1; j < nn; j++) {
            float _Complex gamma = a[k + j*la];
            for (int i = k+1; i < mm; i++) gamma += conjf(a[i + k*la]) * a[i + j*la];
            gamma *= tau[k];
            a[k + j*la] -= gamma;
            for (int i = k+1; i < mm; i++) a[i + j*la] -= gamma * a[i + k*la];
        }
    }
}

FBR_EXPORT void cgeqrf(int *m, int *n, float _Complex *a, int *lda,
             float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    cgeqrf_(m, n, a, lda, tau, work, lwork, info);
}

