#include <blas_reference.h>
#include <math.h>
FBR_EXPORT void stzrqf_(int *m, int *n, float *a, int *lda, float *tau, int *info) {
    int mm = *m, nn = *n, ldav = *lda;
    *info = 0;
    if (mm < 0) {
        *info = -1;
        return;
    }
    if (nn < mm) {
        *info = -2;
        return;
    }
    if (ldav < (mm > 1 ? mm : 1)) {
        *info = -4;
        return;
    }
    for (int i = mm - 1; i >= 0; i--) {
        int tail = nn - (i + 1);
        if (tail <= 0) {
            tau[i] = 0.0f;
            continue;
        }
        float norm2 = 0.0f;
        for (int j = i + 1; j < nn; j++) {
            float v = a[(long)i * ldav + j];
            norm2 += v * v;
        }
        if (norm2 == 0.0f) {
            tau[i] = 0.0f;
            continue;
        }
        float alpha = a[(long)i * ldav + i];
        float norm = sqrtf(norm2 + (alpha * alpha));
        float beta = (alpha >= 0.0f) ? -norm : norm;
        tau[i] = (beta - alpha) / beta;
        float scale = alpha - beta;
        for (int j = i + 1; j < nn; j++) {
            a[(long)i * ldav + j] /= scale;
        }
        a[(long)i * ldav + i] = beta;
    }
}

