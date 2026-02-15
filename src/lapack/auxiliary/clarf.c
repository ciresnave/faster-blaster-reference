#include <complex.h>
#include <blas_reference.h>
#include <string.h>
LAPACK_AUX void clarf_(char *side, int *m, int *n, float _Complex *v, int *incv, float _Complex *tau, float _Complex *c,
                       int *ldc, float _Complex *work) {
    int mm = *m, nn = *n, inc = *incv, ldcv = *ldc;
    float _Complex t = *tau;

    if (t == 0.0f)
        return;

    if (*side == 'L' || *side == 'l') {
        for (int j = 0; j < nn; j++) {
            float _Complex sum = 0.0f;
            int iv = 0;
            for (int i = 0; i < mm; i++) {
                sum += v[iv] * c[i + j * ldcv];
                iv += inc;
            }
            sum *= t;
            iv = 0;
            for (int i = 0; i < mm; i++) {
                c[i + j * ldcv] -= v[iv] * sum;
                iv += inc;
            }
        }
    } else {
        for (int i = 0; i < mm; i++) {
            float _Complex sum = 0.0f;
            int iv = 0;
            for (int j = 0; j < nn; j++) {
                sum += c[i + j * ldcv] * v[iv];
                iv += inc;
            }
            sum *= t;
            iv = 0;
            for (int j = 0; j < nn; j++) {
                c[i + j * ldcv] -= sum * v[iv];
                iv += inc;
            }
        }
    }
}
