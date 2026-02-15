#include <complex.h>
#include <blas_reference.h>
#include <string.h>
LAPACK_AUX void zlarf_(char *side, int *m, int *n, double _Complex *v, int *incv, double _Complex *tau,
                       double _Complex *c, int *ldc, double _Complex *work) {
    int mm = *m, nn = *n, inc = *incv, ldcv = *ldc;
    double _Complex t = *tau;

    if (t == 0.0)
        return;

    if (*side == 'L' || *side == 'l') {
        for (int j = 0; j < nn; j++) {
            double _Complex sum = 0.0;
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
            double _Complex sum = 0.0;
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
