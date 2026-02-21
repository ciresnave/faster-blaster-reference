#include <string.h>

LAPACK_AUX void slarf_(char *side, int *m, int *n, float *v, int *incv,
                          float *tau, float *c, int *ldc, float *work) {
  int mm = *m, nn = *n, inc = *incv, ldcv = *ldc;
  float t = *tau;

  if (t == 0.0f)
    return;

  if (*side == 'L' || *side == 'l') {
    for (int j = 0; j < nn; j++) {
      float sum = 0.0f;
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
      float sum = 0.0f;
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



