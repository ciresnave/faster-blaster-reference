/* dlarf2 - Apply Householder reflector H = I - tau*v*v**T with improved
 * stability */
#include <ctype.h>
#include <blas_reference.h>

LAPACK_AUX void dlarf2_(char *side, int *m, int *n, double *v, int *incv,
                           double *tau, double *c, int *ldc, double *work) {
  if (!v || !tau || !c)
    return;
  if (*m <= 0 || *n <= 0)
    return;

  int mm = *m, nn = *n, incvv = *incv, ldcc = *ldc;
  char sd = toupper(*side);
  double tauu = *tau;

  if (tauu == 0.0)
    return;

  if (sd == 'L') {
    // C := H*C = (I - tau*v*v**T)*C
    // work := v**T*C (n-vector)
    for (int j = 0; j < nn; j++) {
      double sum = 0.0;
      for (int i = 0; i < mm; i++) {
        sum += v[i * incvv] * c[i + j * ldcc];
      }
      work[j] = sum;
    }

    // C := C - tau*v*work**T
    for (int j = 0; j < nn; j++) {
      double wj = tauu * work[j];
      for (int i = 0; i < mm; i++) {
        c[i + j * ldcc] -= v[i * incvv] * wj;
      }
    }
  } else {
    // C := C*H = C*(I - tau*v*v**T)
    // work := C*v (m-vector)
    for (int i = 0; i < mm; i++) {
      double sum = 0.0;
      for (int j = 0; j < nn; j++) {
        sum += c[i + j * ldcc] * v[j * incvv];
      }
      work[i] = sum;
    }

    // C := C - tau*work*v**T
    for (int j = 0; j < nn; j++) {
      double vj = tauu * v[j * incvv];
      for (int i = 0; i < mm; i++) {
        c[i + j * ldcc] -= work[i] * vj;
      }
    }
  }
}


