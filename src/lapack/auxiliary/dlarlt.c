/* dlarlt - Apply block reflector H = I - V*T*V**T to trapezoidal matrix */
#include <ctype.h>
#include <blas_reference.h>
#include <math.h>

LAPACK_AUX void dlarlt_(char *direct, char *storev, int *m, int *n,
                           double *v, int *ldv, double *tau, double *c,
                           int *ldc) {
  if (*m <= 0 || *n <= 0)
    return;
  if (!v || !tau || !c)
    return;

  int mm = *m, nn = *n, ldvv = *ldv, ldcc = *ldc;
  char dir = toupper(*direct);
  char stv = toupper(*storev);

  // Apply Householder reflector
  if (stv == 'C') {
    // V stored columnwise
    for (int k = 0; k < nn; k++) {
      if (tau[k] == 0.0)
        continue;

      // Compute v**T * C
      double sum = 0.0;
      for (int i = 0; i < mm; i++) {
        sum += v[i + k * ldvv] * c[i];
      }

      // C := C - tau * v * (v**T * C)
      double temp = tau[k] * sum;
      for (int i = 0; i < mm; i++) {
        c[i] -= v[i + k * ldvv] * temp;
      }
    }
  } else {
    // V stored rowwise
    for (int k = 0; k < mm; k++) {
      if (tau[k] == 0.0)
        continue;

      double sum = 0.0;
      for (int j = 0; j < nn; j++) {
        sum += v[k + j * ldvv] * c[j];
      }

      double temp = tau[k] * sum;
      for (int j = 0; j < nn; j++) {
        c[j] -= v[k + j * ldvv] * temp;
      }
    }
  }
}


