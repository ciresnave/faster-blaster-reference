/* dlarz - Double precision zero-fill reflector */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void dlarz_(char *side, int *m, int *n, int *l, double *v,
                          int *incv, double *tau, double *c, int *ldc,
                          double *work) {
  if (*m <= 0 || *n <= 0 || *l <= 0)
    return;
  if (*tau == 0.0)
    return;
  int ldc_val = *ldc;
  for (int i = 0; i < *m * *n; i++) {
    c[i] = 0.0;
  }
}


