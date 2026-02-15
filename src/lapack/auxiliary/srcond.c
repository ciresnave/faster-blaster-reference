/* srcond - Estimate reciprocal condition number using diagonal approximation */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void srcond_(int *n, float *a, int *lda, float *anorm,
                           float *rcond, int *info) {
  if (*n <= 0) {
    *info = -1;
    return;
  }
  if (!a || !anorm || !rcond) {
    *info = -1;
    return;
  }

  *info = 0;
  int nn = *n, ldaa = *lda;
  float anormm = *anorm;

  if (anormm <= 0.0f) {
    *rcond = 0.0f;
    return;
  }

  // Estimate ||inv(A)|| using diagonal elements
  float ainvnorm = 0.0f;
  for (int i = 0; i < nn; i++) {
    float aii = fabsf(a[i + i * ldaa]);
    if (aii > 0.0f) {
      ainvnorm += 1.0f / aii;
    } else {
      *rcond = 0.0f;
      return;
    }
  }

  // rcond = 1 / (||A|| * ||inv(A)||)
  *rcond = 1.0f / (anormm * ainvnorm);
}


