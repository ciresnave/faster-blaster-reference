#include <math.h>
#include <string.h>
LAPACK_AUX void slascl_(char *type, int *kl, int *ku, float *cfrom,
                           float *cto, int *m, int *n, float *a, int *lda,
                           int *info) {
  *info = 0;
  int mm = *m, nn = *n, ldav = *lda;
  float mul = (*cto) / (*cfrom);

  if (mm <= 0 || nn <= 0)
    return;

  for (int j = 0; j < nn; j++) {
    for (int i = 0; i < mm; i++) {
      a[i + j * ldav] *= mul;
    }
  }
}


