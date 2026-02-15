#include <math.h>
#include <string.h>
LAPACK_AUX void dlascl_(char *type, int *kl, int *ku, double *cfrom,
                           double *cto, int *m, int *n, double *a, int *lda,
                           int *info) {
  *info = 0;
  int mm = *m, nn = *n, ldav = *lda;
  double mul = (*cto) / (*cfrom);

  if (mm <= 0 || nn <= 0)
    return;

  for (int j = 0; j < nn; j++) {
    for (int i = 0; i < mm; i++) {
      a[i + j * ldav] *= mul;
    }
  }
}


