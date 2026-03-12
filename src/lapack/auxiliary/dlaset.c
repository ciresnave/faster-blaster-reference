#include <string.h>
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlaset_(char *uplo, int *m, int *n, double *alpha,
                           double *beta, double *a, int *lda) {
  int mm = *m, nn = *n, ldav = *lda;
  double alph = *alpha, bet = *beta;
  char up = *uplo;

  if (up == 'U' || up == 'u') {
    for (int j = 1; j < nn; j++) {
      for (int i = 0; i < j && i < mm; i++) {
        a[i + j * ldav] = alph;
      }
    }
  } else if (up == 'L' || up == 'l') {
    for (int j = 0; j < nn; j++) {
      for (int i = j + 1; i < mm; i++) {
        a[i + j * ldav] = alph;
      }
    }
  } else {
    for (int j = 0; j < nn; j++) {
      for (int i = 0; i < mm; i++) {
        a[i + j * ldav] = alph;
      }
    }
  }
  for (int i = 0; i < mm && i < nn; i++) {
    a[i + i * ldav] = bet;
  }
}

/* dlaset: no-underscore C alias for Fortran-convention dlaset_ */
FBR_EXPORT void dlaset(char *uplo, int *m, int *n, double *alpha,
                           double *beta, double *a, int *lda) {
    dlaset_(uplo, m, n, alpha, beta, a, lda);
}
