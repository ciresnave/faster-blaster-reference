#include <string.h>
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slaset_(char *uplo, int *m, int *n, float *alpha,
                           float *beta, float *a, int *lda) {
  int mm = *m, nn = *n, ldav = *lda;
  float alph = *alpha, bet = *beta;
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

/* slaset: no-underscore C alias for Fortran-convention slaset_ */
FBR_EXPORT void slaset(char *uplo, int *m, int *n, float *alpha,
                           float *beta, float *a, int *lda) {
    slaset_(uplo, m, n, alpha, beta, a, lda);
}
