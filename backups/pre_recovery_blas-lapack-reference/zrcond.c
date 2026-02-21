#include "blas_complex.h"
/* zrcond - Estimate reciprocal condition number for double_complex matrix */  \
#include<math.h> void zrcond_(int *n, double *a, int *lda, double *anorm,      \
LAPACK_AUX
                              double *rcond, int *info){                       \
    if (!a || !anorm){ *info = -1; return;} if (*n <= 0){ *info = -1;          \
                                                          return;} *info = 0;  \
    int nn = *n, ldaa = *lda; double anormm = *anorm; if (anormm <= 0.0){      \
            *rcond = 0.0;                                                      \
            return;} // Estimate ||inv(A)|| using diagonal elements     double
                     // ainvnorm = 0.0;     for (int i = 0; i < nn; i++) { int
                     // idx = 2*(i + i*ldaa);         double ar = a[idx], ai =
                     // a[idx+1];         double aii_mag = sqrt(ar*ar + ai*ai);
                     // if (aii_mag > 0.0) {             ainvnorm += 1.0 /
                     // aii_mag;         } else {             *rcond = 0.0;
                     // return;         }     }          // rcond = 1 / (||A|| *
                     // ||inv(A)||)     *rcond = 1.0 / (anormm * ainvnorm); }



