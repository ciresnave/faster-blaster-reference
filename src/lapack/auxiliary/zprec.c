#include "blas_complex.h"
#include <blas_reference.h>
/* zprec - Check precision/conditioning of double_complex matrix */ #include <math.h>
#include <float.h> void                                             \
zprec_(int *n, double *a, int *lda, int *info){                                \
    if (!a){ *info = -1; return;} if (*n <= 0){ *info = -1; return;} *info =   \
        0;                                                                     \
    int nn = *n, ldaa = *lda;                                                  \
    double eps =                                                               \
        DBL_EPSILON; // Check if diagonal elements are well-conditioned     for
                     // (int i = 0; i < nn; i++) {         int idx = 2*(i +
                     // i*ldaa);         double ar = a[idx], ai = a[idx+1];
                     // double mag = sqrt(ar*ar + ai*ai);                  if
                     // (mag < eps) {             *info = i + 1;  // 1-based
                     // index             return;         }     } }


