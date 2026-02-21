#include "blas_complex.h"
/* zpertb - Add perturbation to double_complex matrix */ #include<math.h> void \
LAPACK_AUX
zpertb_(int *m, int *n, double *a, int *lda, double *pert){                    \
    if (!a || !pert) return; if (*m <= 0 || *n <= 0) return;                   \
    int mm = *m, nn = *n, ldaa = *lda;                                         \
    double pertr = pert[0],                                                    \
    perti = pert[1]; // Add perturbation to all elements     for (int j = 0; j <
                     // nn; j++) {         for (int i = 0; i < mm; i++) { int
                     // idx = 2*(i + j*ldaa);             a[idx] += pertr;
                     // a[idx+1] += perti;         }     } }



