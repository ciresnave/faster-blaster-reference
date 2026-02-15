#include "blas_complex.h"
#include <blas_reference.h>
/* znstb - Check numerical stability of double_complex matrix */ #include <math.h>
#include <float.h> void                                             \
znstb_(int *n, double *a, int *lda, int *info){                                \
    if (!a){ *info = -1; return;} if (*n <= 0){ *info = -1; return;} *info =   \
        0;                                                                     \
    int nn = *n, ldaa = *lda;                                                  \
    double eps =                                                               \
        DBL_EPSILON; // Check for numerical instability (near-zero pivots) for
                     // (int i = 0; i < nn; i++) {         int idx = 2*(i +
                     // i*ldaa);         double ar = a[idx], ai = a[idx+1];
                     // double diag_mag = sqrt(ar*ar + ai*ai); // Check if
                     // diagonal is too small         if (diag_mag < eps * 10.0)
                     // {             *info = i + 1;             return; } //
                     // Check for large off-diagonal elements (relative to
                     // diagonal)         for (int j = 0; j < nn; j++) { if (i
                     // != j) {                 int idx_ij = 2*(i + j*ldaa);
                     // double aij_r = a[idx_ij], aij_i = a[idx_ij+1]; double
                     // off_mag = sqrt(aij_r*aij_r + aij_i*aij_i); if (off_mag >
                     // diag_mag * 1000.0) {                     *info = i + 1;
                     // return;                 }             }         }     }
                     // }


