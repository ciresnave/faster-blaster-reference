#include <blas_reference.h>
#include <math.h>
/* zpertb - Add perturbation to double_complex matrix */
LAPACK_AUX void zpertb_(const int *m, const int *n, double *a, const int *lda, const double *pert) {
    if (!a || !pert) {
        return;
    }
    if (*m <= 0 || *n <= 0) {
        return;
    }
    int mm = *m;
    int nn = *n;
    int ldaa = *lda;
    double pertr = pert[0];
    double perti = pert[1]; // Add perturbation to all elements
    for (int j = 0; j < nn; j++) {
        for (int i = 0; i < mm; i++) {
            int idx = 2 * (i + j * ldaa);
            a[idx] += pertr;
            a[idx + 1] += perti;
        }
    }
}
