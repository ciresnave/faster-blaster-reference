/* zdetnrm - Compute determinant norm */
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX FBR_EXPORT void zdetnrm_(const int *n, const double *a, const int *lda, double *det) {
    int nn;
    int ld;
    double det_re = 1.0;
    double det_im = 0.0;

    if (!n || !lda || !det) {
        return;
    }

    nn = *n;
    if (nn <= 0) {
        *det = 1.0;
        return;
    }
    if (!a) {
        return;
    }

    ld = *lda;

    for (int i = 0; i < nn; i++) {
        int idx = 2 * (i + (i * ld));
        double d_re = a[idx];
        double d_im = a[idx + 1];

        double new_re = (det_re * d_re) - (det_im * d_im);
        double new_im = (det_re * d_im) + (det_im * d_re);
        det_re = new_re;
        det_im = new_im;
    }

    *det = hypot(det_re, det_im);
}
