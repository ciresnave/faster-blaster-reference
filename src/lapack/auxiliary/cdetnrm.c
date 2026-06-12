/* cdetnrm - Compute determinant norm (single complex) */
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX FBR_EXPORT void cdetnrm_(const int *n, const float *a, const int *lda, float *det) {
    int nn;
    int ld;
    float det_re = 1.0F;
    float det_im = 0.0F;

    if (!n || !lda || !det) {
        return;
    }

    nn = *n;
    if (nn <= 0) {
        *det = 1.0F;
        return;
    }
    if (!a) {
        return;
    }

    ld = *lda;

    for (int i = 0; i < nn; i++) {
        int idx = 2 * (i + (i * ld));
        float d_re = a[idx];
        float d_im = a[idx + 1];

        float new_re = (det_re * d_re) - (det_im * d_im);
        float new_im = (det_re * d_im) + (det_im * d_re);
        det_re = new_re;
        det_im = new_im;
    }

    *det = hypotf(det_re, det_im);
}
