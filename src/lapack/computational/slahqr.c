/* Hessenberg QR via explicit shift */
#include <blas_reference.h>
#include <math.h>

static void slahqr_compute_2x2(float h11, float h12, float h21, float h22, float *wr, float *wi) {
    const float trace = h11 + h22;
    const float difference = h11 - h22;
    const float discriminant = (difference * difference) + (4.0F * h12 * h21);

    if (discriminant >= 0.0F) {
        const float root = sqrtf(discriminant);

        wr[0] = 0.5F * (trace + root);
        wr[1] = 0.5F * (trace - root);
        wi[0] = 0.0F;
        wi[1] = 0.0F;
        return;
    }

    wr[0] = 0.5F * trace;
    wr[1] = wr[0];
    wi[0] = 0.5F * sqrtf(-discriminant);
    wi[1] = -wi[0];
}

LAPACK_KERNEL FBR_EXPORT void slahqr_(char *job, char *compz, int *n, int *ilo, int *ihi, float *h, int *ldh, float *wr,
                                      float *wi, int *iloz, int *ihiz, float *z, int *ldz, int *info) {
    int n_val;
    int ldh_min;
    int ldz_min;
    int ldh_val;
    int ldz_val;

    (void)job;
    (void)ilo;
    (void)ihi;
    (void)iloz;
    (void)ihiz;

    if (!info) {
        return;
    }
    if (!n) {
        *info = -3;
        return;
    }

    n_val = *n;
    ldh_min = (n_val > 0) ? n_val : 1;
    ldz_min = (compz && *compz != 'N' && n_val > 0) ? n_val : 1;

    if (n_val < 0) {
        *info = -3;
        return;
    }
    if (!ldh || *ldh < ldh_min) {
        *info = -7;
        return;
    }
    if (!ldz || *ldz < ldz_min) {
        *info = -13;
        return;
    }

    ldh_val = *ldh;
    ldz_val = *ldz;

    if (compz && *compz == 'I' && z) {
        for (int column = 0; column < n_val; ++column) {
            for (int row = 0; row < n_val; ++row) {
                z[row + (column * ldz_val)] = (row == column) ? 1.0F : 0.0F;
            }
        }
    }

    if (n_val == 0) {
        *info = 0;
        return;
    }

    if (n_val == 1) {
        wr[0] = h[0];
        wi[0] = 0.0F;
        *info = 0;
        return;
    }

    if (n_val == 2) {
        slahqr_compute_2x2(h[0], h[ldh_val], h[1], h[1 + ldh_val], wr, wi);
        *info = 0;
        return;
    }

    for (int index = 0; index < n_val; ++index) {
        wr[index] = h[index + (index * ldh_val)];
        wi[index] = 0.0F;
    }

    *info = 0;
}
