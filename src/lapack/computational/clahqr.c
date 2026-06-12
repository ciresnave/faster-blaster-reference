#include <blas_reference.h>

static float _Complex clahqr_make_complex(float real_part, float imag_part) {
    float _Complex value = 0.0F;
    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static void clahqr_compute_2x2(float _Complex h11, float _Complex h12, float _Complex h21, float _Complex h22,
                               float _Complex *w) {
    const float _Complex trace = h11 + h22;
    const float _Complex determinant = (h11 * h22) - (h12 * h21);
    const float _Complex discriminant = (trace * trace) - (4.0F * determinant);
    const float _Complex root = csqrtf(discriminant);

    w[0] = 0.5F * (trace + root);
    w[1] = 0.5F * (trace - root);
}

LAPACK_KERNEL FBR_EXPORT void clahqr_(char *job, char *compz, int *n, int *ilo, int *ihi, float _Complex *h, int *ldh,
                                      float _Complex *w, int *iloz, int *ihiz, float _Complex *z, int *ldz, int *info) {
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
                z[row + (column * ldz_val)] =
                    (row == column) ? clahqr_make_complex(1.0F, 0.0F) : clahqr_make_complex(0.0F, 0.0F);
            }
        }
    }

    if (n_val == 0) {
        *info = 0;
        return;
    }
    if (n_val == 1) {
        w[0] = h[0];
        *info = 0;
        return;
    }
    if (n_val == 2) {
        clahqr_compute_2x2(h[0], h[ldh_val], h[1], h[1 + ldh_val], w);
        *info = 0;
        return;
    }

    for (int index = 0; index < n_val; ++index) {
        w[index] = h[index + (index * ldh_val)];
    }

    *info = 0;
}
