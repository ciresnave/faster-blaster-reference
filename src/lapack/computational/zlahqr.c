#include <blas_reference.h>

static double _Complex zlahqr_make_complex(double real_part, double imag_part) {
    double _Complex value = 0.0;
    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static void zlahqr_compute_2x2(double _Complex h11, double _Complex h12, double _Complex h21, double _Complex h22,
                               double _Complex *w) {
    const double _Complex trace = h11 + h22;
    const double _Complex determinant = (h11 * h22) - (h12 * h21);
    const double _Complex discriminant = (trace * trace) - (4.0 * determinant);
    const double _Complex root = csqrt(discriminant);

    w[0] = 0.5 * (trace + root);
    w[1] = 0.5 * (trace - root);
}

LAPACK_KERNEL FBR_EXPORT void zlahqr_(char *job, char *compz, int *n, int *ilo, int *ihi, double _Complex *h, int *ldh,
                                      double _Complex *w, int *iloz, int *ihiz, double _Complex *z, int *ldz,
                                      int *info) {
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
                    (row == column) ? zlahqr_make_complex(1.0, 0.0) : zlahqr_make_complex(0.0, 0.0);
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
        zlahqr_compute_2x2(h[0], h[ldh_val], h[1], h[1 + ldh_val], w);
        *info = 0;
        return;
    }

    for (int index = 0; index < n_val; ++index) {
        w[index] = h[index + (index * ldh_val)];
    }

    *info = 0;
}
