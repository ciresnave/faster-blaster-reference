#include <blas_reference.h>

static double _Complex ztrevc_canonicalize(double _Complex value) {
    double real_part = creal(value);
    double imag_part = cimag(value);

    if (real_part == 0.0) {
        real_part = 0.0;
    }
    if (imag_part == 0.0) {
        imag_part = 0.0;
    }

    return real_part + (imag_part * _Complex_I);
}

static void ztrevc_compute_right(int n, const double _Complex *t, int ldt, int eigen_index, double _Complex *vector) {
    const double _Complex lambda = t[eigen_index + (eigen_index * ldt)];

    for (int i = 0; i < n; ++i) {
        vector[i] = ztrevc_canonicalize(0.0 + (0.0 * _Complex_I));
    }
    vector[eigen_index] = ztrevc_canonicalize(1.0 + (0.0 * _Complex_I));

    for (int i = eigen_index - 1; i >= 0; --i) {
        double _Complex sum = t[i + (eigen_index * ldt)];
        for (int k = i + 1; k < eigen_index; ++k) {
            sum += t[i + (k * ldt)] * vector[k];
        }

        const double _Complex denom = t[i + (i * ldt)] - lambda;
        if (creal(denom) == 0.0 && cimag(denom) == 0.0) {
            vector[i] = ztrevc_canonicalize(0.0 + (0.0 * _Complex_I));
        } else {
            vector[i] = ztrevc_canonicalize(-sum / denom);
        }
    }
}

static void ztrevc_compute_left(int n, const double _Complex *t, int ldt, int eigen_index, double _Complex *vector) {
    const double _Complex lambda = t[eigen_index + (eigen_index * ldt)];

    for (int i = 0; i < n; ++i) {
        vector[i] = ztrevc_canonicalize(0.0 + (0.0 * _Complex_I));
    }
    vector[eigen_index] = ztrevc_canonicalize(1.0 + (0.0 * _Complex_I));

    for (int i = eigen_index + 1; i < n; ++i) {
        double _Complex sum = conj(t[eigen_index + (i * ldt)]);
        for (int k = eigen_index + 1; k < i; ++k) {
            sum += conj(t[k + (i * ldt)]) * vector[k];
        }

        const double _Complex denom = conj(t[i + (i * ldt)] - lambda);
        if (creal(denom) == 0.0 && cimag(denom) == 0.0) {
            vector[i] = ztrevc_canonicalize(0.0 + (0.0 * _Complex_I));
        } else {
            vector[i] = ztrevc_canonicalize(-sum / denom);
        }
    }
}

/* ZTREVC - Eigenvectors from complex double Schur form.
   Signature: const double _Complex *t, has rwork. */
LAPACK_KERNEL FBR_EXPORT void ztrevc_(char *side, char *howmny, int *select, int *n,
    const double _Complex *t, int *ldt, double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr,
    int *mm, int *m, double _Complex *work, double *rwork, int *info) {
    if (!side || !howmny || !n || !ldt || !ldvl || !ldvr || !mm || !m || !info) {
        return;
    }

    const char side_value = *side;
    const char howmny_value = *howmny;
    const int n_value = *n;
    const int ldt_value = *ldt;
    const int ldvl_value = *ldvl;
    const int ldvr_value = *ldvr;
    const int mm_value = *mm;
    const int want_left = (side_value == 'L' || side_value == 'l' || side_value == 'B' || side_value == 'b');
    const int want_right = (side_value == 'R' || side_value == 'r' || side_value == 'B' || side_value == 'b');
    const int want_selected = (howmny_value == 'S' || howmny_value == 's');
    const int want_all = (howmny_value == 'A' || howmny_value == 'a' || howmny_value == 'B' || howmny_value == 'b');
    int required_columns = 0;

    *info = 0;
    *m = 0;

    if (!want_left && !want_right) {
        *info = -1;
        return;
    }
    if (!want_selected && !want_all) {
        *info = -2;
        return;
    }
    if (n_value < 0) {
        *info = -4;
        return;
    }
    if (ldt_value < ((n_value > 1) ? n_value : 1)) {
        *info = -6;
        return;
    }
    if (want_left && ldvl_value < ((n_value > 1) ? n_value : 1)) {
        *info = -8;
        return;
    }
    if (want_right && ldvr_value < ((n_value > 1) ? n_value : 1)) {
        *info = -10;
        return;
    }

    if (want_selected) {
        for (int j = 0; j < n_value; ++j) {
            if (select && select[j] != 0) {
                ++required_columns;
            }
        }
    } else {
        required_columns = n_value;
    }

    *m = required_columns;
    if (mm_value < required_columns) {
        *info = -11;
        return;
    }
    if (n_value == 0) {
        return;
    }

    int output_column = 0;
    for (int j = 0; j < n_value; ++j) {
        if (want_selected && (!select || select[j] == 0)) {
            continue;
        }

        if (want_left && vl) {
            ztrevc_compute_left(n_value, t, ldt_value, j, &vl[output_column * ldvl_value]);
        }
        if (want_right && vr) {
            ztrevc_compute_right(n_value, t, ldt_value, j, &vr[output_column * ldvr_value]);
        }

        ++output_column;
    }

    (void)work;
    (void)rwork;
}

