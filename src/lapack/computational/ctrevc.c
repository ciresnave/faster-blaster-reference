#include <blas_reference.h>

static float _Complex ctrevc_canonicalize(float _Complex value) {
    float real_part = crealf(value);
    float imag_part = cimagf(value);

    if (real_part == 0.0F) {
        real_part = 0.0F;
    }
    if (imag_part == 0.0F) {
        imag_part = 0.0F;
    }

    return real_part + (imag_part * _Complex_I);
}

static void ctrevc_compute_right(int n, const float _Complex *t, int ldt, int eigen_index, float _Complex *vector) {
    const float _Complex lambda = t[eigen_index + (eigen_index * ldt)];

    for (int i = 0; i < n; ++i) {
        vector[i] = ctrevc_canonicalize(0.0F + (0.0F * _Complex_I));
    }
    vector[eigen_index] = ctrevc_canonicalize(1.0F + (0.0F * _Complex_I));

    for (int i = eigen_index - 1; i >= 0; --i) {
        float _Complex sum = t[i + (eigen_index * ldt)];
        for (int k = i + 1; k < eigen_index; ++k) {
            sum += t[i + (k * ldt)] * vector[k];
        }

        const float _Complex denom = t[i + (i * ldt)] - lambda;
        if (crealf(denom) == 0.0F && cimagf(denom) == 0.0F) {
            vector[i] = ctrevc_canonicalize(0.0F + (0.0F * _Complex_I));
        } else {
            vector[i] = ctrevc_canonicalize(-sum / denom);
        }
    }
}

static void ctrevc_compute_left(int n, const float _Complex *t, int ldt, int eigen_index, float _Complex *vector) {
    const float _Complex lambda = t[eigen_index + (eigen_index * ldt)];

    for (int i = 0; i < n; ++i) {
        vector[i] = ctrevc_canonicalize(0.0F + (0.0F * _Complex_I));
    }
    vector[eigen_index] = ctrevc_canonicalize(1.0F + (0.0F * _Complex_I));

    for (int i = eigen_index + 1; i < n; ++i) {
        float _Complex sum = conjf(t[eigen_index + (i * ldt)]);
        for (int k = eigen_index + 1; k < i; ++k) {
            sum += conjf(t[k + (i * ldt)]) * vector[k];
        }

        const float _Complex denom = conjf(t[i + (i * ldt)] - lambda);
        if (crealf(denom) == 0.0F && cimagf(denom) == 0.0F) {
            vector[i] = ctrevc_canonicalize(0.0F + (0.0F * _Complex_I));
        } else {
            vector[i] = ctrevc_canonicalize(-sum / denom);
        }
    }
}

/* CTREVC - Eigenvectors from complex single Schur form.
   Signature: const float _Complex *t, has rwork. */
LAPACK_KERNEL FBR_EXPORT void ctrevc_(char *side, char *howmny, int *select, int *n,
    const float _Complex *t, int *ldt, float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr,
    int *mm, int *m, float _Complex *work, float *rwork, int *info) {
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
            ctrevc_compute_left(n_value, t, ldt_value, j, &vl[output_column * ldvl_value]);
        }
        if (want_right && vr) {
            ctrevc_compute_right(n_value, t, ldt_value, j, &vr[output_column * ldvr_value]);
        }

        ++output_column;
    }

    (void)work;
    (void)rwork;
}

