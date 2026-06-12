#include <blas_reference.h>

static void dtrevc_compute_right(int n, const double *t, int ldt, int eigen_index, double *vector) {
    const double lambda = t[eigen_index + (eigen_index * ldt)];

    for (int i = 0; i < n; ++i) {
        vector[i] = 0.0;
    }
    vector[eigen_index] = 1.0;

    for (int i = eigen_index - 1; i >= 0; --i) {
        double sum = t[i + (eigen_index * ldt)];
        for (int k = i + 1; k < eigen_index; ++k) {
            sum += t[i + (k * ldt)] * vector[k];
        }

        const double denom = t[i + (i * ldt)] - lambda;
        vector[i] = (denom != 0.0) ? (-sum / denom) : 0.0;
    }
}

static void dtrevc_compute_left(int n, const double *t, int ldt, int eigen_index, double *vector) {
    const double lambda = t[eigen_index + (eigen_index * ldt)];

    for (int i = 0; i < n; ++i) {
        vector[i] = 0.0;
    }
    vector[eigen_index] = 1.0;

    for (int i = eigen_index + 1; i < n; ++i) {
        double sum = t[eigen_index + (i * ldt)];
        for (int k = eigen_index + 1; k < i; ++k) {
            sum += t[k + (i * ldt)] * vector[k];
        }

        const double denom = t[i + (i * ldt)] - lambda;
        vector[i] = (denom != 0.0) ? (-sum / denom) : 0.0;
    }
}

/* DTREVC - Eigenvectors from real double Schur form.
   Signature: const double *t, no rwork. */
LAPACK_KERNEL FBR_EXPORT void dtrevc_(char *side, char *howmny, int *select, int *n,
    const double *t, int *ldt, double *vl, int *ldvl, double *vr, int *ldvr,
    int *mm, int *m, double *work, int *info) {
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
            dtrevc_compute_left(n_value, t, ldt_value, j, &vl[output_column * ldvl_value]);
        }
        if (want_right && vr) {
            dtrevc_compute_right(n_value, t, ldt_value, j, &vr[output_column * ldvr_value]);
        }

        ++output_column;
    }

    (void)work;
}

