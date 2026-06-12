#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void dlarrc_(const char *jobt, const int *n, const double *vl, const double *vu, const double *d,
                                   const double *e, const double *pivmin, int *eigcnt, int *lcnt, int *rcnt,
                                   int *info) {
    (void)pivmin;

    *info = 0;
    *lcnt = 0;
    *rcnt = 0;
    *eigcnt = 0;

    if (*n <= 0) {
        return;
    }

    if (*jobt == 'T' || *jobt == 't') {
        double left_pivot = d[0] - *vl;
        double right_pivot = d[0] - *vu;

        if (left_pivot <= 0.0) {
            ++(*lcnt);
        }
        if (right_pivot <= 0.0) {
            ++(*rcnt);
        }

        for (int index = 0; index < *n - 1; ++index) {
            double offdiag_sq = e[index] * e[index];

            left_pivot = d[index + 1] - *vl - (offdiag_sq / left_pivot);
            right_pivot = d[index + 1] - *vu - (offdiag_sq / right_pivot);

            if (left_pivot <= 0.0) {
                ++(*lcnt);
            }
            if (right_pivot <= 0.0) {
                ++(*rcnt);
            }
        }
    } else {
        double shift_left = -*vl;
        double shift_right = -*vu;

        for (int index = 0; index < *n - 1; ++index) {
            double left_pivot = d[index] + shift_left;
            double right_pivot = d[index] + shift_right;
            double product = e[index] * d[index] * e[index];
            double scaled;

            if (left_pivot <= 0.0) {
                ++(*lcnt);
            }
            if (right_pivot <= 0.0) {
                ++(*rcnt);
            }

            scaled = product / left_pivot;
            if (scaled == 0.0) {
                shift_left = product - *vl;
            } else {
                shift_left = (shift_left * scaled) - *vl;
            }

            scaled = product / right_pivot;
            if (scaled == 0.0) {
                shift_right = product - *vu;
            } else {
                shift_right = (shift_right * scaled) - *vu;
            }
        }

        if (d[*n - 1] + shift_left <= 0.0) {
            ++(*lcnt);
        }
        if (d[*n - 1] + shift_right <= 0.0) {
            ++(*rcnt);
        }
    }

    *eigcnt = *rcnt - *lcnt;
}
