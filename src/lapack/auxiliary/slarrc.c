#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void slarrc_(const char *jobt, const int *n, const float *vl, const float *vu, const float *d,
                                   const float *e, const float *pivmin, int *eigcnt, int *lcnt, int *rcnt, int *info) {
    (void)pivmin;

    *info = 0;
    *lcnt = 0;
    *rcnt = 0;
    *eigcnt = 0;

    if (*n <= 0) {
        return;
    }

    if (*jobt == 'T' || *jobt == 't') {
        float left_pivot = d[0] - *vl;
        float right_pivot = d[0] - *vu;

        if (left_pivot <= 0.0F) {
            ++(*lcnt);
        }
        if (right_pivot <= 0.0F) {
            ++(*rcnt);
        }

        for (int index = 0; index < *n - 1; ++index) {
            float offdiag_sq = e[index] * e[index];

            left_pivot = d[index + 1] - *vl - (offdiag_sq / left_pivot);
            right_pivot = d[index + 1] - *vu - (offdiag_sq / right_pivot);

            if (left_pivot <= 0.0F) {
                ++(*lcnt);
            }
            if (right_pivot <= 0.0F) {
                ++(*rcnt);
            }
        }
    } else {
        float shift_left = -*vl;
        float shift_right = -*vu;

        for (int index = 0; index < *n - 1; ++index) {
            float left_pivot = d[index] + shift_left;
            float right_pivot = d[index] + shift_right;
            float product = e[index] * d[index] * e[index];
            float scaled;

            if (left_pivot <= 0.0F) {
                ++(*lcnt);
            }
            if (right_pivot <= 0.0F) {
                ++(*rcnt);
            }

            scaled = product / left_pivot;
            if (scaled == 0.0F) {
                shift_left = product - *vl;
            } else {
                shift_left = (shift_left * scaled) - *vl;
            }

            scaled = product / right_pivot;
            if (scaled == 0.0F) {
                shift_right = product - *vu;
            } else {
                shift_right = (shift_right * scaled) - *vu;
            }
        }

        if (d[*n - 1] + shift_left <= 0.0F) {
            ++(*lcnt);
        }
        if (d[*n - 1] + shift_right <= 0.0F) {
            ++(*rcnt);
        }
    }

    *eigcnt = *rcnt - *lcnt;
}
