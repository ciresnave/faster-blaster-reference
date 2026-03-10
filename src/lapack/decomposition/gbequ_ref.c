/*
 * gbequ_ref.c - General Banded and General Dense Matrix Equilibration
 *
 * Implements LAPACK GBEQU and GEEQU routines that compute row and column
 * scaling factors to equilibrate a general matrix, reducing its condition number.
 *
 * Families (8 operations):
 *   GBEQU (4): sgbequ, dgbequ, cgbequ, zgbequ — general banded m×n
 *   GEEQU (4): sgeequ, dgeequ, cgeequ, zgeequ — general dense m×n
 *
 * Algorithm (diagonal bound estimator):
 *   1. r[i] = 1 / max_j |A[i,j]|  for each row i
 *   2. c[j] = 1 / max_i |r[i]*A[i,j]|  for each col j
 *   3. rowcnd = min(r)/max(r), colcnd = min(c)/max(c), amax = max|A[i,j]|
 *
 * Banded storage (column-major):
 *   A[i,j] stored at ab[ku+i-j + j*ldab] for max(0,j-ku) <= i <= min(m-1,j+kl)
 *
 * Dense storage (column-major):
 *   A[i,j] stored at a[j*lda + i]
 */

#include <blas_reference.h>
#include <float.h>
#include <math.h>


/* =========================================================================
 * SGBEQU — general banded equilibration, single precision
 * ========================================================================= */
LAPACK_KERNEL int sgbequ_ref(int m, int n, int kl, int ku, const float *ab, int ldab, float *r, float *c, float *rowcnd,
                             float *colcnd, float *amax, int *info) {
    if (info)
        *info = 0;
    if (m < 0) {
        if (info)
            *info = -1;
        return -1;
    }
    if (n < 0) {
        if (info)
            *info = -2;
        return -2;
    }
    if (kl < 0) {
        if (info)
            *info = -3;
        return -3;
    }
    if (ku < 0) {
        if (info)
            *info = -4;
        return -4;
    }
    if (ldab < kl + ku + 1) {
        if (info)
            *info = -6;
        return -6;
    }

    if (m == 0 || n == 0) {
        *rowcnd = 1.0f;
        *colcnd = 1.0f;
        *amax = 0.0f;
        return 0;
    }

    *amax = 0.0f;
    float rcmin = FLT_MAX, rcmax = 0.0f;

    /* Compute row scales r[i] = max_j |A[i,j]| */
    for (int i = 0; i < m; i++) {
        float rowmax = 0.0f;
        int jstart = (i - kl > 0) ? i - kl : 0;
        int jend = (i + ku < n - 1) ? i + ku : n - 1;
        for (int j = jstart; j <= jend; j++) {
            float v = fabsf(ab[(ku + i - j) + j * ldab]);
            if (v > rowmax)
                rowmax = v;
        }
        if (rowmax == 0.0f) {
            if (info)
                *info = i + 1;
            return i + 1;
        }
        r[i] = 1.0f / rowmax;
        if (rowmax > *amax)
            *amax = rowmax;
        if (r[i] < rcmin)
            rcmin = r[i];
        if (r[i] > rcmax)
            rcmax = r[i];
    }
    *rowcnd = (rcmin == 0.0f) ? 0.0f : rcmin / rcmax;

    /* Compute col scales c[j] = max_i |r[i]*A[i,j]| */
    float ccmin = FLT_MAX, ccmax = 0.0f;
    for (int j = 0; j < n; j++) {
        float colmax = 0.0f;
        int istart = (j - ku > 0) ? j - ku : 0;
        int iend = (j + kl < m - 1) ? j + kl : m - 1;
        for (int i = istart; i <= iend; i++) {
            float v = r[i] * fabsf(ab[(ku + i - j) + j * ldab]);
            if (v > colmax)
                colmax = v;
        }
        if (colmax == 0.0f) {
            if (info)
                *info = m + j + 1;
            return m + j + 1;
        }
        c[j] = 1.0f / colmax;
        if (c[j] < ccmin)
            ccmin = c[j];
        if (c[j] > ccmax)
            ccmax = c[j];
    }
    *colcnd = (ccmin == 0.0f) ? 0.0f : ccmin / ccmax;
    return 0;
}

/* =========================================================================
 * DGBEQU — general banded equilibration, double precision
 * ========================================================================= */
LAPACK_KERNEL int dgbequ_ref(int m, int n, int kl, int ku, const double *ab, int ldab, double *r, double *c,
                             double *rowcnd, double *colcnd, double *amax, int *info) {
    if (info)
        *info = 0;
    if (m < 0) {
        if (info)
            *info = -1;
        return -1;
    }
    if (n < 0) {
        if (info)
            *info = -2;
        return -2;
    }
    if (kl < 0) {
        if (info)
            *info = -3;
        return -3;
    }
    if (ku < 0) {
        if (info)
            *info = -4;
        return -4;
    }
    if (ldab < kl + ku + 1) {
        if (info)
            *info = -6;
        return -6;
    }

    if (m == 0 || n == 0) {
        *rowcnd = 1.0;
        *colcnd = 1.0;
        *amax = 0.0;
        return 0;
    }

    *amax = 0.0;
    double rcmin = DBL_MAX, rcmax = 0.0;

    for (int i = 0; i < m; i++) {
        double rowmax = 0.0;
        int jstart = (i - kl > 0) ? i - kl : 0;
        int jend = (i + ku < n - 1) ? i + ku : n - 1;
        for (int j = jstart; j <= jend; j++) {
            double v = fabs(ab[(ku + i - j) + j * ldab]);
            if (v > rowmax)
                rowmax = v;
        }
        if (rowmax == 0.0) {
            if (info)
                *info = i + 1;
            return i + 1;
        }
        r[i] = 1.0 / rowmax;
        if (rowmax > *amax)
            *amax = rowmax;
        if (r[i] < rcmin)
            rcmin = r[i];
        if (r[i] > rcmax)
            rcmax = r[i];
    }
    *rowcnd = (rcmin == 0.0) ? 0.0 : rcmin / rcmax;

    double ccmin = DBL_MAX, ccmax = 0.0;
    for (int j = 0; j < n; j++) {
        double colmax = 0.0;
        int istart = (j - ku > 0) ? j - ku : 0;
        int iend = (j + kl < m - 1) ? j + kl : m - 1;
        for (int i = istart; i <= iend; i++) {
            double v = r[i] * fabs(ab[(ku + i - j) + j * ldab]);
            if (v > colmax)
                colmax = v;
        }
        if (colmax == 0.0) {
            if (info)
                *info = m + j + 1;
            return m + j + 1;
        }
        c[j] = 1.0 / colmax;
        if (c[j] < ccmin)
            ccmin = c[j];
        if (c[j] > ccmax)
            ccmax = c[j];
    }
    *colcnd = (ccmin == 0.0) ? 0.0 : ccmin / ccmax;
    return 0;
}

/* =========================================================================
 * CGBEQU — general banded equilibration, single complex
 * ========================================================================= */
LAPACK_KERNEL int cgbequ_ref(int m, int n, int kl, int ku, const float _Complex *ab, int ldab, float *r, float *c,
                             float *rowcnd, float *colcnd, float *amax, int *info) {
    if (info)
        *info = 0;
    if (m < 0 || n < 0 || kl < 0 || ku < 0 || ldab < kl + ku + 1) {
        if (info)
            *info = -1;
        return -1;
    }

    if (m == 0 || n == 0) {
        *rowcnd = 1.0f;
        *colcnd = 1.0f;
        *amax = 0.0f;
        return 0;
    }

    *amax = 0.0f;
    float rcmin = FLT_MAX, rcmax = 0.0f;

    for (int i = 0; i < m; i++) {
        float rowmax = 0.0f;
        int jstart = (i - kl > 0) ? i - kl : 0;
        int jend = (i + ku < n - 1) ? i + ku : n - 1;
        for (int j = jstart; j <= jend; j++) {
            float v = cabsf(ab[(ku + i - j) + j * ldab]);
            if (v > rowmax)
                rowmax = v;
        }
        if (rowmax == 0.0f) {
            if (info)
                *info = i + 1;
            return i + 1;
        }
        r[i] = 1.0f / rowmax;
        if (rowmax > *amax)
            *amax = rowmax;
        if (r[i] < rcmin)
            rcmin = r[i];
        if (r[i] > rcmax)
            rcmax = r[i];
    }
    *rowcnd = (rcmin == 0.0f) ? 0.0f : rcmin / rcmax;

    float ccmin = FLT_MAX, ccmax = 0.0f;
    for (int j = 0; j < n; j++) {
        float colmax = 0.0f;
        int istart = (j - ku > 0) ? j - ku : 0;
        int iend = (j + kl < m - 1) ? j + kl : m - 1;
        for (int i = istart; i <= iend; i++) {
            float v = r[i] * cabsf(ab[(ku + i - j) + j * ldab]);
            if (v > colmax)
                colmax = v;
        }
        if (colmax == 0.0f) {
            if (info)
                *info = m + j + 1;
            return m + j + 1;
        }
        c[j] = 1.0f / colmax;
        if (c[j] < ccmin)
            ccmin = c[j];
        if (c[j] > ccmax)
            ccmax = c[j];
    }
    *colcnd = (ccmin == 0.0f) ? 0.0f : ccmin / ccmax;
    return 0;
}

/* =========================================================================
 * ZGBEQU — general banded equilibration, double complex
 * ========================================================================= */
LAPACK_KERNEL int zgbequ_ref(int m, int n, int kl, int ku, const double _Complex *ab, int ldab, double *r, double *c,
                             double *rowcnd, double *colcnd, double *amax, int *info) {
    if (info)
        *info = 0;
    if (m < 0 || n < 0 || kl < 0 || ku < 0 || ldab < kl + ku + 1) {
        if (info)
            *info = -1;
        return -1;
    }

    if (m == 0 || n == 0) {
        *rowcnd = 1.0;
        *colcnd = 1.0;
        *amax = 0.0;
        return 0;
    }

    *amax = 0.0;
    double rcmin = DBL_MAX, rcmax = 0.0;

    for (int i = 0; i < m; i++) {
        double rowmax = 0.0;
        int jstart = (i - kl > 0) ? i - kl : 0;
        int jend = (i + ku < n - 1) ? i + ku : n - 1;
        for (int j = jstart; j <= jend; j++) {
            double v = cabs(ab[(ku + i - j) + j * ldab]);
            if (v > rowmax)
                rowmax = v;
        }
        if (rowmax == 0.0) {
            if (info)
                *info = i + 1;
            return i + 1;
        }
        r[i] = 1.0 / rowmax;
        if (rowmax > *amax)
            *amax = rowmax;
        if (r[i] < rcmin)
            rcmin = r[i];
        if (r[i] > rcmax)
            rcmax = r[i];
    }
    *rowcnd = (rcmin == 0.0) ? 0.0 : rcmin / rcmax;

    double ccmin = DBL_MAX, ccmax = 0.0;
    for (int j = 0; j < n; j++) {
        double colmax = 0.0;
        int istart = (j - ku > 0) ? j - ku : 0;
        int iend = (j + kl < m - 1) ? j + kl : m - 1;
        for (int i = istart; i <= iend; i++) {
            double v = r[i] * cabs(ab[(ku + i - j) + j * ldab]);
            if (v > colmax)
                colmax = v;
        }
        if (colmax == 0.0) {
            if (info)
                *info = m + j + 1;
            return m + j + 1;
        }
        c[j] = 1.0 / colmax;
        if (c[j] < ccmin)
            ccmin = c[j];
        if (c[j] > ccmax)
            ccmax = c[j];
    }
    *colcnd = (ccmin == 0.0) ? 0.0 : ccmin / ccmax;
    return 0;
}

/* =========================================================================
 * SGEEQU — general dense equilibration, single precision
 * A[i,j] in column-major: a[j*lda + i]
 * ========================================================================= */
LAPACK_KERNEL int sgeequ_ref(int m, int n, const float *a, int lda, float *r, float *c, float *rowcnd, float *colcnd,
                             float *amax, int *info) {
    if (info)
        *info = 0;
    if (m < 0) {
        if (info)
            *info = -1;
        return -1;
    }
    if (n < 0) {
        if (info)
            *info = -2;
        return -2;
    }
    if (lda < (m > 1 ? m : 1)) {
        if (info)
            *info = -4;
        return -4;
    }

    if (m == 0 || n == 0) {
        *rowcnd = 1.0f;
        *colcnd = 1.0f;
        *amax = 0.0f;
        return 0;
    }

    *amax = 0.0f;
    float rcmin = FLT_MAX, rcmax = 0.0f;

    for (int i = 0; i < m; i++) {
        float rowmax = 0.0f;
        for (int j = 0; j < n; j++) {
            float v = fabsf(a[j * lda + i]);
            if (v > rowmax)
                rowmax = v;
        }
        if (rowmax == 0.0f) {
            if (info)
                *info = i + 1;
            return i + 1;
        }
        r[i] = 1.0f / rowmax;
        if (rowmax > *amax)
            *amax = rowmax;
        if (r[i] < rcmin)
            rcmin = r[i];
        if (r[i] > rcmax)
            rcmax = r[i];
    }
    *rowcnd = (rcmin == 0.0f) ? 0.0f : rcmin / rcmax;

    float ccmin = FLT_MAX, ccmax = 0.0f;
    for (int j = 0; j < n; j++) {
        float colmax = 0.0f;
        for (int i = 0; i < m; i++) {
            float v = r[i] * fabsf(a[j * lda + i]);
            if (v > colmax)
                colmax = v;
        }
        if (colmax == 0.0f) {
            if (info)
                *info = m + j + 1;
            return m + j + 1;
        }
        c[j] = 1.0f / colmax;
        if (c[j] < ccmin)
            ccmin = c[j];
        if (c[j] > ccmax)
            ccmax = c[j];
    }
    *colcnd = (ccmin == 0.0f) ? 0.0f : ccmin / ccmax;
    return 0;
}

/* =========================================================================
 * DGEEQU — general dense equilibration, double precision
 * ========================================================================= */
LAPACK_KERNEL int dgeequ_ref(int m, int n, const double *a, int lda, double *r, double *c, double *rowcnd,
                             double *colcnd, double *amax, int *info) {
    if (info)
        *info = 0;
    if (m < 0 || n < 0 || lda < (m > 1 ? m : 1)) {
        if (info)
            *info = -1;
        return -1;
    }

    if (m == 0 || n == 0) {
        *rowcnd = 1.0;
        *colcnd = 1.0;
        *amax = 0.0;
        return 0;
    }

    *amax = 0.0;
    double rcmin = DBL_MAX, rcmax = 0.0;

    for (int i = 0; i < m; i++) {
        double rowmax = 0.0;
        for (int j = 0; j < n; j++) {
            double v = fabs(a[j * lda + i]);
            if (v > rowmax)
                rowmax = v;
        }
        if (rowmax == 0.0) {
            if (info)
                *info = i + 1;
            return i + 1;
        }
        r[i] = 1.0 / rowmax;
        if (rowmax > *amax)
            *amax = rowmax;
        if (r[i] < rcmin)
            rcmin = r[i];
        if (r[i] > rcmax)
            rcmax = r[i];
    }
    *rowcnd = (rcmin == 0.0) ? 0.0 : rcmin / rcmax;

    double ccmin = DBL_MAX, ccmax = 0.0;
    for (int j = 0; j < n; j++) {
        double colmax = 0.0;
        for (int i = 0; i < m; i++) {
            double v = r[i] * fabs(a[j * lda + i]);
            if (v > colmax)
                colmax = v;
        }
        if (colmax == 0.0) {
            if (info)
                *info = m + j + 1;
            return m + j + 1;
        }
        c[j] = 1.0 / colmax;
        if (c[j] < ccmin)
            ccmin = c[j];
        if (c[j] > ccmax)
            ccmax = c[j];
    }
    *colcnd = (ccmin == 0.0) ? 0.0 : ccmin / ccmax;
    return 0;
}

/* =========================================================================
 * CGEEQU — general dense equilibration, single complex
 * ========================================================================= */
LAPACK_KERNEL int cgeequ_ref(int m, int n, const float _Complex *a, int lda, float *r, float *c, float *rowcnd,
                             float *colcnd, float *amax, int *info) {
    if (info)
        *info = 0;
    if (m < 0 || n < 0 || lda < (m > 1 ? m : 1)) {
        if (info)
            *info = -1;
        return -1;
    }

    if (m == 0 || n == 0) {
        *rowcnd = 1.0f;
        *colcnd = 1.0f;
        *amax = 0.0f;
        return 0;
    }

    *amax = 0.0f;
    float rcmin = FLT_MAX, rcmax = 0.0f;

    for (int i = 0; i < m; i++) {
        float rowmax = 0.0f;
        for (int j = 0; j < n; j++) {
            float v = cabsf(a[j * lda + i]);
            if (v > rowmax)
                rowmax = v;
        }
        if (rowmax == 0.0f) {
            if (info)
                *info = i + 1;
            return i + 1;
        }
        r[i] = 1.0f / rowmax;
        if (rowmax > *amax)
            *amax = rowmax;
        if (r[i] < rcmin)
            rcmin = r[i];
        if (r[i] > rcmax)
            rcmax = r[i];
    }
    *rowcnd = (rcmin == 0.0f) ? 0.0f : rcmin / rcmax;

    float ccmin = FLT_MAX, ccmax = 0.0f;
    for (int j = 0; j < n; j++) {
        float colmax = 0.0f;
        for (int i = 0; i < m; i++) {
            float v = r[i] * cabsf(a[j * lda + i]);
            if (v > colmax)
                colmax = v;
        }
        if (colmax == 0.0f) {
            if (info)
                *info = m + j + 1;
            return m + j + 1;
        }
        c[j] = 1.0f / colmax;
        if (c[j] < ccmin)
            ccmin = c[j];
        if (c[j] > ccmax)
            ccmax = c[j];
    }
    *colcnd = (ccmin == 0.0f) ? 0.0f : ccmin / ccmax;
    return 0;
}

/* =========================================================================
 * ZGEEQU — general dense equilibration, double complex
 * ========================================================================= */
LAPACK_KERNEL int zgeequ_ref(int m, int n, const double _Complex *a, int lda, double *r, double *c, double *rowcnd,
                             double *colcnd, double *amax, int *info) {
    if (info)
        *info = 0;
    if (m < 0 || n < 0 || lda < (m > 1 ? m : 1)) {
        if (info)
            *info = -1;
        return -1;
    }

    if (m == 0 || n == 0) {
        *rowcnd = 1.0;
        *colcnd = 1.0;
        *amax = 0.0;
        return 0;
    }

    *amax = 0.0;
    double rcmin = DBL_MAX, rcmax = 0.0;

    for (int i = 0; i < m; i++) {
        double rowmax = 0.0;
        for (int j = 0; j < n; j++) {
            double v = cabs(a[j * lda + i]);
            if (v > rowmax)
                rowmax = v;
        }
        if (rowmax == 0.0) {
            if (info)
                *info = i + 1;
            return i + 1;
        }
        r[i] = 1.0 / rowmax;
        if (rowmax > *amax)
            *amax = rowmax;
        if (r[i] < rcmin)
            rcmin = r[i];
        if (r[i] > rcmax)
            rcmax = r[i];
    }
    *rowcnd = (rcmin == 0.0) ? 0.0 : rcmin / rcmax;

    double ccmin = DBL_MAX, ccmax = 0.0;
    for (int j = 0; j < n; j++) {
        double colmax = 0.0;
        for (int i = 0; i < m; i++) {
            double v = r[i] * cabs(a[j * lda + i]);
            if (v > colmax)
                colmax = v;
        }
        if (colmax == 0.0) {
            if (info)
                *info = m + j + 1;
            return m + j + 1;
        }
        c[j] = 1.0 / colmax;
        if (c[j] < ccmin)
            ccmin = c[j];
        if (c[j] > ccmax)
            ccmax = c[j];
    }
    *colcnd = (ccmin == 0.0) ? 0.0 : ccmin / ccmax;
    return 0;
}
