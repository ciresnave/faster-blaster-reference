/*
 * pbequ_ref.c - Symmetric Positive-Definite Matrix Equilibration
 *
 * Implements LAPACK PBEQU, POEQU, and PPEQU routines that compute row/column
 * scaling factors (using only the diagonal) for symmetric positive-definite
 * matrices in banded, dense, and packed storage respectively.
 *
 * Families (12 operations):
 *   PBEQU (4): spbequ, dpbequ, cpbequ, zpbequ — PD banded kd×n
 *   POEQU (4): spoequ, dpoequ, cpoequ, zpoequ — PD dense n×n
 *   PPEQU (4): sppequ, dppequ, cppequ, zppequ — PD packed n×n
 *
 * Algorithm:
 *   s[i] = 1 / sqrt(|A[i,i]|)   (scale from diagonal only)
 *   scond = min(s) / max(s)
 *   amax  = max diagonal value
 *
 * Banded storage (upper, column-major):  A[i,i] at ab[kd + i*ldab]
 * Banded storage (lower, column-major):  A[i,i] at ab[0  + i*ldab]
 * Dense storage (column-major):          A[i,i] at a[i*lda + i]
 * Packed upper:  A[j,j] at ap[j*(j+3)/2]
 * Packed lower:  A[j,j] at ap[j*n - j*(j-1)/2]
 */

#include <blas_reference.h>
#include <float.h>
#include <math.h>


/* =========================================================================
 * SPBEQU — PD banded equilibration, single precision
 * ========================================================================= */
LAPACK_KERNEL int spbequ_ref(char uplo, int n, int kd, const float *ab, int ldab, float *s, float *scond, float *amax,
                             int *info) {
    if (info)
        *info = 0;
    if (uplo != 'U' && uplo != 'u' && uplo != 'L' && uplo != 'l') {
        if (info)
            *info = -1;
        return -1;
    }
    if (n < 0) {
        if (info)
            *info = -2;
        return -2;
    }
    if (kd < 0) {
        if (info)
            *info = -3;
        return -3;
    }
    if (ldab < kd + 1) {
        if (info)
            *info = -5;
        return -5;
    }

    if (n == 0) {
        *scond = 1.0f;
        *amax = 0.0f;
        return 0;
    }

    /* Diagonal row in banded storage */
    int diagrow = (uplo == 'U' || uplo == 'u') ? kd : 0;

    *amax = 0.0f;
    float smin = FLT_MAX, smax = 0.0f;
    for (int i = 0; i < n; i++) {
        float diag = ab[diagrow + i * ldab];
        if (diag <= 0.0f) {
            if (info)
                *info = i + 1;
            return i + 1;
        }
        s[i] = 1.0f / sqrtf(diag);
        if (diag > *amax)
            *amax = diag;
        if (s[i] < smin)
            smin = s[i];
        if (s[i] > smax)
            smax = s[i];
    }
    *scond = (smin == 0.0f) ? 0.0f : smin / smax;
    return 0;
}

/* =========================================================================
 * DPBEQU — PD banded equilibration, double precision
 * ========================================================================= */
LAPACK_KERNEL int dpbequ_ref(char uplo, int n, int kd, const double *ab, int ldab, double *s, double *scond,
                             double *amax, int *info) {
    if (info)
        *info = 0;
    if (uplo != 'U' && uplo != 'u' && uplo != 'L' && uplo != 'l') {
        if (info)
            *info = -1;
        return -1;
    }
    if (n < 0 || kd < 0 || ldab < kd + 1) {
        if (info)
            *info = -2;
        return -2;
    }

    if (n == 0) {
        *scond = 1.0;
        *amax = 0.0;
        return 0;
    }

    int diagrow = (uplo == 'U' || uplo == 'u') ? kd : 0;

    *amax = 0.0;
    double smin = DBL_MAX, smax = 0.0;
    for (int i = 0; i < n; i++) {
        double diag = ab[diagrow + i * ldab];
        if (diag <= 0.0) {
            if (info)
                *info = i + 1;
            return i + 1;
        }
        s[i] = 1.0 / sqrt(diag);
        if (diag > *amax)
            *amax = diag;
        if (s[i] < smin)
            smin = s[i];
        if (s[i] > smax)
            smax = s[i];
    }
    *scond = (smin == 0.0) ? 0.0 : smin / smax;
    return 0;
}

/* =========================================================================
 * CPBEQU — PD banded equilibration, single complex
 * Diagonal is real for Hermitian PD: A[i,i] = real(ab[diagrow + i*ldab])
 * ========================================================================= */
LAPACK_KERNEL int cpbequ_ref(char uplo, int n, int kd, const float _Complex *ab, int ldab, float *s, float *scond,
                             float *amax, int *info) {
    if (info)
        *info = 0;
    if (uplo != 'U' && uplo != 'u' && uplo != 'L' && uplo != 'l') {
        if (info)
            *info = -1;
        return -1;
    }
    if (n < 0 || kd < 0 || ldab < kd + 1) {
        if (info)
            *info = -2;
        return -2;
    }

    if (n == 0) {
        *scond = 1.0f;
        *amax = 0.0f;
        return 0;
    }

    int diagrow = (uplo == 'U' || uplo == 'u') ? kd : 0;

    *amax = 0.0f;
    float smin = FLT_MAX, smax = 0.0f;
    for (int i = 0; i < n; i++) {
        float diag = crealf(ab[diagrow + i * ldab]);
        if (diag <= 0.0f) {
            if (info)
                *info = i + 1;
            return i + 1;
        }
        s[i] = 1.0f / sqrtf(diag);
        if (diag > *amax)
            *amax = diag;
        if (s[i] < smin)
            smin = s[i];
        if (s[i] > smax)
            smax = s[i];
    }
    *scond = (smin == 0.0f) ? 0.0f : smin / smax;
    return 0;
}

/* =========================================================================
 * ZPBEQU — PD banded equilibration, double complex
 * ========================================================================= */
LAPACK_KERNEL int zpbequ_ref(char uplo, int n, int kd, const double _Complex *ab, int ldab, double *s, double *scond,
                             double *amax, int *info) {
    if (info)
        *info = 0;
    if (uplo != 'U' && uplo != 'u' && uplo != 'L' && uplo != 'l') {
        if (info)
            *info = -1;
        return -1;
    }
    if (n < 0 || kd < 0 || ldab < kd + 1) {
        if (info)
            *info = -2;
        return -2;
    }

    if (n == 0) {
        *scond = 1.0;
        *amax = 0.0;
        return 0;
    }

    int diagrow = (uplo == 'U' || uplo == 'u') ? kd : 0;

    *amax = 0.0;
    double smin = DBL_MAX, smax = 0.0;
    for (int i = 0; i < n; i++) {
        double diag = creal(ab[diagrow + i * ldab]);
        if (diag <= 0.0) {
            if (info)
                *info = i + 1;
            return i + 1;
        }
        s[i] = 1.0 / sqrt(diag);
        if (diag > *amax)
            *amax = diag;
        if (s[i] < smin)
            smin = s[i];
        if (s[i] > smax)
            smax = s[i];
    }
    *scond = (smin == 0.0) ? 0.0 : smin / smax;
    return 0;
}

/* =========================================================================
 * SPOEQU — PD dense equilibration, single precision
 * A[i,i] at a[i*lda + i]  (column-major)
 * ========================================================================= */
LAPACK_KERNEL int spoequ_ref(int n, const float *a, int lda, float *s, float *scond, float *amax, int *info) {
    if (info)
        *info = 0;
    if (n < 0) {
        if (info)
            *info = -1;
        return -1;
    }
    if (lda < (n > 1 ? n : 1)) {
        if (info)
            *info = -3;
        return -3;
    }

    if (n == 0) {
        *scond = 1.0f;
        *amax = 0.0f;
        return 0;
    }

    *amax = 0.0f;
    float smin = FLT_MAX, smax = 0.0f;
    for (int i = 0; i < n; i++) {
        float diag = a[i * lda + i];
        if (diag <= 0.0f) {
            if (info)
                *info = i + 1;
            return i + 1;
        }
        s[i] = 1.0f / sqrtf(diag);
        if (diag > *amax)
            *amax = diag;
        if (s[i] < smin)
            smin = s[i];
        if (s[i] > smax)
            smax = s[i];
    }
    *scond = (smin == 0.0f) ? 0.0f : smin / smax;
    return 0;
}

/* =========================================================================
 * DPOEQU — PD dense equilibration, double precision
 * ========================================================================= */
LAPACK_KERNEL int dpoequ_ref(int n, const double *a, int lda, double *s, double *scond, double *amax, int *info) {
    if (info)
        *info = 0;
    if (n < 0 || lda < (n > 1 ? n : 1)) {
        if (info)
            *info = -1;
        return -1;
    }

    if (n == 0) {
        *scond = 1.0;
        *amax = 0.0;
        return 0;
    }

    *amax = 0.0;
    double smin = DBL_MAX, smax = 0.0;
    for (int i = 0; i < n; i++) {
        double diag = a[i * lda + i];
        if (diag <= 0.0) {
            if (info)
                *info = i + 1;
            return i + 1;
        }
        s[i] = 1.0 / sqrt(diag);
        if (diag > *amax)
            *amax = diag;
        if (s[i] < smin)
            smin = s[i];
        if (s[i] > smax)
            smax = s[i];
    }
    *scond = (smin == 0.0) ? 0.0 : smin / smax;
    return 0;
}

/* =========================================================================
 * CPOEQU — PD dense equilibration, single complex (Hermitian: diag is real)
 * A[i,i] at a[i*lda + i], take real part
 * ========================================================================= */
LAPACK_KERNEL int cpoequ_ref(int n, const float _Complex *a, int lda, float *s, float *scond, float *amax, int *info) {
    if (info)
        *info = 0;
    if (n < 0 || lda < (n > 1 ? n : 1)) {
        if (info)
            *info = -1;
        return -1;
    }

    if (n == 0) {
        *scond = 1.0f;
        *amax = 0.0f;
        return 0;
    }

    *amax = 0.0f;
    float smin = FLT_MAX, smax = 0.0f;
    for (int i = 0; i < n; i++) {
        float diag = crealf(a[i * lda + i]);
        if (diag <= 0.0f) {
            if (info)
                *info = i + 1;
            return i + 1;
        }
        s[i] = 1.0f / sqrtf(diag);
        if (diag > *amax)
            *amax = diag;
        if (s[i] < smin)
            smin = s[i];
        if (s[i] > smax)
            smax = s[i];
    }
    *scond = (smin == 0.0f) ? 0.0f : smin / smax;
    return 0;
}

/* =========================================================================
 * ZPOEQU — PD dense equilibration, double complex
 * ========================================================================= */
LAPACK_KERNEL int zpoequ_ref(int n, const double _Complex *a, int lda, double *s, double *scond, double *amax,
                             int *info) {
    if (info)
        *info = 0;
    if (n < 0 || lda < (n > 1 ? n : 1)) {
        if (info)
            *info = -1;
        return -1;
    }

    if (n == 0) {
        *scond = 1.0;
        *amax = 0.0;
        return 0;
    }

    *amax = 0.0;
    double smin = DBL_MAX, smax = 0.0;
    for (int i = 0; i < n; i++) {
        double diag = creal(a[i * lda + i]);
        if (diag <= 0.0) {
            if (info)
                *info = i + 1;
            return i + 1;
        }
        s[i] = 1.0 / sqrt(diag);
        if (diag > *amax)
            *amax = diag;
        if (s[i] < smin)
            smin = s[i];
        if (s[i] > smax)
            smax = s[i];
    }
    *scond = (smin == 0.0) ? 0.0 : smin / smax;
    return 0;
}

/* =========================================================================
 * SPPEQU — PD packed equilibration, single precision
 *
 * Packed storage layout:
 *   Upper: A[i,j] (i<=j) at ap[j*(j+1)/2 + i], so A[j,j] at ap[j*(j+3)/2]
 *   Lower: A[i,j] (i>=j) at ap[j*n - j*(j-1)/2 + (i-j)]
 *            so A[j,j] at ap[j*n - j*(j-1)/2]
 * ========================================================================= */
LAPACK_KERNEL int sppequ_ref(char uplo, int n, const float *ap, float *s, float *scond, float *amax, int *info) {
    if (info)
        *info = 0;
    if (uplo != 'U' && uplo != 'u' && uplo != 'L' && uplo != 'l') {
        if (info)
            *info = -1;
        return -1;
    }
    if (n < 0) {
        if (info)
            *info = -2;
        return -2;
    }

    if (n == 0) {
        *scond = 1.0f;
        *amax = 0.0f;
        return 0;
    }

    int is_upper = (uplo == 'U' || uplo == 'u');
    *amax = 0.0f;
    float smin = FLT_MAX, smax = 0.0f;
    for (int j = 0; j < n; j++) {
        int diag_idx = is_upper ? (j * (j + 3)) / 2 : (j * n - j * (j - 1) / 2);
        float diag = ap[diag_idx];
        if (diag <= 0.0f) {
            if (info)
                *info = j + 1;
            return j + 1;
        }
        s[j] = 1.0f / sqrtf(diag);
        if (diag > *amax)
            *amax = diag;
        if (s[j] < smin)
            smin = s[j];
        if (s[j] > smax)
            smax = s[j];
    }
    *scond = (smin == 0.0f) ? 0.0f : smin / smax;
    return 0;
}

/* =========================================================================
 * DPPEQU — PD packed equilibration, double precision
 * ========================================================================= */
LAPACK_KERNEL int dppequ_ref(char uplo, int n, const double *ap, double *s, double *scond, double *amax, int *info) {
    if (info)
        *info = 0;
    if (uplo != 'U' && uplo != 'u' && uplo != 'L' && uplo != 'l') {
        if (info)
            *info = -1;
        return -1;
    }
    if (n < 0) {
        if (info)
            *info = -2;
        return -2;
    }

    if (n == 0) {
        *scond = 1.0;
        *amax = 0.0;
        return 0;
    }

    int is_upper = (uplo == 'U' || uplo == 'u');
    *amax = 0.0;
    double smin = DBL_MAX, smax = 0.0;
    for (int j = 0; j < n; j++) {
        int diag_idx = is_upper ? (j * (j + 3)) / 2 : (j * n - j * (j - 1) / 2);
        double diag = ap[diag_idx];
        if (diag <= 0.0) {
            if (info)
                *info = j + 1;
            return j + 1;
        }
        s[j] = 1.0 / sqrt(diag);
        if (diag > *amax)
            *amax = diag;
        if (s[j] < smin)
            smin = s[j];
        if (s[j] > smax)
            smax = s[j];
    }
    *scond = (smin == 0.0) ? 0.0 : smin / smax;
    return 0;
}

/* =========================================================================
 * CPPEQU — PD packed equilibration, single complex (Hermitian: diag is real)
 * ========================================================================= */
LAPACK_KERNEL int cppequ_ref(char uplo, int n, const float _Complex *ap, float *s, float *scond, float *amax,
                             int *info) {
    if (info)
        *info = 0;
    if (uplo != 'U' && uplo != 'u' && uplo != 'L' && uplo != 'l') {
        if (info)
            *info = -1;
        return -1;
    }
    if (n < 0) {
        if (info)
            *info = -2;
        return -2;
    }

    if (n == 0) {
        *scond = 1.0f;
        *amax = 0.0f;
        return 0;
    }

    int is_upper = (uplo == 'U' || uplo == 'u');
    *amax = 0.0f;
    float smin = FLT_MAX, smax = 0.0f;
    for (int j = 0; j < n; j++) {
        int diag_idx = is_upper ? (j * (j + 3)) / 2 : (j * n - j * (j - 1) / 2);
        float diag = crealf(ap[diag_idx]);
        if (diag <= 0.0f) {
            if (info)
                *info = j + 1;
            return j + 1;
        }
        s[j] = 1.0f / sqrtf(diag);
        if (diag > *amax)
            *amax = diag;
        if (s[j] < smin)
            smin = s[j];
        if (s[j] > smax)
            smax = s[j];
    }
    *scond = (smin == 0.0f) ? 0.0f : smin / smax;
    return 0;
}

/* =========================================================================
 * ZPPEQU — PD packed equilibration, double complex
 * ========================================================================= */
LAPACK_KERNEL int zppequ_ref(char uplo, int n, const double _Complex *ap, double *s, double *scond, double *amax,
                             int *info) {
    if (info)
        *info = 0;
    if (uplo != 'U' && uplo != 'u' && uplo != 'L' && uplo != 'l') {
        if (info)
            *info = -1;
        return -1;
    }
    if (n < 0) {
        if (info)
            *info = -2;
        return -2;
    }

    if (n == 0) {
        *scond = 1.0;
        *amax = 0.0;
        return 0;
    }

    int is_upper = (uplo == 'U' || uplo == 'u');
    *amax = 0.0;
    double smin = DBL_MAX, smax = 0.0;
    for (int j = 0; j < n; j++) {
        int diag_idx = is_upper ? (j * (j + 3)) / 2 : (j * n - j * (j - 1) / 2);
        double diag = creal(ap[diag_idx]);
        if (diag <= 0.0) {
            if (info)
                *info = j + 1;
            return j + 1;
        }
        s[j] = 1.0 / sqrt(diag);
        if (diag > *amax)
            *amax = diag;
        if (s[j] < smin)
            smin = s[j];
        if (s[j] > smax)
            smax = s[j];
    }
    *scond = (smin == 0.0) ? 0.0 : smin / smax;
    return 0;
}
