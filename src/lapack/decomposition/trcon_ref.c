/*
 * trcon_ref.c - Triangular Matrix Condition Number Estimation
 *
 * Implements LAPACK TRCON/TBCON/TPCON routines that estimate the reciprocal
 * condition number of a triangular (full, banded, or packed) matrix.
 *
 * Variants:
 *   TRCON  (12): {s,d,c,z} × {tr,tb,tp}con
 *   - strcon, dtrcon, ctrcon, ztrcon  — full triangular, stored in a[lda*n]
 *   - stbcon, dtbcon, ctbcon, ztbcon  — banded triangular, stored in ab[ldab*n]
 *   - stpcon, dtpcon, ctpcon, ztpcon  — packed triangular, stored in ap[n*(n+1)/2]
 *
 * Algorithm (diagonal bound estimator):
 *   1. Compute anorm = ||A||_1 or ||A||_∞ from A directly.
 *   2. For non-unit diag: ainvnorm = max_k(1/|A[k,k]|) = 1/min_k|A[k,k]|
 *      For unit diag:     ainvnorm = 1.0
 *   3. rcond = 1 / (anorm * ainvnorm)
 *
 * Note: This is a simple reference estimator; not as tight as LAPACK's
 *       LATBS-based inverse-power-iteration approach.
 */

#include <blas_reference.h>
#include <float.h>
#include <math.h>


/* =========================================================================
 * Internal helpers: compute 1-norm and inf-norm of a square triangular matrix
 * in full storage (row-major, a[i*lda+j]).
 * ========================================================================= */

/* 1-norm = max column sum of |A[i,j]| */
static float tri_onenorm_s(char uplo, char diag, int n, const float *a, int lda) {
    float maxcol = 0.0f;
    for (int j = 0; j < n; j++) {
        float colsum = 0.0f;
        if (diag == 'U' || diag == 'u')
            colsum = 1.0f; /* unit diagonal */
        int istart = (uplo == 'U' || uplo == 'u') ? 0 : j + 1;
        int iend = (uplo == 'U' || uplo == 'u') ? j : n;
        /* off-diagonal part — column-major: A[i,j] at a[j*lda+i] */
        for (int i = istart; i < iend; i++)
            colsum += fabsf(a[j * lda + i]);
        /* diagonal contribution for non-unit */
        if (diag != 'U' && diag != 'u')
            colsum += fabsf(a[j * lda + j]);
        if (colsum > maxcol)
            maxcol = colsum;
    }
    return maxcol;
}

/* inf-norm = max row sum of |A[i,j]| */
static float tri_infnorm_s(char uplo, char diag, int n, const float *a, int lda) {
    float maxrow = 0.0f;
    for (int i = 0; i < n; i++) {
        float rowsum = 0.0f;
        if (diag == 'U' || diag == 'u')
            rowsum = 1.0f;
        int jstart = (uplo == 'U' || uplo == 'u') ? i + 1 : 0;
        int jend = (uplo == 'U' || uplo == 'u') ? n : i;
        for (int j = jstart; j < jend; j++)
            rowsum += fabsf(a[j * lda + i]);
        if (diag != 'U' && diag != 'u')
            rowsum += fabsf(a[i * lda + i]);
        if (rowsum > maxrow)
            maxrow = rowsum;
    }
    return maxrow;
}

static double tri_onenorm_d(char uplo, char diag, int n, const double *a, int lda) {
    double maxcol = 0.0;
    for (int j = 0; j < n; j++) {
        double colsum = (diag == 'U' || diag == 'u') ? 1.0 : 0.0;
        int istart = (uplo == 'U' || uplo == 'u') ? 0 : j + 1;
        int iend = (uplo == 'U' || uplo == 'u') ? j : n;
        for (int i = istart; i < iend; i++)
            colsum += fabs(a[j * lda + i]);
        if (diag != 'U' && diag != 'u')
            colsum += fabs(a[j * lda + j]);
        if (colsum > maxcol)
            maxcol = colsum;
    }
    return maxcol;
}

static double tri_infnorm_d(char uplo, char diag, int n, const double *a, int lda) {
    double maxrow = 0.0;
    for (int i = 0; i < n; i++) {
        double rowsum = (diag == 'U' || diag == 'u') ? 1.0 : 0.0;
        int jstart = (uplo == 'U' || uplo == 'u') ? i + 1 : 0;
        int jend = (uplo == 'U' || uplo == 'u') ? n : i;
        for (int j = jstart; j < jend; j++)
            rowsum += fabs(a[j * lda + i]);
        if (diag != 'U' && diag != 'u')
            rowsum += fabs(a[i * lda + i]);
        if (rowsum > maxrow)
            maxrow = rowsum;
    }
    return maxrow;
}

static float tri_onenorm_c(char uplo, char diag, int n, const float _Complex *a, int lda) {
    float maxcol = 0.0f;
    for (int j = 0; j < n; j++) {
        float colsum = (diag == 'U' || diag == 'u') ? 1.0f : 0.0f;
        int istart = (uplo == 'U' || uplo == 'u') ? 0 : j + 1;
        int iend = (uplo == 'U' || uplo == 'u') ? j : n;
        for (int i = istart; i < iend; i++)
            colsum += cabsf(a[j * lda + i]);
        if (diag != 'U' && diag != 'u')
            colsum += cabsf(a[j * lda + j]);
        if (colsum > maxcol)
            maxcol = colsum;
    }
    return maxcol;
}

static float tri_infnorm_c(char uplo, char diag, int n, const float _Complex *a, int lda) {
    float maxrow = 0.0f;
    for (int i = 0; i < n; i++) {
        float rowsum = (diag == 'U' || diag == 'u') ? 1.0f : 0.0f;
        int jstart = (uplo == 'U' || uplo == 'u') ? i + 1 : 0;
        int jend = (uplo == 'U' || uplo == 'u') ? n : i;
        for (int j = jstart; j < jend; j++)
            rowsum += cabsf(a[j * lda + i]);
        if (diag != 'U' && diag != 'u')
            rowsum += cabsf(a[i * lda + i]);
        if (rowsum > maxrow)
            maxrow = rowsum;
    }
    return maxrow;
}

static double tri_onenorm_z(char uplo, char diag, int n, const double _Complex *a, int lda) {
    double maxcol = 0.0;
    for (int j = 0; j < n; j++) {
        double colsum = (diag == 'U' || diag == 'u') ? 1.0 : 0.0;
        int istart = (uplo == 'U' || uplo == 'u') ? 0 : j + 1;
        int iend = (uplo == 'U' || uplo == 'u') ? j : n;
        for (int i = istart; i < iend; i++)
            colsum += cabs(a[j * lda + i]);
        if (diag != 'U' && diag != 'u')
            colsum += cabs(a[j * lda + j]);
        if (colsum > maxcol)
            maxcol = colsum;
    }
    return maxcol;
}

static double tri_infnorm_z(char uplo, char diag, int n, const double _Complex *a, int lda) {
    double maxrow = 0.0;
    for (int i = 0; i < n; i++) {
        double rowsum = (diag == 'U' || diag == 'u') ? 1.0 : 0.0;
        int jstart = (uplo == 'U' || uplo == 'u') ? i + 1 : 0;
        int jend = (uplo == 'U' || uplo == 'u') ? n : i;
        for (int j = jstart; j < jend; j++)
            rowsum += cabs(a[j * lda + i]);
        if (diag != 'U' && diag != 'u')
            rowsum += cabs(a[i * lda + i]);
        if (rowsum > maxrow)
            maxrow = rowsum;
    }
    return maxrow;
}

/* =========================================================================
 * STRCON — full triangular, single precision
 *
 * Parameters:
 *   norm  : '1'/'O' — 1-norm,  'I' — infinity norm
 *   uplo  : 'U' upper / 'L' lower triangular
 *   diag  : 'N' non-unit / 'U' unit diagonal
 *   n     : matrix order
 *   a     : triangular matrix of size lda*n
 *   lda   : leading dimension
 *   rcond : output — reciprocal condition number
 *   work  : float workspace of 3*n (unused)
 *   iwork : int workspace of n (unused)
 *   info  : 0 on success
 * ========================================================================= */
LAPACK_KERNEL int strcon_ref(char norm, char uplo, char diag, int n, const float *a, int lda, float *rcond, float *work,
                             int *iwork, int *info) {
    (void)work;
    (void)iwork;

    if (info)
        *info = 0;
    if (n < 0) {
        if (info)
            *info = -4;
        return -4;
    }
    if (lda < (n > 1 ? n : 1)) {
        if (info)
            *info = -6;
        return -6;
    }

    if (n == 0) {
        *rcond = 1.0f;
        return 0;
    }

    /* Compute anorm from A */
    float anorm;
    if (norm == 'I' || norm == 'i')
        anorm = tri_infnorm_s(uplo, diag, n, a, lda);
    else
        anorm = tri_onenorm_s(uplo, diag, n, a, lda);

    if (anorm == 0.0f) {
        *rcond = 0.0f;
        return 0;
    }

    /* Diagonal bound on ||A^{-1}||: max_k(1/|A[k,k]|) */
    if (diag == 'U' || diag == 'u') {
        /* Unit triangular: diagonal is 1 → ainvnorm = 1 */
        *rcond = 1.0f / anorm;
    } else {
        float min_diag = FLT_MAX;
        for (int k = 0; k < n; k++) {
            float d = fabsf(a[k * lda + k]);
            if (d < min_diag)
                min_diag = d;
        }
        if (min_diag == 0.0f) {
            *rcond = 0.0f;
            return 0;
        }
        *rcond = min_diag / anorm;
    }
    if (*rcond > 1.0f)
        *rcond = 1.0f;
    return 0;
}

/* =========================================================================
 * DTRCON — full triangular, double precision
 * ========================================================================= */
LAPACK_KERNEL int dtrcon_ref(char norm, char uplo, char diag, int n, const double *a, int lda, double *rcond,
                             double *work, int *iwork, int *info) {
    (void)work;
    (void)iwork;

    if (info)
        *info = 0;
    if (n < 0) {
        if (info)
            *info = -4;
        return -4;
    }
    if (lda < (n > 1 ? n : 1)) {
        if (info)
            *info = -6;
        return -6;
    }

    if (n == 0) {
        *rcond = 1.0;
        return 0;
    }

    double anorm;
    if (norm == 'I' || norm == 'i')
        anorm = tri_infnorm_d(uplo, diag, n, a, lda);
    else
        anorm = tri_onenorm_d(uplo, diag, n, a, lda);

    if (anorm == 0.0) {
        *rcond = 0.0;
        return 0;
    }

    if (diag == 'U' || diag == 'u') {
        *rcond = 1.0 / anorm;
    } else {
        double min_diag = DBL_MAX;
        for (int k = 0; k < n; k++) {
            double d = fabs(a[k * lda + k]);
            if (d < min_diag)
                min_diag = d;
        }
        if (min_diag == 0.0) {
            *rcond = 0.0;
            return 0;
        }
        *rcond = min_diag / anorm;
    }
    if (*rcond > 1.0)
        *rcond = 1.0;
    return 0;
}

/* =========================================================================
 * CTRCON — full triangular, complex single precision
 * ========================================================================= */
LAPACK_KERNEL int ctrcon_ref(char norm, char uplo, char diag, int n, const float _Complex *a, int lda, float *rcond,
                             float _Complex *work, float *rwork, int *info) {
    (void)work;
    (void)rwork;

    if (info)
        *info = 0;
    if (n < 0) {
        if (info)
            *info = -4;
        return -4;
    }
    if (lda < (n > 1 ? n : 1)) {
        if (info)
            *info = -6;
        return -6;
    }

    if (n == 0) {
        *rcond = 1.0f;
        return 0;
    }

    float anorm;
    if (norm == 'I' || norm == 'i')
        anorm = tri_infnorm_c(uplo, diag, n, a, lda);
    else
        anorm = tri_onenorm_c(uplo, diag, n, a, lda);

    if (anorm == 0.0f) {
        *rcond = 0.0f;
        return 0;
    }

    if (diag == 'U' || diag == 'u') {
        *rcond = 1.0f / anorm;
    } else {
        float min_diag = FLT_MAX;
        for (int k = 0; k < n; k++) {
            float d = cabsf(a[k * lda + k]);
            if (d < min_diag)
                min_diag = d;
        }
        if (min_diag == 0.0f) {
            *rcond = 0.0f;
            return 0;
        }
        *rcond = min_diag / anorm;
    }
    if (*rcond > 1.0f)
        *rcond = 1.0f;
    return 0;
}

/* =========================================================================
 * ZTRCON — full triangular, complex double precision
 * ========================================================================= */
LAPACK_KERNEL int ztrcon_ref(char norm, char uplo, char diag, int n, const double _Complex *a, int lda, double *rcond,
                             double _Complex *work, double *rwork, int *info) {
    (void)work;
    (void)rwork;

    if (info)
        *info = 0;
    if (n < 0) {
        if (info)
            *info = -4;
        return -4;
    }
    if (lda < (n > 1 ? n : 1)) {
        if (info)
            *info = -6;
        return -6;
    }

    if (n == 0) {
        *rcond = 1.0;
        return 0;
    }

    double anorm;
    if (norm == 'I' || norm == 'i')
        anorm = tri_infnorm_z(uplo, diag, n, a, lda);
    else
        anorm = tri_onenorm_z(uplo, diag, n, a, lda);

    if (anorm == 0.0) {
        *rcond = 0.0;
        return 0;
    }

    if (diag == 'U' || diag == 'u') {
        *rcond = 1.0 / anorm;
    } else {
        double min_diag = DBL_MAX;
        for (int k = 0; k < n; k++) {
            double d = cabs(a[k * lda + k]);
            if (d < min_diag)
                min_diag = d;
        }
        if (min_diag == 0.0) {
            *rcond = 0.0;
            return 0;
        }
        *rcond = min_diag / anorm;
    }
    if (*rcond > 1.0)
        *rcond = 1.0;
    return 0;
}

/* =========================================================================
 * STBCON — banded triangular, single precision
 *
 * Triangular banded storage: ab[ldab*n] with kd super/sub-diagonals.
 * For upper: ab[kd + i - j, j] = A[i,j] for max(0,j-kd)<=i<=j
 * For lower: ab[i - j, j]       = A[i,j] for j<=i<=min(n-1,j+kd)
 *
 * Parameters:
 *   norm, uplo, diag: same as STRCON
 *   kd   : number of super-diagonals (upper) or sub-diagonals (lower)
 *   ab   : banded storage array of size ldab × n
 *   ldab : leading dimension of ab
 * ========================================================================= */
LAPACK_KERNEL int stbcon_ref(char norm, char uplo, char diag, int n, int kd, const float *ab, int ldab, float *rcond,
                             float *work, int *iwork, int *info) {
    (void)work;
    (void)iwork;

    if (info)
        *info = 0;
    if (n < 0) {
        if (info)
            *info = -4;
        return -4;
    }
    if (kd < 0) {
        if (info)
            *info = -5;
        return -5;
    }

    if (n == 0) {
        *rcond = 1.0f;
        return 0;
    }

    int is_upper = (uplo == 'U' || uplo == 'u');

    /* Compute anorm using column sums (1-norm) or row sums (inf-norm) */
    float anorm = 0.0f;
    if (norm != 'I' && norm != 'i') {
        /* 1-norm: max column sum */
        for (int j = 0; j < n; j++) {
            float colsum = 0.0f;
            int istart = is_upper ? (j - kd > 0 ? j - kd : 0) : j;
            int iend = is_upper ? j : (j + kd < n - 1 ? j + kd : n - 1);
            for (int i = istart; i <= iend; i++) {
                if (i == j && (diag == 'U' || diag == 'u')) {
                    colsum += 1.0f;
                    continue;
                }
                int row = is_upper ? (kd + i - j) : (i - j);
                colsum += fabsf(ab[row * ldab + j]);
            }
            if (colsum > anorm)
                anorm = colsum;
        }
    } else {
        /* inf-norm: max row sum */
        for (int i = 0; i < n; i++) {
            float rowsum = 0.0f;
            int jstart = is_upper ? i : (i - kd > 0 ? i - kd : 0);
            int jend = is_upper ? (i + kd < n - 1 ? i + kd : n - 1) : i;
            for (int j = jstart; j <= jend; j++) {
                if (i == j && (diag == 'U' || diag == 'u')) {
                    rowsum += 1.0f;
                    continue;
                }
                int row = is_upper ? (kd + i - j) : (i - j);
                rowsum += fabsf(ab[row * ldab + j]);
            }
            if (rowsum > anorm)
                anorm = rowsum;
        }
    }

    if (anorm == 0.0f) {
        *rcond = 0.0f;
        return 0;
    }

    if (diag == 'U' || diag == 'u') {
        *rcond = 1.0f / anorm;
    } else {
        float min_diag = FLT_MAX;
        int diag_row = is_upper ? kd : 0;
        for (int j = 0; j < n; j++) {
            float d = fabsf(ab[diag_row * ldab + j]);
            if (d < min_diag)
                min_diag = d;
        }
        if (min_diag == 0.0f) {
            *rcond = 0.0f;
            return 0;
        }
        *rcond = min_diag / anorm;
    }
    if (*rcond > 1.0f)
        *rcond = 1.0f;
    return 0;
}

/* =========================================================================
 * DTBCON — banded triangular, double precision
 * ========================================================================= */
LAPACK_KERNEL int dtbcon_ref(char norm, char uplo, char diag, int n, int kd, const double *ab, int ldab, double *rcond,
                             double *work, int *iwork, int *info) {
    (void)work;
    (void)iwork;

    if (info)
        *info = 0;
    if (n < 0) {
        if (info)
            *info = -4;
        return -4;
    }
    if (kd < 0) {
        if (info)
            *info = -5;
        return -5;
    }

    if (n == 0) {
        *rcond = 1.0;
        return 0;
    }

    int is_upper = (uplo == 'U' || uplo == 'u');

    double anorm = 0.0;
    if (norm != 'I' && norm != 'i') {
        for (int j = 0; j < n; j++) {
            double colsum = 0.0;
            int istart = is_upper ? (j - kd > 0 ? j - kd : 0) : j;
            int iend = is_upper ? j : (j + kd < n - 1 ? j + kd : n - 1);
            for (int i = istart; i <= iend; i++) {
                if (i == j && (diag == 'U' || diag == 'u')) {
                    colsum += 1.0;
                    continue;
                }
                int row = is_upper ? (kd + i - j) : (i - j);
                colsum += fabs(ab[row * ldab + j]);
            }
            if (colsum > anorm)
                anorm = colsum;
        }
    } else {
        for (int i = 0; i < n; i++) {
            double rowsum = 0.0;
            int jstart = is_upper ? i : (i - kd > 0 ? i - kd : 0);
            int jend = is_upper ? (i + kd < n - 1 ? i + kd : n - 1) : i;
            for (int j = jstart; j <= jend; j++) {
                if (i == j && (diag == 'U' || diag == 'u')) {
                    rowsum += 1.0;
                    continue;
                }
                int row = is_upper ? (kd + i - j) : (i - j);
                rowsum += fabs(ab[row * ldab + j]);
            }
            if (rowsum > anorm)
                anorm = rowsum;
        }
    }

    if (anorm == 0.0) {
        *rcond = 0.0;
        return 0;
    }

    if (diag == 'U' || diag == 'u') {
        *rcond = 1.0 / anorm;
    } else {
        double min_diag = DBL_MAX;
        int diag_row = is_upper ? kd : 0;
        for (int j = 0; j < n; j++) {
            double d = fabs(ab[diag_row * ldab + j]);
            if (d < min_diag)
                min_diag = d;
        }
        if (min_diag == 0.0) {
            *rcond = 0.0;
            return 0;
        }
        *rcond = min_diag / anorm;
    }
    if (*rcond > 1.0)
        *rcond = 1.0;
    return 0;
}

/* =========================================================================
 * CTBCON — banded triangular, complex single precision
 * ========================================================================= */
LAPACK_KERNEL int ctbcon_ref(char norm, char uplo, char diag, int n, int kd, const float _Complex *ab, int ldab,
                             float *rcond, float _Complex *work, float *rwork, int *info) {
    (void)work;
    (void)rwork;

    if (info)
        *info = 0;
    if (n < 0) {
        if (info)
            *info = -4;
        return -4;
    }
    if (kd < 0) {
        if (info)
            *info = -5;
        return -5;
    }

    if (n == 0) {
        *rcond = 1.0f;
        return 0;
    }

    int is_upper = (uplo == 'U' || uplo == 'u');

    float anorm = 0.0f;
    if (norm != 'I' && norm != 'i') {
        for (int j = 0; j < n; j++) {
            float colsum = 0.0f;
            int istart = is_upper ? (j - kd > 0 ? j - kd : 0) : j;
            int iend = is_upper ? j : (j + kd < n - 1 ? j + kd : n - 1);
            for (int i = istart; i <= iend; i++) {
                if (i == j && (diag == 'U' || diag == 'u')) {
                    colsum += 1.0f;
                    continue;
                }
                int row = is_upper ? (kd + i - j) : (i - j);
                colsum += cabsf(ab[row * ldab + j]);
            }
            if (colsum > anorm)
                anorm = colsum;
        }
    } else {
        for (int i = 0; i < n; i++) {
            float rowsum = 0.0f;
            int jstart = is_upper ? i : (i - kd > 0 ? i - kd : 0);
            int jend = is_upper ? (i + kd < n - 1 ? i + kd : n - 1) : i;
            for (int j = jstart; j <= jend; j++) {
                if (i == j && (diag == 'U' || diag == 'u')) {
                    rowsum += 1.0f;
                    continue;
                }
                int row = is_upper ? (kd + i - j) : (i - j);
                rowsum += cabsf(ab[row * ldab + j]);
            }
            if (rowsum > anorm)
                anorm = rowsum;
        }
    }

    if (anorm == 0.0f) {
        *rcond = 0.0f;
        return 0;
    }

    if (diag == 'U' || diag == 'u') {
        *rcond = 1.0f / anorm;
    } else {
        float min_diag = FLT_MAX;
        int diag_row = is_upper ? kd : 0;
        for (int j = 0; j < n; j++) {
            float d = cabsf(ab[diag_row * ldab + j]);
            if (d < min_diag)
                min_diag = d;
        }
        if (min_diag == 0.0f) {
            *rcond = 0.0f;
            return 0;
        }
        *rcond = min_diag / anorm;
    }
    if (*rcond > 1.0f)
        *rcond = 1.0f;
    return 0;
}

/* =========================================================================
 * ZTBCON — banded triangular, complex double precision
 * ========================================================================= */
LAPACK_KERNEL int ztbcon_ref(char norm, char uplo, char diag, int n, int kd, const double _Complex *ab, int ldab,
                             double *rcond, double _Complex *work, double *rwork, int *info) {
    (void)work;
    (void)rwork;

    if (info)
        *info = 0;
    if (n < 0) {
        if (info)
            *info = -4;
        return -4;
    }
    if (kd < 0) {
        if (info)
            *info = -5;
        return -5;
    }

    if (n == 0) {
        *rcond = 1.0;
        return 0;
    }

    int is_upper = (uplo == 'U' || uplo == 'u');

    double anorm = 0.0;
    if (norm != 'I' && norm != 'i') {
        for (int j = 0; j < n; j++) {
            double colsum = 0.0;
            int istart = is_upper ? (j - kd > 0 ? j - kd : 0) : j;
            int iend = is_upper ? j : (j + kd < n - 1 ? j + kd : n - 1);
            for (int i = istart; i <= iend; i++) {
                if (i == j && (diag == 'U' || diag == 'u')) {
                    colsum += 1.0;
                    continue;
                }
                int row = is_upper ? (kd + i - j) : (i - j);
                colsum += cabs(ab[row * ldab + j]);
            }
            if (colsum > anorm)
                anorm = colsum;
        }
    } else {
        for (int i = 0; i < n; i++) {
            double rowsum = 0.0;
            int jstart = is_upper ? i : (i - kd > 0 ? i - kd : 0);
            int jend = is_upper ? (i + kd < n - 1 ? i + kd : n - 1) : i;
            for (int j = jstart; j <= jend; j++) {
                if (i == j && (diag == 'U' || diag == 'u')) {
                    rowsum += 1.0;
                    continue;
                }
                int row = is_upper ? (kd + i - j) : (i - j);
                rowsum += cabs(ab[row * ldab + j]);
            }
            if (rowsum > anorm)
                anorm = rowsum;
        }
    }

    if (anorm == 0.0) {
        *rcond = 0.0;
        return 0;
    }

    if (diag == 'U' || diag == 'u') {
        *rcond = 1.0 / anorm;
    } else {
        double min_diag = DBL_MAX;
        int diag_row = is_upper ? kd : 0;
        for (int j = 0; j < n; j++) {
            double d = cabs(ab[diag_row * ldab + j]);
            if (d < min_diag)
                min_diag = d;
        }
        if (min_diag == 0.0) {
            *rcond = 0.0;
            return 0;
        }
        *rcond = min_diag / anorm;
    }
    if (*rcond > 1.0)
        *rcond = 1.0;
    return 0;
}

/* =========================================================================
 * STPCON — packed triangular, single precision
 *
 * Packed storage: ap[n*(n+1)/2].
 *   Upper: ap[j*(j+1)/2 + i] = A[i,j]  for 0<=i<=j<n  (column-major packed)
 *   Lower: ap[j*n - j*(j-1)/2 + i - j] = A[i,j] for j<=i<n
 *   (row-major upper: ap[i*(2n-i-1)/2 + j] = A[i,j] for 0<=i<=j<n)
 *
 * Using column-major packed convention (standard LAPACK):
 *   Upper: element A[i,j] (i<=j)  is at ap[i + j*(j+1)/2]
 *   Lower: element A[i,j] (i>=j)  is at ap[j*(2n-j-1)/2 + i]
 * ========================================================================= */
LAPACK_KERNEL int stpcon_ref(char norm, char uplo, char diag, int n, const float *ap, float *rcond, float *work,
                             int *iwork, int *info) {
    (void)work;
    (void)iwork;

    if (info)
        *info = 0;
    if (n < 0) {
        if (info)
            *info = -4;
        return -4;
    }

    if (n == 0) {
        *rcond = 1.0f;
        return 0;
    }

    int is_upper = (uplo == 'U' || uplo == 'u');

    /* Compute anorm from packed storage */
    float anorm = 0.0f;
    if (norm != 'I' && norm != 'i') {
        /* 1-norm: max column sum */
        for (int j = 0; j < n; j++) {
            float colsum = 0.0f;
            if (is_upper) {
                /* column j: elements [0..j] */
                for (int i = 0; i <= j; i++) {
                    if (i == j && (diag == 'U' || diag == 'u')) {
                        colsum += 1.0f;
                        continue;
                    }
                    colsum += fabsf(ap[i + j * (j + 1) / 2]);
                }
            } else {
                /* lower: column j: elements [j..n-1] */
                int base = j * (2 * n - j - 1) / 2;
                for (int i = j; i < n; i++) {
                    if (i == j && (diag == 'U' || diag == 'u')) {
                        colsum += 1.0f;
                        continue;
                    }
                    colsum += fabsf(ap[base + i - j]);
                }
            }
            if (colsum > anorm)
                anorm = colsum;
        }
    } else {
        /* inf-norm: max row sum */
        for (int i = 0; i < n; i++) {
            float rowsum = 0.0f;
            if (is_upper) {
                /* row i: elements [i..n-1] */
                for (int j = i; j < n; j++) {
                    if (i == j && (diag == 'U' || diag == 'u')) {
                        rowsum += 1.0f;
                        continue;
                    }
                    rowsum += fabsf(ap[i + j * (j + 1) / 2]);
                }
            } else {
                /* lower: row i: elements [0..i] */
                for (int j = 0; j <= i; j++) {
                    if (i == j && (diag == 'U' || diag == 'u')) {
                        rowsum += 1.0f;
                        continue;
                    }
                    int base = j * (2 * n - j - 1) / 2;
                    rowsum += fabsf(ap[base + i - j]);
                }
            }
            if (rowsum > anorm)
                anorm = rowsum;
        }
    }

    if (anorm == 0.0f) {
        *rcond = 0.0f;
        return 0;
    }

    if (diag == 'U' || diag == 'u') {
        *rcond = 1.0f / anorm;
    } else {
        float min_diag = FLT_MAX;
        for (int k = 0; k < n; k++) {
            float d;
            if (is_upper)
                d = fabsf(ap[k + k * (k + 1) / 2]);
            else
                d = fabsf(ap[k * (2 * n - k - 1) / 2]);
            if (d < min_diag)
                min_diag = d;
        }
        if (min_diag == 0.0f) {
            *rcond = 0.0f;
            return 0;
        }
        *rcond = min_diag / anorm;
    }
    if (*rcond > 1.0f)
        *rcond = 1.0f;
    return 0;
}

/* =========================================================================
 * DTPCON — packed triangular, double precision
 * ========================================================================= */
LAPACK_KERNEL int dtpcon_ref(char norm, char uplo, char diag, int n, const double *ap, double *rcond, double *work,
                             int *iwork, int *info) {
    (void)work;
    (void)iwork;

    if (info)
        *info = 0;
    if (n < 0) {
        if (info)
            *info = -4;
        return -4;
    }

    if (n == 0) {
        *rcond = 1.0;
        return 0;
    }

    int is_upper = (uplo == 'U' || uplo == 'u');

    double anorm = 0.0;
    if (norm != 'I' && norm != 'i') {
        for (int j = 0; j < n; j++) {
            double colsum = 0.0;
            if (is_upper) {
                for (int i = 0; i <= j; i++) {
                    if (i == j && (diag == 'U' || diag == 'u')) {
                        colsum += 1.0;
                        continue;
                    }
                    colsum += fabs(ap[i + j * (j + 1) / 2]);
                }
            } else {
                int base = j * (2 * n - j - 1) / 2;
                for (int i = j; i < n; i++) {
                    if (i == j && (diag == 'U' || diag == 'u')) {
                        colsum += 1.0;
                        continue;
                    }
                    colsum += fabs(ap[base + i - j]);
                }
            }
            if (colsum > anorm)
                anorm = colsum;
        }
    } else {
        for (int i = 0; i < n; i++) {
            double rowsum = 0.0;
            if (is_upper) {
                for (int j = i; j < n; j++) {
                    if (i == j && (diag == 'U' || diag == 'u')) {
                        rowsum += 1.0;
                        continue;
                    }
                    rowsum += fabs(ap[i + j * (j + 1) / 2]);
                }
            } else {
                for (int j = 0; j <= i; j++) {
                    if (i == j && (diag == 'U' || diag == 'u')) {
                        rowsum += 1.0;
                        continue;
                    }
                    int base = j * (2 * n - j - 1) / 2;
                    rowsum += fabs(ap[base + i - j]);
                }
            }
            if (rowsum > anorm)
                anorm = rowsum;
        }
    }

    if (anorm == 0.0) {
        *rcond = 0.0;
        return 0;
    }

    if (diag == 'U' || diag == 'u') {
        *rcond = 1.0 / anorm;
    } else {
        double min_diag = DBL_MAX;
        for (int k = 0; k < n; k++) {
            double d = is_upper ? fabs(ap[k + k * (k + 1) / 2]) : fabs(ap[k * (2 * n - k - 1) / 2]);
            if (d < min_diag)
                min_diag = d;
        }
        if (min_diag == 0.0) {
            *rcond = 0.0;
            return 0;
        }
        *rcond = min_diag / anorm;
    }
    if (*rcond > 1.0)
        *rcond = 1.0;
    return 0;
}

/* =========================================================================
 * CTPCON — packed triangular, complex single precision
 * ========================================================================= */
LAPACK_KERNEL int ctpcon_ref(char norm, char uplo, char diag, int n, const float _Complex *ap, float *rcond,
                             float _Complex *work, float *rwork, int *info) {
    (void)work;
    (void)rwork;

    if (info)
        *info = 0;
    if (n < 0) {
        if (info)
            *info = -4;
        return -4;
    }

    if (n == 0) {
        *rcond = 1.0f;
        return 0;
    }

    int is_upper = (uplo == 'U' || uplo == 'u');

    float anorm = 0.0f;
    if (norm != 'I' && norm != 'i') {
        for (int j = 0; j < n; j++) {
            float colsum = 0.0f;
            if (is_upper) {
                for (int i = 0; i <= j; i++) {
                    if (i == j && (diag == 'U' || diag == 'u')) {
                        colsum += 1.0f;
                        continue;
                    }
                    colsum += cabsf(ap[i + j * (j + 1) / 2]);
                }
            } else {
                int base = j * (2 * n - j - 1) / 2;
                for (int i = j; i < n; i++) {
                    if (i == j && (diag == 'U' || diag == 'u')) {
                        colsum += 1.0f;
                        continue;
                    }
                    colsum += cabsf(ap[base + i - j]);
                }
            }
            if (colsum > anorm)
                anorm = colsum;
        }
    } else {
        for (int i = 0; i < n; i++) {
            float rowsum = 0.0f;
            if (is_upper) {
                for (int j = i; j < n; j++) {
                    if (i == j && (diag == 'U' || diag == 'u')) {
                        rowsum += 1.0f;
                        continue;
                    }
                    rowsum += cabsf(ap[i + j * (j + 1) / 2]);
                }
            } else {
                for (int j = 0; j <= i; j++) {
                    if (i == j && (diag == 'U' || diag == 'u')) {
                        rowsum += 1.0f;
                        continue;
                    }
                    int base = j * (2 * n - j - 1) / 2;
                    rowsum += cabsf(ap[base + i - j]);
                }
            }
            if (rowsum > anorm)
                anorm = rowsum;
        }
    }

    if (anorm == 0.0f) {
        *rcond = 0.0f;
        return 0;
    }

    if (diag == 'U' || diag == 'u') {
        *rcond = 1.0f / anorm;
    } else {
        float min_diag = FLT_MAX;
        for (int k = 0; k < n; k++) {
            float d = is_upper ? cabsf(ap[k + k * (k + 1) / 2]) : cabsf(ap[k * (2 * n - k - 1) / 2]);
            if (d < min_diag)
                min_diag = d;
        }
        if (min_diag == 0.0f) {
            *rcond = 0.0f;
            return 0;
        }
        *rcond = min_diag / anorm;
    }
    if (*rcond > 1.0f)
        *rcond = 1.0f;
    return 0;
}

/* =========================================================================
 * ZTPCON — packed triangular, complex double precision
 * ========================================================================= */
LAPACK_KERNEL int ztpcon_ref(char norm, char uplo, char diag, int n, const double _Complex *ap, double *rcond,
                             double _Complex *work, double *rwork, int *info) {
    (void)work;
    (void)rwork;

    if (info)
        *info = 0;
    if (n < 0) {
        if (info)
            *info = -4;
        return -4;
    }

    if (n == 0) {
        *rcond = 1.0;
        return 0;
    }

    int is_upper = (uplo == 'U' || uplo == 'u');

    double anorm = 0.0;
    if (norm != 'I' && norm != 'i') {
        for (int j = 0; j < n; j++) {
            double colsum = 0.0;
            if (is_upper) {
                for (int i = 0; i <= j; i++) {
                    if (i == j && (diag == 'U' || diag == 'u')) {
                        colsum += 1.0;
                        continue;
                    }
                    colsum += cabs(ap[i + j * (j + 1) / 2]);
                }
            } else {
                int base = j * (2 * n - j - 1) / 2;
                for (int i = j; i < n; i++) {
                    if (i == j && (diag == 'U' || diag == 'u')) {
                        colsum += 1.0;
                        continue;
                    }
                    colsum += cabs(ap[base + i - j]);
                }
            }
            if (colsum > anorm)
                anorm = colsum;
        }
    } else {
        for (int i = 0; i < n; i++) {
            double rowsum = 0.0;
            if (is_upper) {
                for (int j = i; j < n; j++) {
                    if (i == j && (diag == 'U' || diag == 'u')) {
                        rowsum += 1.0;
                        continue;
                    }
                    rowsum += cabs(ap[i + j * (j + 1) / 2]);
                }
            } else {
                for (int j = 0; j <= i; j++) {
                    if (i == j && (diag == 'U' || diag == 'u')) {
                        rowsum += 1.0;
                        continue;
                    }
                    int base = j * (2 * n - j - 1) / 2;
                    rowsum += cabs(ap[base + i - j]);
                }
            }
            if (rowsum > anorm)
                anorm = rowsum;
        }
    }

    if (anorm == 0.0) {
        *rcond = 0.0;
        return 0;
    }

    if (diag == 'U' || diag == 'u') {
        *rcond = 1.0 / anorm;
    } else {
        double min_diag = DBL_MAX;
        for (int k = 0; k < n; k++) {
            double d = is_upper ? cabs(ap[k + k * (k + 1) / 2]) : cabs(ap[k * (2 * n - k - 1) / 2]);
            if (d < min_diag)
                min_diag = d;
        }
        if (min_diag == 0.0) {
            *rcond = 0.0;
            return 0;
        }
        *rcond = min_diag / anorm;
    }
    if (*rcond > 1.0)
        *rcond = 1.0;
    return 0;
}
