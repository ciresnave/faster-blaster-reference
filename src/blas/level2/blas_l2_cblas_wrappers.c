/**
 * @file blas_l2_cblas_wrappers.c
 * @brief Standard CBLAS wrappers for BLAS Level 2 operations
 *
 * Follows the standard CBLAS convention:
 * - First parameter is int Order (101=RowMajor, 102=ColMajor)
 * - Transpose/uplo/diag/side are int enums (not char)
 * - RowMajor inputs are converted to ColMajor calls to the _ref functions
 *
 * CBLAS enum values:
 *   CblasRowMajor=101, CblasColMajor=102
 *   CblasNoTrans=111,  CblasTrans=112,    CblasConjTrans=113
 *   CblasUpper=121,    CblasLower=122
 *   CblasNonUnit=131,  CblasUnit=132
 *   CblasLeft=141,     CblasRight=142
 */

#include <blas_reference.h>
#include <blas_complex.h>

static void cgemv_row_major_conj_trans(int m, int n, float_complex alpha, const float_complex *a, int lda,
                                       const float_complex *x, int incx, float_complex beta, float_complex *y,
                                       int incy) {
    if (m == 0 || n == 0) {
        return;
    }

    int x_index = (incx > 0) ? 0 : (1 - m) * incx;
    int y_index = (incy > 0) ? 0 : (1 - n) * incy;

    for (int col = 0; col < n; ++col) {
        y[y_index] *= beta;
        y_index += incy;
    }

    if (crealf(alpha) == 0.0F && cimagf(alpha) == 0.0F) {
        return;
    }

    y_index = (incy > 0) ? 0 : (1 - n) * incy;
    for (int col = 0; col < n; ++col) {
        float_complex sum = (float_complex)0.0f;
        int current_x_index = x_index;

        for (int row = 0; row < m; ++row) {
            sum += conjf(a[row * lda + col]) * x[current_x_index];
            current_x_index += incx;
        }

        y[y_index] += alpha * sum;
        y_index += incy;
    }
}

static void zgemv_row_major_conj_trans(int m, int n, double_complex alpha, const double_complex *a, int lda,
                                       const double_complex *x, int incx, double_complex beta, double_complex *y,
                                       int incy) {
    if (m == 0 || n == 0) {
        return;
    }

    int x_index = (incx > 0) ? 0 : (1 - m) * incx;
    int y_index = (incy > 0) ? 0 : (1 - n) * incy;

    for (int col = 0; col < n; ++col) {
        y[y_index] *= beta;
        y_index += incy;
    }

    if (creal(alpha) == 0.0 && cimag(alpha) == 0.0) {
        return;
    }

    y_index = (incy > 0) ? 0 : (1 - n) * incy;
    for (int col = 0; col < n; ++col) {
        double_complex sum = (double_complex)0.0;
        int current_x_index = x_index;

        for (int row = 0; row < m; ++row) {
            sum += conj(a[row * lda + col]) * x[current_x_index];
            current_x_index += incx;
        }

        y[y_index] += alpha * sum;
        y_index += incy;
    }
}

static void cgerc_row_major(int m, int n, float_complex alpha, const float_complex *x, int incx, const float_complex *y,
                            int incy, float_complex *a, int lda) {
    if (m == 0 || n == 0) {
        return;
    }

    if (crealf(alpha) == 0.0f && cimagf(alpha) == 0.0f) {
        return;
    }

    int x_index = (incx > 0) ? 0 : (1 - m) * incx;
    for (int row = 0; row < m; ++row) {
        int y_index = (incy > 0) ? 0 : (1 - n) * incy;
        float_complex scaled_x = alpha * x[x_index];

        for (int col = 0; col < n; ++col) {
            a[(row * lda) + col] += scaled_x * conjf(y[y_index]);
            y_index += incy;
        }

        x_index += incx;
    }
}

static void zgerc_row_major(int m, int n, double_complex alpha, const double_complex *x, int incx,
                            const double_complex *y, int incy, double_complex *a, int lda) {
    if (m == 0 || n == 0) {
        return;
    }

    if (creal(alpha) == 0.0 && cimag(alpha) == 0.0) {
        return;
    }

    int x_index = (incx > 0) ? 0 : (1 - m) * incx;
    for (int row = 0; row < m; ++row) {
        int y_index = (incy > 0) ? 0 : (1 - n) * incy;
        double_complex scaled_x = alpha * x[x_index];

        for (int col = 0; col < n; ++col) {
            a[(row * lda) + col] += scaled_x * conj(y[y_index]);
            y_index += incy;
        }

        x_index += incx;
    }
}

/* -------------------------------------------------------------------------
   Layout conversion helpers
   ------------------------------------------------------------------------- */

/* Convert CBLAS int trans enum -> char for _ref functions */
static inline char cv_trans(int t) {
    if (t == 112)
        return 'T';
    if (t == 113)
        return 'C';
    return 'N'; /* 111 = NoTrans */
}

static inline char cv_uplo(int u) {
    return (u == 121) ? 'U' : 'L';
}
static inline char cv_diag(int d) {
    return (d == 131) ? 'N' : 'U';
}
static inline char cv_side(int s) {
    return (s == 141) ? 'L' : 'R';
}

/* Flip helpers for RowMajor → ColMajor conversion */
static inline char fl_trans(char t) {
    if (t == 'N' || t == 'n')
        return 'T';
    if (t == 'T' || t == 't')
        return 'N';
    return t; /* 'C': leave as-is (approximation) */
}
static inline char fl_uplo(char u) {
    return (u == 'U' || u == 'u') ? 'L' : 'U';
}
static inline char fl_side(char s) {
    return (s == 'L' || s == 'l') ? 'R' : 'L';
}

#define ROW_MAJOR 101

/* ============================================================================
   GEMV: General Matrix-Vector Multiply (S/D precisions)
   RowMajor: flip trans, swap m<->n
   ============================================================================ */

FBR_EXPORT void cblas_sgemv(int Order, int Trans, int M, int N, float alpha, const float *A, int lda, const float *x,
                            int incX, float beta, float *y, int incY) {
    char t = cv_trans(Trans);
    if (Order == ROW_MAJOR)
        sgemv_ref(fl_trans(t), N, M, alpha, A, lda, x, incX, beta, y, incY);
    else
        sgemv_ref(t, M, N, alpha, A, lda, x, incX, beta, y, incY);
}

FBR_EXPORT void cblas_dgemv(int Order, int Trans, int M, int N, double alpha, const double *A, int lda, const double *x,
                            int incX, double beta, double *y, int incY) {
    char t = cv_trans(Trans);
    if (Order == ROW_MAJOR)
        dgemv_ref(fl_trans(t), N, M, alpha, A, lda, x, incX, beta, y, incY);
    else
        dgemv_ref(t, M, N, alpha, A, lda, x, incX, beta, y, incY);
}

/* ============================================================================
   GBMV: General Banded Matrix-Vector Multiply (S/D precisions)
   RowMajor: flip trans, swap m<->n (keep kl/ku as-is)
   ============================================================================ */

FBR_EXPORT void cblas_sgbmv(int Order, int Trans, int M, int N, int KL, int KU, float alpha, const float *A, int lda,
                            const float *x, int incX, float beta, float *y, int incY) {
    char t = cv_trans(Trans);
    if (Order == ROW_MAJOR)
        sgbmv_ref(fl_trans(t), N, M, KU, KL, alpha, A, lda, x, incX, beta, y, incY);
    else
        sgbmv_ref(t, M, N, KL, KU, alpha, A, lda, x, incX, beta, y, incY);
}

FBR_EXPORT void cblas_dgbmv(int Order, int Trans, int M, int N, int KL, int KU, double alpha, const double *A, int lda,
                            const double *x, int incX, double beta, double *y, int incY) {
    char t = cv_trans(Trans);
    if (Order == ROW_MAJOR)
        dgbmv_ref(fl_trans(t), N, M, KU, KL, alpha, A, lda, x, incX, beta, y, incY);
    else
        dgbmv_ref(t, M, N, KL, KU, alpha, A, lda, x, incX, beta, y, incY);
}

/* ============================================================================
   SYMV: Symmetric Matrix-Vector Multiply (S/D precisions)
   RowMajor: flip uplo (matrix is symmetric so no index change needed)
   ============================================================================ */

FBR_EXPORT void cblas_ssymv(int Order, int Uplo, int N, float alpha, const float *A, int lda, const float *x, int incX,
                            float beta, float *y, int incY) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    ssymv_ref(u, N, alpha, A, lda, x, incX, beta, y, incY);
}

FBR_EXPORT void cblas_dsymv(int Order, int Uplo, int N, double alpha, const double *A, int lda, const double *x,
                            int incX, double beta, double *y, int incY) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    dsymv_ref(u, N, alpha, A, lda, x, incX, beta, y, incY);
}

/* ============================================================================
   GER: General Rank-1 Update (S/D precisions)
   RowMajor: swap x<->y, swap m<->n
   ============================================================================ */

FBR_EXPORT void cblas_sger(int Order, int M, int N, float alpha, const float *x, int incX, const float *y, int incY,
                           float *A, int lda) {
    if (Order == ROW_MAJOR)
        sger_ref(N, M, alpha, y, incY, x, incX, A, lda);
    else
        sger_ref(M, N, alpha, x, incX, y, incY, A, lda);
}

FBR_EXPORT void cblas_dger(int Order, int M, int N, double alpha, const double *x, int incX, const double *y, int incY,
                           double *A, int lda) {
    if (Order == ROW_MAJOR)
        dger_ref(N, M, alpha, y, incY, x, incX, A, lda);
    else
        dger_ref(M, N, alpha, x, incX, y, incY, A, lda);
}

/* ============================================================================
   SYR: Symmetric Rank-1 Update (S/D precisions)
   RowMajor: flip uplo
   ============================================================================ */

FBR_EXPORT void cblas_ssyr(int Order, int Uplo, int N, float alpha, const float *x, int incX, float *A, int lda) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    ssyr_ref(u, N, alpha, x, incX, A, lda);
}

FBR_EXPORT void cblas_dsyr(int Order, int Uplo, int N, double alpha, const double *x, int incX, double *A, int lda) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    dsyr_ref(u, N, alpha, x, incX, A, lda);
}

/* ============================================================================
   TRMV: Triangular Matrix-Vector Multiply (S/D precisions)
   RowMajor: flip uplo, flip trans
   ============================================================================ */

FBR_EXPORT void cblas_strmv(int Order, int Uplo, int TransA, int Diag, int N, const float *A, int lda, float *x,
                            int incX) {
    char u = cv_uplo(Uplo), t = cv_trans(TransA), d = cv_diag(Diag);
    if (Order == ROW_MAJOR) {
        u = fl_uplo(u);
        t = fl_trans(t);
    }
    strmv_ref(u, t, d, N, A, lda, x, incX);
}

FBR_EXPORT void cblas_dtrmv(int Order, int Uplo, int TransA, int Diag, int N, const double *A, int lda, double *x,
                            int incX) {
    char u = cv_uplo(Uplo), t = cv_trans(TransA), d = cv_diag(Diag);
    if (Order == ROW_MAJOR) {
        u = fl_uplo(u);
        t = fl_trans(t);
    }
    dtrmv_ref(u, t, d, N, A, lda, x, incX);
}

/* ============================================================================
   TRSV: Triangular Solve (S/D precisions)
   RowMajor: flip uplo, flip trans
   ============================================================================ */

FBR_EXPORT void cblas_strsv(int Order, int Uplo, int TransA, int Diag, int N, const float *A, int lda, float *x,
                            int incX) {
    char u = cv_uplo(Uplo), t = cv_trans(TransA), d = cv_diag(Diag);
    if (Order == ROW_MAJOR) {
        u = fl_uplo(u);
        t = fl_trans(t);
    }
    strsv_ref(u, t, d, N, A, lda, x, incX);
}

FBR_EXPORT void cblas_dtrsv(int Order, int Uplo, int TransA, int Diag, int N, const double *A, int lda, double *x,
                            int incX) {
    char u = cv_uplo(Uplo), t = cv_trans(TransA), d = cv_diag(Diag);
    if (Order == ROW_MAJOR) {
        u = fl_uplo(u);
        t = fl_trans(t);
    }
    dtrsv_ref(u, t, d, N, A, lda, x, incX);
}

/* ============================================================================
   GEMV: General Matrix-Vector Multiply (C/Z precisions)
   RowMajor: flip trans, swap m<->n
   ============================================================================ */

FBR_EXPORT void cblas_cgemv(int Order, int Trans, int M, int N, float_complex alpha, const float_complex *A, int lda,
                            const float_complex *x, int incX, float_complex beta, float_complex *y, int incY) {
    char t = cv_trans(Trans);
    if (Order == ROW_MAJOR && t == 'C')
        cgemv_row_major_conj_trans(M, N, alpha, A, lda, x, incX, beta, y, incY);
    else if (Order == ROW_MAJOR)
        cgemv_ref(fl_trans(t), N, M, alpha, A, lda, x, incX, beta, y, incY);
    else
        cgemv_ref(t, M, N, alpha, A, lda, x, incX, beta, y, incY);
}

FBR_EXPORT void cblas_zgemv(int Order, int Trans, int M, int N, double_complex alpha, const double_complex *A, int lda,
                            const double_complex *x, int incX, double_complex beta, double_complex *y, int incY) {
    char t = cv_trans(Trans);
    if (Order == ROW_MAJOR && t == 'C')
        zgemv_row_major_conj_trans(M, N, alpha, A, lda, x, incX, beta, y, incY);
    else if (Order == ROW_MAJOR)
        zgemv_ref(fl_trans(t), N, M, alpha, A, lda, x, incX, beta, y, incY);
    else
        zgemv_ref(t, M, N, alpha, A, lda, x, incX, beta, y, incY);
}

/* ============================================================================
   GBMV: General Banded Matrix-Vector Multiply (C/Z precisions)
   RowMajor: flip trans, swap m<->n, swap kl<->ku
   ============================================================================ */

FBR_EXPORT void cblas_cgbmv(int Order, int Trans, int M, int N, int KL, int KU, float_complex alpha,
                            const float_complex *A, int lda, const float_complex *x, int incX, float_complex beta,
                            float_complex *y, int incY) {
    char t = cv_trans(Trans);
    if (Order == ROW_MAJOR)
        cgbmv_ref(fl_trans(t), N, M, KU, KL, alpha, A, lda, x, incX, beta, y, incY);
    else
        cgbmv_ref(t, M, N, KL, KU, alpha, A, lda, x, incX, beta, y, incY);
}

FBR_EXPORT void cblas_zgbmv(int Order, int Trans, int M, int N, int KL, int KU, double_complex alpha,
                            const double_complex *A, int lda, const double_complex *x, int incX, double_complex beta,
                            double_complex *y, int incY) {
    char t = cv_trans(Trans);
    if (Order == ROW_MAJOR)
        zgbmv_ref(fl_trans(t), N, M, KU, KL, alpha, A, lda, x, incX, beta, y, incY);
    else
        zgbmv_ref(t, M, N, KL, KU, alpha, A, lda, x, incX, beta, y, incY);
}

/* ============================================================================
   HEMV: Hermitian Matrix-Vector Multiply (C/Z precisions)
   RowMajor: flip uplo
   ============================================================================ */

FBR_EXPORT void cblas_chemv(int Order, int Uplo, int N, float_complex alpha, const float_complex *A, int lda,
                            const float_complex *x, int incX, float_complex beta, float_complex *y, int incY) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    chemv_ref(u, N, alpha, A, lda, x, incX, beta, y, incY);
}

FBR_EXPORT void cblas_zhemv(int Order, int Uplo, int N, double_complex alpha, const double_complex *A, int lda,
                            const double_complex *x, int incX, double_complex beta, double_complex *y, int incY) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    zhemv_ref(u, N, alpha, A, lda, x, incX, beta, y, incY);
}

/* ============================================================================
   GERU/GERC: General Complex Rank-1 Update (C/Z precisions)
   RowMajor: swap x<->y, swap m<->n (GERC: conjugation stays on x)
   ============================================================================ */

FBR_EXPORT void cblas_cgeru(int Order, int M, int N, float_complex alpha, const float_complex *x, int incX,
                            const float_complex *y, int incY, float_complex *A, int lda) {
    if (Order == ROW_MAJOR)
        cgeru_ref(N, M, alpha, y, incY, x, incX, A, lda);
    else
        cgeru_ref(M, N, alpha, x, incX, y, incY, A, lda);
}

FBR_EXPORT void cblas_cgerc(int Order, int M, int N, float_complex alpha, const float_complex *x, int incX,
                            const float_complex *y, int incY, float_complex *A, int lda) {
    if (Order == ROW_MAJOR)
        cgerc_row_major(M, N, alpha, x, incX, y, incY, A, lda);
    else
        cgerc_ref(M, N, alpha, x, incX, y, incY, A, lda);
}

FBR_EXPORT void cblas_zgeru(int Order, int M, int N, double_complex alpha, const double_complex *x, int incX,
                            const double_complex *y, int incY, double_complex *A, int lda) {
    if (Order == ROW_MAJOR)
        zgeru_ref(N, M, alpha, y, incY, x, incX, A, lda);
    else
        zgeru_ref(M, N, alpha, x, incX, y, incY, A, lda);
}

FBR_EXPORT void cblas_zgerc(int Order, int M, int N, double_complex alpha, const double_complex *x, int incX,
                            const double_complex *y, int incY, double_complex *A, int lda) {
    if (Order == ROW_MAJOR)
        zgerc_row_major(M, N, alpha, x, incX, y, incY, A, lda);
    else
        zgerc_ref(M, N, alpha, x, incX, y, incY, A, lda);
}

/* ============================================================================
   HER: Hermitian Rank-1 Update (C/Z precisions; real alpha)
   RowMajor: flip uplo
   ============================================================================ */

FBR_EXPORT void cblas_cher(int Order, int Uplo, int N, float alpha, const float_complex *x, int incX, float_complex *A,
                           int lda) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    cher_ref(u, N, alpha, x, incX, A, lda);
}

FBR_EXPORT void cblas_zher(int Order, int Uplo, int N, double alpha, const double_complex *x, int incX,
                           double_complex *A, int lda) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    zher_ref(u, N, alpha, x, incX, A, lda);
}

/* ============================================================================
   TRMV: Triangular Matrix-Vector Multiply (C/Z precisions)
   RowMajor: flip uplo, flip trans
   ============================================================================ */

FBR_EXPORT void cblas_ctrmv(int Order, int Uplo, int TransA, int Diag, int N, const float_complex *A, int lda,
                            float_complex *x, int incX) {
    char u = cv_uplo(Uplo), t = cv_trans(TransA), d = cv_diag(Diag);
    if (Order == ROW_MAJOR) {
        u = fl_uplo(u);
        t = fl_trans(t);
    }
    ctrmv_ref(u, t, d, N, A, lda, x, incX);
}

FBR_EXPORT void cblas_ztrmv(int Order, int Uplo, int TransA, int Diag, int N, const double_complex *A, int lda,
                            double_complex *x, int incX) {
    char u = cv_uplo(Uplo), t = cv_trans(TransA), d = cv_diag(Diag);
    if (Order == ROW_MAJOR) {
        u = fl_uplo(u);
        t = fl_trans(t);
    }
    ztrmv_ref(u, t, d, N, A, lda, x, incX);
}

/* ============================================================================
   TRSV: Triangular System Solve (C/Z precisions)
   RowMajor: flip uplo, flip trans
   ============================================================================ */

FBR_EXPORT void cblas_ctrsv(int Order, int Uplo, int TransA, int Diag, int N, const float_complex *A, int lda,
                            float_complex *x, int incX) {
    char u = cv_uplo(Uplo), t = cv_trans(TransA), d = cv_diag(Diag);
    if (Order == ROW_MAJOR) {
        u = fl_uplo(u);
        t = fl_trans(t);
    }
    ctrsv_ref(u, t, d, N, A, lda, x, incX);
}

FBR_EXPORT void cblas_ztrsv(int Order, int Uplo, int TransA, int Diag, int N, const double_complex *A, int lda,
                            double_complex *x, int incX) {
    char u = cv_uplo(Uplo), t = cv_trans(TransA), d = cv_diag(Diag);
    if (Order == ROW_MAJOR) {
        u = fl_uplo(u);
        t = fl_trans(t);
    }
    ztrsv_ref(u, t, d, N, A, lda, x, incX);
}

/* ============================================================================
   SYR2: Symmetric Rank-2 Update (S/D precisions)
   RowMajor: flip uplo
   ============================================================================ */

FBR_EXPORT void cblas_ssyr2(int Order, int Uplo, int N, float alpha, const float *x, int incX, const float *y, int incY,
                            float *A, int lda) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    ssyr2_ref(u, N, alpha, x, incX, y, incY, A, lda);
}

FBR_EXPORT void cblas_dsyr2(int Order, int Uplo, int N, double alpha, const double *x, int incX, const double *y,
                            int incY, double *A, int lda) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    dsyr2_ref(u, N, alpha, x, incX, y, incY, A, lda);
}

/* ============================================================================
   HER2: Hermitian Rank-2 Update (C/Z precisions)
   RowMajor: flip uplo
   ============================================================================ */

FBR_EXPORT void cblas_cher2(int Order, int Uplo, int N, float_complex alpha, const float_complex *x, int incX,
                            const float_complex *y, int incY, float_complex *A, int lda) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    cher2_ref(u, N, alpha, x, incX, y, incY, A, lda);
}

FBR_EXPORT void cblas_zher2(int Order, int Uplo, int N, double_complex alpha, const double_complex *x, int incX,
                            const double_complex *y, int incY, double_complex *A, int lda) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    zher2_ref(u, N, alpha, x, incX, y, incY, A, lda);
}

/* ============================================================================
   SPMV: Symmetric Packed Matrix-Vector Multiply (S/D precisions)
   RowMajor: flip uplo (packed storage also changes layout)
   ============================================================================ */

FBR_EXPORT void cblas_sspmv(int Order, int Uplo, int N, float alpha, const float *AP, const float *x, int incX,
                            float beta, float *y, int incY) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    sspmv_ref(u, N, alpha, AP, x, incX, beta, y, incY);
}

FBR_EXPORT void cblas_dspmv(int Order, int Uplo, int N, double alpha, const double *AP, const double *x, int incX,
                            double beta, double *y, int incY) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    dspmv_ref(u, N, alpha, AP, x, incX, beta, y, incY);
}

/* ============================================================================
   HPMV: Hermitian Packed Matrix-Vector Multiply (C/Z precisions)
   RowMajor: flip uplo
   ============================================================================ */

FBR_EXPORT void cblas_chpmv(int Order, int Uplo, int N, float_complex alpha, const float_complex *AP,
                            const float_complex *x, int incX, float_complex beta, float_complex *y, int incY) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    chpmv_ref(u, N, alpha, AP, x, incX, beta, y, incY);
}

FBR_EXPORT void cblas_zhpmv(int Order, int Uplo, int N, double_complex alpha, const double_complex *AP,
                            const double_complex *x, int incX, double_complex beta, double_complex *y, int incY) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    zhpmv_ref(u, N, alpha, AP, x, incX, beta, y, incY);
}

/* ============================================================================
   SPR: Symmetric Packed Rank-1 Update (S/D precisions)
   RowMajor: flip uplo
   ============================================================================ */

FBR_EXPORT void cblas_sspr(int Order, int Uplo, int N, float alpha, const float *x, int incX, float *AP) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    sspr_ref(u, N, alpha, x, incX, AP);
}

FBR_EXPORT void cblas_dspr(int Order, int Uplo, int N, double alpha, const double *x, int incX, double *AP) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    dspr_ref(u, N, alpha, x, incX, AP);
}

/* ============================================================================
   HPR: Hermitian Packed Rank-1 Update (C/Z precisions; real alpha)
   RowMajor: flip uplo
   ============================================================================ */

FBR_EXPORT void cblas_chpr(int Order, int Uplo, int N, float alpha, const float_complex *x, int incX,
                           float_complex *AP) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    chpr_ref(u, N, alpha, x, incX, AP);
}

FBR_EXPORT void cblas_zhpr(int Order, int Uplo, int N, double alpha, const double_complex *x, int incX,
                           double_complex *AP) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    zhpr_ref(u, N, alpha, x, incX, AP);
}

/* ============================================================================
   SPR2: Symmetric Packed Rank-2 Update (S/D precisions)
   RowMajor: flip uplo
   ============================================================================ */

FBR_EXPORT void cblas_sspr2(int Order, int Uplo, int N, float alpha, const float *x, int incX, const float *y, int incY,
                            float *AP) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    sspr2_ref(u, N, alpha, x, incX, y, incY, AP);
}

FBR_EXPORT void cblas_dspr2(int Order, int Uplo, int N, double alpha, const double *x, int incX, const double *y,
                            int incY, double *AP) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    dspr2_ref(u, N, alpha, x, incX, y, incY, AP);
}

/* ============================================================================
   HPR2: Hermitian Packed Rank-2 Update (C/Z precisions)
   RowMajor: flip uplo
   ============================================================================ */

FBR_EXPORT void cblas_chpr2(int Order, int Uplo, int N, float_complex alpha, const float_complex *x, int incX,
                            const float_complex *y, int incY, float_complex *AP) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    chpr2_ref(u, N, alpha, x, incX, y, incY, AP);
}

FBR_EXPORT void cblas_zhpr2(int Order, int Uplo, int N, double_complex alpha, const double_complex *x, int incX,
                            const double_complex *y, int incY, double_complex *AP) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    zhpr2_ref(u, N, alpha, x, incX, y, incY, AP);
}

/* ============================================================================
   SBMV: Symmetric Banded Matrix-Vector Multiply (S/D precisions)
   RowMajor: flip uplo
   ============================================================================ */

FBR_EXPORT void cblas_ssbmv(int Order, int Uplo, int N, int K, float alpha, const float *A, int lda, const float *x,
                            int incX, float beta, float *y, int incY) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    ssbmv_ref(u, N, K, alpha, A, lda, x, incX, beta, y, incY);
}

FBR_EXPORT void cblas_dsbmv(int Order, int Uplo, int N, int K, double alpha, const double *A, int lda, const double *x,
                            int incX, double beta, double *y, int incY) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    dsbmv_ref(u, N, K, alpha, A, lda, x, incX, beta, y, incY);
}

/* ============================================================================
   CSBMV/ZSBMV: Complex Symmetric Banded (C/Z precisions)
   RowMajor: flip uplo
   ============================================================================ */

FBR_EXPORT void cblas_csbmv(int Order, int Uplo, int N, int K, float_complex alpha, const float_complex *A, int lda,
                            const float_complex *x, int incX, float_complex beta, float_complex *y, int incY) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    csbmv_ref(u, N, K, alpha, A, lda, x, incX, beta, y, incY);
}

FBR_EXPORT void cblas_zsbmv(int Order, int Uplo, int N, int K, double_complex alpha, const double_complex *A, int lda,
                            const double_complex *x, int incX, double_complex beta, double_complex *y, int incY) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    zsbmv_ref(u, N, K, alpha, A, lda, x, incX, beta, y, incY);
}

/* ============================================================================
   HBMV: Hermitian Banded Matrix-Vector Multiply (C/Z precisions)
   RowMajor: flip uplo
   ============================================================================ */

FBR_EXPORT void cblas_chbmv(int Order, int Uplo, int N, int K, float_complex alpha, const float_complex *A, int lda,
                            const float_complex *x, int incX, float_complex beta, float_complex *y, int incY) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    chbmv_ref(u, N, K, alpha, A, lda, x, incX, beta, y, incY);
}

FBR_EXPORT void cblas_zhbmv(int Order, int Uplo, int N, int K, double_complex alpha, const double_complex *A, int lda,
                            const double_complex *x, int incX, double_complex beta, double_complex *y, int incY) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    zhbmv_ref(u, N, K, alpha, A, lda, x, incX, beta, y, incY);
}

/* ============================================================================
   TBMV: Triangular Banded Matrix-Vector Multiply (S/D/C/Z precisions)
   RowMajor: flip uplo, flip trans
   ============================================================================ */

FBR_EXPORT void cblas_stbmv(int Order, int Uplo, int TransA, int Diag, int N, int K, const float *A, int lda, float *x,
                            int incX) {
    char u = cv_uplo(Uplo), t = cv_trans(TransA), d = cv_diag(Diag);
    if (Order == ROW_MAJOR) {
        u = fl_uplo(u);
        t = fl_trans(t);
    }
    stbmv_ref(u, t, d, N, K, A, lda, x, incX);
}

FBR_EXPORT void cblas_dtbmv(int Order, int Uplo, int TransA, int Diag, int N, int K, const double *A, int lda,
                            double *x, int incX) {
    char u = cv_uplo(Uplo), t = cv_trans(TransA), d = cv_diag(Diag);
    if (Order == ROW_MAJOR) {
        u = fl_uplo(u);
        t = fl_trans(t);
    }
    dtbmv_ref(u, t, d, N, K, A, lda, x, incX);
}

FBR_EXPORT void cblas_ctbmv(int Order, int Uplo, int TransA, int Diag, int N, int K, const float_complex *A, int lda,
                            float_complex *x, int incX) {
    char u = cv_uplo(Uplo), t = cv_trans(TransA), d = cv_diag(Diag);
    if (Order == ROW_MAJOR) {
        u = fl_uplo(u);
        t = fl_trans(t);
    }
    ctbmv_ref(u, t, d, N, K, A, lda, x, incX);
}

FBR_EXPORT void cblas_ztbmv(int Order, int Uplo, int TransA, int Diag, int N, int K, const double_complex *A, int lda,
                            double_complex *x, int incX) {
    char u = cv_uplo(Uplo), t = cv_trans(TransA), d = cv_diag(Diag);
    if (Order == ROW_MAJOR) {
        u = fl_uplo(u);
        t = fl_trans(t);
    }
    ztbmv_ref(u, t, d, N, K, A, lda, x, incX);
}

/* ============================================================================
   TBSV: Triangular Banded Solve (S/D/C/Z precisions)
   RowMajor: flip uplo, flip trans
   ============================================================================ */

FBR_EXPORT void cblas_stbsv(int Order, int Uplo, int TransA, int Diag, int N, int K, const float *A, int lda, float *x,
                            int incX) {
    char u = cv_uplo(Uplo), t = cv_trans(TransA), d = cv_diag(Diag);
    if (Order == ROW_MAJOR) {
        u = fl_uplo(u);
        t = fl_trans(t);
    }
    stbsv_ref(u, t, d, N, K, A, lda, x, incX);
}

FBR_EXPORT void cblas_dtbsv(int Order, int Uplo, int TransA, int Diag, int N, int K, const double *A, int lda,
                            double *x, int incX) {
    char u = cv_uplo(Uplo), t = cv_trans(TransA), d = cv_diag(Diag);
    if (Order == ROW_MAJOR) {
        u = fl_uplo(u);
        t = fl_trans(t);
    }
    dtbsv_ref(u, t, d, N, K, A, lda, x, incX);
}

FBR_EXPORT void cblas_ctbsv(int Order, int Uplo, int TransA, int Diag, int N, int K, const float_complex *A, int lda,
                            float_complex *x, int incX) {
    char u = cv_uplo(Uplo), t = cv_trans(TransA), d = cv_diag(Diag);
    if (Order == ROW_MAJOR) {
        u = fl_uplo(u);
        t = fl_trans(t);
    }
    ctbsv_ref(u, t, d, N, K, A, lda, x, incX);
}

FBR_EXPORT void cblas_ztbsv(int Order, int Uplo, int TransA, int Diag, int N, int K, const double_complex *A, int lda,
                            double_complex *x, int incX) {
    char u = cv_uplo(Uplo), t = cv_trans(TransA), d = cv_diag(Diag);
    if (Order == ROW_MAJOR) {
        u = fl_uplo(u);
        t = fl_trans(t);
    }
    ztbsv_ref(u, t, d, N, K, A, lda, x, incX);
}

/* ============================================================================
   TPMV: Triangular Packed Matrix-Vector Multiply (S/D/C/Z precisions)
   RowMajor: flip uplo, flip trans
   ============================================================================ */

FBR_EXPORT void cblas_stpmv(int Order, int Uplo, int TransA, int Diag, int N, const float *AP, float *x, int incX) {
    char u = cv_uplo(Uplo), t = cv_trans(TransA), d = cv_diag(Diag);
    if (Order == ROW_MAJOR) {
        u = fl_uplo(u);
        t = fl_trans(t);
    }
    stpmv_ref(u, t, d, N, AP, x, incX);
}

FBR_EXPORT void cblas_dtpmv(int Order, int Uplo, int TransA, int Diag, int N, const double *AP, double *x, int incX) {
    char u = cv_uplo(Uplo), t = cv_trans(TransA), d = cv_diag(Diag);
    if (Order == ROW_MAJOR) {
        u = fl_uplo(u);
        t = fl_trans(t);
    }
    dtpmv_ref(u, t, d, N, AP, x, incX);
}

FBR_EXPORT void cblas_ctpmv(int Order, int Uplo, int TransA, int Diag, int N, const float_complex *AP, float_complex *x,
                            int incX) {
    char u = cv_uplo(Uplo), t = cv_trans(TransA), d = cv_diag(Diag);
    if (Order == ROW_MAJOR) {
        u = fl_uplo(u);
        t = fl_trans(t);
    }
    ctpmv_ref(u, t, d, N, AP, x, incX);
}

FBR_EXPORT void cblas_ztpmv(int Order, int Uplo, int TransA, int Diag, int N, const double_complex *AP,
                            double_complex *x, int incX) {
    char u = cv_uplo(Uplo), t = cv_trans(TransA), d = cv_diag(Diag);
    if (Order == ROW_MAJOR) {
        u = fl_uplo(u);
        t = fl_trans(t);
    }
    ztpmv_ref(u, t, d, N, AP, x, incX);
}

/* ============================================================================
   TPSV: Triangular Packed Solve (S/D/C/Z precisions)
   RowMajor: flip uplo, flip trans
   ============================================================================ */

FBR_EXPORT void cblas_stpsv(int Order, int Uplo, int TransA, int Diag, int N, const float *AP, float *x, int incX) {
    char u = cv_uplo(Uplo), t = cv_trans(TransA), d = cv_diag(Diag);
    if (Order == ROW_MAJOR) {
        u = fl_uplo(u);
        t = fl_trans(t);
    }
    stpsv_ref(u, t, d, N, AP, x, incX);
}

FBR_EXPORT void cblas_dtpsv(int Order, int Uplo, int TransA, int Diag, int N, const double *AP, double *x, int incX) {
    char u = cv_uplo(Uplo), t = cv_trans(TransA), d = cv_diag(Diag);
    if (Order == ROW_MAJOR) {
        u = fl_uplo(u);
        t = fl_trans(t);
    }
    dtpsv_ref(u, t, d, N, AP, x, incX);
}

FBR_EXPORT void cblas_ctpsv(int Order, int Uplo, int TransA, int Diag, int N, const float_complex *AP, float_complex *x,
                            int incX) {
    char u = cv_uplo(Uplo), t = cv_trans(TransA), d = cv_diag(Diag);
    if (Order == ROW_MAJOR) {
        u = fl_uplo(u);
        t = fl_trans(t);
    }
    ctpsv_ref(u, t, d, N, AP, x, incX);
}

FBR_EXPORT void cblas_ztpsv(int Order, int Uplo, int TransA, int Diag, int N, const double_complex *AP,
                            double_complex *x, int incX) {
    char u = cv_uplo(Uplo), t = cv_trans(TransA), d = cv_diag(Diag);
    if (Order == ROW_MAJOR) {
        u = fl_uplo(u);
        t = fl_trans(t);
    }
    ztpsv_ref(u, t, d, N, AP, x, incX);
}

/* ============================================================================
   CSYMV/ZSYMV: Complex Symmetric Matrix-Vector Multiply
   RowMajor: flip uplo
   ============================================================================ */

FBR_EXPORT void cblas_csymv(int Order, int Uplo, int N, float_complex alpha, const float_complex *A, int lda,
                            const float_complex *x, int incX, float_complex beta, float_complex *y, int incY) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    csymv_ref(u, N, alpha, A, lda, x, incX, beta, y, incY);
}

FBR_EXPORT void cblas_zsymv(int Order, int Uplo, int N, double_complex alpha, const double_complex *A, int lda,
                            const double_complex *x, int incX, double_complex beta, double_complex *y, int incY) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    zsymv_ref(u, N, alpha, A, lda, x, incX, beta, y, incY);
}

/* ============================================================================
   CSYR/ZSYR: Complex Symmetric Rank-1 Update
   RowMajor: flip uplo
   ============================================================================ */

FBR_EXPORT void cblas_csyr(int Order, int Uplo, int N, float_complex alpha, const float_complex *x, int incX,
                           float_complex *A, int lda) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    csyr_ref(u, N, alpha, x, incX, A, lda);
}

FBR_EXPORT void cblas_zsyr(int Order, int Uplo, int N, double_complex alpha, const double_complex *x, int incX,
                           double_complex *A, int lda) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    zsyr_ref(u, N, alpha, x, incX, A, lda);
}

/* ============================================================================
   CSYR2/ZSYR2: Complex Symmetric Rank-2 Update
   RowMajor: flip uplo
   ============================================================================ */

FBR_EXPORT void cblas_csyr2(int Order, int Uplo, int N, float_complex alpha, const float_complex *x, int incX,
                            const float_complex *y, int incY, float_complex *A, int lda) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    csyr2_ref(u, N, alpha, x, incX, y, incY, A, lda);
}

FBR_EXPORT void cblas_zsyr2(int Order, int Uplo, int N, double_complex alpha, const double_complex *x, int incX,
                            const double_complex *y, int incY, double_complex *A, int lda) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    zsyr2_ref(u, N, alpha, x, incX, y, incY, A, lda);
}

/* ============================================================================
   CSPMV/ZSPMV: Complex Symmetric Packed Matrix-Vector Multiply
   RowMajor: flip uplo
   ============================================================================ */

FBR_EXPORT void cblas_cspmv(int Order, int Uplo, int N, float_complex alpha, const float_complex *AP,
                            const float_complex *x, int incX, float_complex beta, float_complex *y, int incY) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    cspmv_ref(u, N, alpha, AP, x, incX, beta, y, incY);
}

FBR_EXPORT void cblas_zspmv(int Order, int Uplo, int N, double_complex alpha, const double_complex *AP,
                            const double_complex *x, int incX, double_complex beta, double_complex *y, int incY) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    zspmv_ref(u, N, alpha, AP, x, incX, beta, y, incY);
}

/* ============================================================================
   SHBMV/DHBMV: Real aliases for symmetric banded (forward to SBMV)
   RowMajor: flip uplo
   ============================================================================ */

FBR_EXPORT void cblas_shbmv(int Order, int Uplo, int N, int K, float alpha, const float *A, int lda, const float *x,
                            int incX, float beta, float *y, int incY) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    ssbmv_ref(u, N, K, alpha, A, lda, x, incX, beta, y, incY);
}

FBR_EXPORT void cblas_dhbmv(int Order, int Uplo, int N, int K, double alpha, const double *A, int lda, const double *x,
                            int incX, double beta, double *y, int incY) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    dsbmv_ref(u, N, K, alpha, A, lda, x, incX, beta, y, incY);
}

/* ============================================================================
   SHPMV/DHPMV: Real aliases for symmetric packed (forward to SPMV)
   RowMajor: flip uplo
   ============================================================================ */

FBR_EXPORT void cblas_shpmv(int Order, int Uplo, int N, float alpha, const float *AP, const float *x, int incX,
                            float beta, float *y, int incY) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    sspmv_ref(u, N, alpha, AP, x, incX, beta, y, incY);
}

FBR_EXPORT void cblas_dhpmv(int Order, int Uplo, int N, double alpha, const double *AP, const double *x, int incX,
                            double beta, double *y, int incY) {
    char u = cv_uplo(Uplo);
    if (Order == ROW_MAJOR)
        u = fl_uplo(u);
    dspmv_ref(u, N, alpha, AP, x, incX, beta, y, incY);
}

/* ==============================================================
 * Auto-generated cblas_* wrappers for additional BLAS operations
 * ============================================================== */
#ifndef FB_UPLO_C_DEFINED
#define FB_UPLO_C_DEFINED
static inline char fb_uplo_c(int u)  { return (u == 122) ? 'L' : 'U'; }
static inline char fb_trans_c(int t) { return (t == 112) ? 'T' : (t == 113) ? 'C' : 'N'; }
static inline char fb_side_c(int s)  { return (s == 142) ? 'R' : 'L'; }
static inline char fb_diag_c(int d)  { return (d == 132) ? 'U' : 'N'; }
/* Helper macros for _ref functions that take const char * instead of char */
#define fb_uplo_p(u)   (&(char){fb_uplo_c(u)})
#define fb_trans_p(t)  (&(char){fb_trans_c(t)})
#define fb_side_p(s)   (&(char){fb_side_c(s)})
#define fb_diag_p(d)   (&(char){fb_diag_c(d)})


#endif
void cspr_ref(char uplo, int n, float_complex alpha, const float_complex *x, int incx, float_complex *AP);
void cspr2_ref(char uplo, int n, float_complex alpha, const float_complex *x, int incx, const float_complex *y,
               int incy, float_complex *AP);
void zspr_ref(char uplo, int n, double_complex alpha, const double_complex *x, int incx, double_complex *AP);
void zspr2_ref(char uplo, int n, double_complex alpha, const double_complex *x, int incx, const double_complex *y, int incy, double_complex *AP);

FBR_EXPORT void cblas_cspr(int layout, int uplo, int n, float_complex alpha, const float_complex *x, int incx, float_complex *AP) {
    char u = fb_uplo_c(uplo);
    if (layout == 101) {
        u = (u == 'U') ? 'L' : 'U';
    }
    cspr_ref(u, n, (float _Complex)alpha, (const float _Complex *)x, incx, (float _Complex *)AP);
}

FBR_EXPORT void cblas_cspr2(int layout, int uplo, int n, float_complex alpha, const float_complex *x, int incx, const float_complex *y, int incy, float_complex *AP) {
    char u = fb_uplo_c(uplo);
    if (layout == 101) {
        u = (u == 'U') ? 'L' : 'U';
    }
    cspr2_ref(u, n, (float _Complex)alpha, (const float _Complex *)x, incx, (const float _Complex *)y, incy,
              (float _Complex *)AP);
}

FBR_EXPORT void cblas_dbmv(int layout, int uplo, int n, int k, double alpha, const double *A, int lda, const double *x, int incx, double beta, double *y, int incy) {
    char u = fb_uplo_c(uplo);
    if (layout == 101) {
        u = (u == 'U') ? 'L' : 'U';
    }
    dsbmv_ref(u, n, k, alpha, A, lda, x, incx, beta, y, incy);
}

FBR_EXPORT void cblas_sbmv(int layout, int uplo, int n, int k, float alpha, const float *A, int lda, const float *x, int incx, float beta, float *y, int incy) {
    char u = fb_uplo_c(uplo);
    if (layout == 101) {
        u = (u == 'U') ? 'L' : 'U';
    }
    ssbmv_ref(u, n, k, alpha, A, lda, x, incx, beta, y, incy);
}

FBR_EXPORT void cblas_zspr(int layout, int uplo, int n, double_complex alpha, const double_complex *x, int incx, double_complex *AP) {
    char u = fb_uplo_c(uplo);
    if (layout == 101) {
        u = (u == 'U') ? 'L' : 'U';
    }
    zspr_ref(u, n, (double _Complex)alpha, (const double _Complex *)x, incx, (double _Complex *)AP);
}

FBR_EXPORT void cblas_zspr2(int layout, int uplo, int n, double_complex alpha, const double_complex *x, int incx, const double_complex *y, int incy, double_complex *AP) {
    char u = fb_uplo_c(uplo);
    if (layout == 101) {
        u = (u == 'U') ? 'L' : 'U';
    }
    zspr2_ref(u, n, (double _Complex)alpha, (const double _Complex *)x, incx, (const double _Complex *)y, incy,
              (double _Complex *)AP);
}


/* ── Auto-generated wrappers (Cat3/Cat4 gap fill) ── */

/* dher */
/* Forward declaration */
extern void dher_(const char *uplo, const int *n, const double *alpha, const double *x, const int *incx, double *a, const int *lda);
FBR_EXPORT void cblas_dher(char uplo, int n, double alpha, const double *x, int incx, double *a, int lda) {
    char _uplo = uplo;
    int _n = n;
    double _alpha = alpha;
    int _incx = incx;
    int _lda = lda;
    dher_(&_uplo, &_n, &_alpha, x, &_incx, a, &_lda);
}

/* dher2 */
/* Forward declaration */
extern void dher2_(const char *uplo, const int *n, const double *alpha, const double *x, const int *incx, const double *y, const int *incy, double *a, const int *lda);
FBR_EXPORT void cblas_dher2(char uplo, int n, double alpha, const double *x, int incx, const double *y, int incy, double *a, int lda) {
    char _uplo = uplo;
    int _n = n;
    double _alpha = alpha;
    int _incx = incx;
    int _incy = incy;
    int _lda = lda;
    dher2_(&_uplo, &_n, &_alpha, x, &_incx, y, &_incy, a, &_lda);
}

/* sher */
/* Forward declaration */
extern void sher_(const char *uplo, const int *n, const float *alpha, const float *x, const int *incx, float *a, const int *lda);
FBR_EXPORT void cblas_sher(char uplo, int n, float alpha, const float *x, int incx, float *a, int lda) {
    char _uplo = uplo;
    int _n = n;
    float _alpha = alpha;
    int _incx = incx;
    int _lda = lda;
    sher_(&_uplo, &_n, &_alpha, x, &_incx, a, &_lda);
}

/* sher2 */
/* Forward declaration */
extern void sher2_(const char *uplo, const int *n, const float *alpha, const float *x, const int *incx, const float *y, const int *incy, float *a, const int *lda);
FBR_EXPORT void cblas_sher2(char uplo, int n, float alpha, const float *x, int incx, const float *y, int incy, float *a, int lda) {
    char _uplo = uplo;
    int _n = n;
    float _alpha = alpha;
    int _incx = incx;
    int _incy = incy;
    int _lda = lda;
    sher2_(&_uplo, &_n, &_alpha, x, &_incx, y, &_incy, a, &_lda);
}

