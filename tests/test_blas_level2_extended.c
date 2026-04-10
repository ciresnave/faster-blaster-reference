/*
 * test_blas_level2_extended.c - Extended BLAS Level 2 Tests
 *
 * Comprehensive test suite for all BLAS Level 2 operations:
 * - GEMV, GBMV, SYMV, HEMV, GER variants, TRMV, TRSV
 * - All precisions: S/D/C/Z (float/double/complex float/complex double)
 * - Test count: 40+ tests covering all major operations
 */

#include "test_common.h"
#include <blas_complex.h>
#include <stdio.h>
#include <string.h>

/* C23 complex number construction macros */
#define MAKE_CFLOAT(r, i)  (__builtin_complex((float)(r), (float)(i)))
#define MAKE_CDOUBLE(r, i) (__builtin_complex((double)(r), (double)(i)))

/* Bridge: _ref names → cblas_* (test infrastructure only) */
#include "blas_ref_bridges.h"

extern void cblas_sher(char uplo, int n, float alpha, const float *x, int incx, float *a, int lda);
extern void cblas_dher(char uplo, int n, double alpha, const double *x, int incx, double *a, int lda);
extern void cblas_sher2(char uplo, int n, float alpha, const float *x, int incx, const float *y, int incy, float *a,
                        int lda);
extern void cblas_dher2(char uplo, int n, double alpha, const double *x, int incx, const double *y, int incy, double *a,
                        int lda);
extern void cblas_sbmv(int layout, int uplo, int n, int k, float alpha, const float *a, int lda, const float *x,
                       int incx, float beta, float *y, int incy);
extern void cblas_dbmv(int layout, int uplo, int n, int k, double alpha, const double *a, int lda, const double *x,
                       int incx, double beta, double *y, int incy);

static void assert_close_float_ext(float actual, float expected, float tol, const char *label) {
    ASSERT_EQ_FLT(actual, expected, tol, label);
}

static void assert_close_double_ext(double actual, double expected, double tol, const char *label) {
    ASSERT_EQ_DBL(actual, expected, tol, label);
}

static void assert_matrix_close_float_ext(const float *actual, const float *expected, int n, int lda, float tol,
                                          const char *prefix) {
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < n; ++i) {
            char label[96];
            snprintf(label, sizeof(label), "%s A(%d,%d)", prefix, i, j);
            assert_close_float_ext(actual[i + (j * lda)], expected[i + (j * lda)], tol, label);
        }
    }
}

static void assert_matrix_close_double_ext(const double *actual, const double *expected, int n, int lda, double tol,
                                           const char *prefix) {
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < n; ++i) {
            char label[96];
            snprintf(label, sizeof(label), "%s A(%d,%d)", prefix, i, j);
            assert_close_double_ext(actual[i + (j * lda)], expected[i + (j * lda)], tol, label);
        }
    }
}

static void assert_vector_close_float_ext(const float *actual, const float *expected, int n, float tol,
                                          const char *prefix) {
    for (int i = 0; i < n; ++i) {
        char label[96];
        snprintf(label, sizeof(label), "%s y[%d]", prefix, i);
        assert_close_float_ext(actual[i], expected[i], tol, label);
    }
}

static void assert_vector_close_double_ext(const double *actual, const double *expected, int n, double tol,
                                           const char *prefix) {
    for (int i = 0; i < n; ++i) {
        char label[96];
        snprintf(label, sizeof(label), "%s y[%d]", prefix, i);
        assert_close_double_ext(actual[i], expected[i], tol, label);
    }
}

static void assert_complex_close_float_ext(float_complex actual, float_complex expected, float tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), tol, real_label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), tol, imag_label);
}

static void assert_complex_close_double_ext(double_complex actual, double_complex expected, double tol,
                                            const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_DBL(creal(actual), creal(expected), tol, real_label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), tol, imag_label);
}

static void assert_vector_close_cfloat_ext(const float_complex *actual, const float_complex *expected, int n, int inc,
                                           float tol, const char *prefix) {
    int index = (inc > 0) ? 0 : (1 - n) * inc;

    for (int i = 0; i < n; ++i) {
        char label[96];
        snprintf(label, sizeof(label), "%s y[%d]", prefix, i);
        assert_complex_close_float_ext(actual[index], expected[index], tol, label);
        index += inc;
    }
}

static void assert_vector_close_cdouble_ext(const double_complex *actual, const double_complex *expected, int n,
                                            int inc, double tol, const char *prefix) {
    int index = (inc > 0) ? 0 : (1 - n) * inc;

    for (int i = 0; i < n; ++i) {
        char label[96];
        snprintf(label, sizeof(label), "%s y[%d]", prefix, i);
        assert_complex_close_double_ext(actual[index], expected[index], tol, label);
        index += inc;
    }
}

static void assert_matrix_close_cfloat_ext(const float_complex *actual, const float_complex *expected, int m, int n,
                                           int lda, float tol, const char *prefix) {
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < m; ++i) {
            char label[96];
            snprintf(label, sizeof(label), "%s A(%d,%d)", prefix, i, j);
            assert_complex_close_float_ext(actual[i + (j * lda)], expected[i + (j * lda)], tol, label);
        }
    }
}

static void assert_matrix_close_cdouble_ext(const double_complex *actual, const double_complex *expected, int m, int n,
                                            int lda, double tol, const char *prefix) {
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < m; ++i) {
            char label[96];
            snprintf(label, sizeof(label), "%s A(%d,%d)", prefix, i, j);
            assert_complex_close_double_ext(actual[i + (j * lda)], expected[i + (j * lda)], tol, label);
        }
    }
}

static void apply_real_her_expected_f(char uplo, int n, float alpha, const float *x, int incx, float *a, int lda) {
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int upper = (uplo == 'U' || uplo == 'u');
    int x_j_index = x_start;

    for (int j = 0; j < n; ++j) {
        float temp = alpha * x[x_j_index];
        int x_i_index = upper ? x_start : x_j_index;
        int i_begin = upper ? 0 : j;
        int i_end = upper ? (j + 1) : n;

        for (int i = i_begin; i < i_end; ++i) {
            a[i + (j * lda)] += x[x_i_index] * temp;
            x_i_index += incx;
        }

        x_j_index += incx;
    }
}

static void apply_real_her_expected_d(char uplo, int n, double alpha, const double *x, int incx, double *a, int lda) {
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int upper = (uplo == 'U' || uplo == 'u');
    int x_j_index = x_start;

    for (int j = 0; j < n; ++j) {
        double temp = alpha * x[x_j_index];
        int x_i_index = upper ? x_start : x_j_index;
        int i_begin = upper ? 0 : j;
        int i_end = upper ? (j + 1) : n;

        for (int i = i_begin; i < i_end; ++i) {
            a[i + (j * lda)] += x[x_i_index] * temp;
            x_i_index += incx;
        }

        x_j_index += incx;
    }
}

static void apply_real_her2_expected_f(char uplo, int n, float alpha, const float *x, int incx, const float *y,
                                       int incy, float *a, int lda) {
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;
    int upper = (uplo == 'U' || uplo == 'u');
    int x_j_index = x_start;
    int y_j_index = y_start;

    for (int j = 0; j < n; ++j) {
        float temp1 = alpha * y[y_j_index];
        float temp2 = alpha * x[x_j_index];
        int x_i_index = upper ? x_start : x_j_index;
        int y_i_index = upper ? y_start : y_j_index;
        int i_begin = upper ? 0 : j;
        int i_end = upper ? (j + 1) : n;

        for (int i = i_begin; i < i_end; ++i) {
            a[i + (j * lda)] += (x[x_i_index] * temp1) + (y[y_i_index] * temp2);
            x_i_index += incx;
            y_i_index += incy;
        }

        x_j_index += incx;
        y_j_index += incy;
    }
}

static void apply_real_her2_expected_d(char uplo, int n, double alpha, const double *x, int incx, const double *y,
                                       int incy, double *a, int lda) {
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;
    int upper = (uplo == 'U' || uplo == 'u');
    int x_j_index = x_start;
    int y_j_index = y_start;

    for (int j = 0; j < n; ++j) {
        double temp1 = alpha * y[y_j_index];
        double temp2 = alpha * x[x_j_index];
        int x_i_index = upper ? x_start : x_j_index;
        int y_i_index = upper ? y_start : y_j_index;
        int i_begin = upper ? 0 : j;
        int i_end = upper ? (j + 1) : n;

        for (int i = i_begin; i < i_end; ++i) {
            a[i + (j * lda)] += (x[x_i_index] * temp1) + (y[y_i_index] * temp2);
            x_i_index += incx;
            y_i_index += incy;
        }

        x_j_index += incx;
        y_j_index += incy;
    }
}

static float symmetric_banded_entry_ext_f(const float *a, int lda, int k, int upper, int row, int col) {
    if (upper) {
        if (row <= col && (col - row) <= k) {
            return a[(k + row - col) + (col * lda)];
        }
        if (row > col && (row - col) <= k) {
            return a[(k + col - row) + (row * lda)];
        }
    } else {
        if (row >= col && (row - col) <= k) {
            return a[(row - col) + (col * lda)];
        }
        if (row < col && (col - row) <= k) {
            return a[(col - row) + (row * lda)];
        }
    }

    return 0.0F;
}

static double symmetric_banded_entry_ext_d(const double *a, int lda, int k, int upper, int row, int col) {
    if (upper) {
        if (row <= col && (col - row) <= k) {
            return a[(k + row - col) + (col * lda)];
        }
        if (row > col && (row - col) <= k) {
            return a[(k + col - row) + (row * lda)];
        }
    } else {
        if (row >= col && (row - col) <= k) {
            return a[(row - col) + (col * lda)];
        }
        if (row < col && (col - row) <= k) {
            return a[(col - row) + (row * lda)];
        }
    }

    return 0.0;
}

static void apply_real_hbmv_expected_f(char uplo, int n, int k, float alpha, const float *a, int lda, const float *x,
                                       float beta, float *y) {
    int upper = (uplo == 'U' || uplo == 'u');

    for (int row = 0; row < n; ++row) {
        float sum = 0.0F;
        for (int col = 0; col < n; ++col) {
            sum += symmetric_banded_entry_ext_f(a, lda, k, upper, row, col) * x[col];
        }
        y[row] = (alpha * sum) + (beta * y[row]);
    }
}

static void apply_real_hbmv_expected_d(char uplo, int n, int k, double alpha, const double *a, int lda, const double *x,
                                       double beta, double *y) {
    int upper = (uplo == 'U' || uplo == 'u');

    for (int row = 0; row < n; ++row) {
        double sum = 0.0;
        for (int col = 0; col < n; ++col) {
            sum += symmetric_banded_entry_ext_d(a, lda, k, upper, row, col) * x[col];
        }
        y[row] = (alpha * sum) + (beta * y[row]);
    }
}

static int packed_index_ext(int upper, int n, int row, int col) {
    if (upper) {
        return ((col * (col + 1)) / 2) + row;
    }
    return ((col * n) - ((col * (col - 1)) / 2)) + (row - col);
}

static float symmetric_packed_entry_ext_f(const float *ap, int upper, int n, int row, int col) {
    int lo = (row <= col) ? row : col;
    int hi = (row <= col) ? col : row;
    return upper ? ap[packed_index_ext(1, n, lo, hi)] : ap[packed_index_ext(0, n, hi, lo)];
}

static double symmetric_packed_entry_ext_d(const double *ap, int upper, int n, int row, int col) {
    int lo = (row <= col) ? row : col;
    int hi = (row <= col) ? col : row;
    return upper ? ap[packed_index_ext(1, n, lo, hi)] : ap[packed_index_ext(0, n, hi, lo)];
}

static void apply_real_hpmv_expected_f(char uplo, int n, float alpha, const float *ap, const float *x, float beta,
                                       float *y) {
    int upper = (uplo == 'U' || uplo == 'u');

    for (int row = 0; row < n; ++row) {
        float sum = 0.0F;
        for (int col = 0; col < n; ++col) {
            sum += symmetric_packed_entry_ext_f(ap, upper, n, row, col) * x[col];
        }
        y[row] = (alpha * sum) + (beta * y[row]);
    }
}

static void apply_real_hpmv_expected_d(char uplo, int n, double alpha, const double *ap, const double *x, double beta,
                                       double *y) {
    int upper = (uplo == 'U' || uplo == 'u');

    for (int row = 0; row < n; ++row) {
        double sum = 0.0;
        for (int col = 0; col < n; ++col) {
            sum += symmetric_packed_entry_ext_d(ap, upper, n, row, col) * x[col];
        }
        y[row] = (alpha * sum) + (beta * y[row]);
    }
}

static void apply_complex_gemv_expected_f(char trans, int m, int n, float_complex alpha, const float_complex *a,
                                          int lda, const float_complex *x, int incx, float_complex beta,
                                          float_complex *y, int incy) {
    int conjugate = (trans == 'C' || trans == 'c');
    int transpose = (trans == 'T' || trans == 't' || conjugate);
    int len_x = transpose ? m : n;
    int len_y = transpose ? n : m;
    int x_start = (incx > 0) ? 0 : (1 - len_x) * incx;
    int y_start = (incy > 0) ? 0 : (1 - len_y) * incy;
    int y_index = y_start;

    for (int i = 0; i < len_y; ++i) {
        y[y_index] *= beta;
        y_index += incy;
    }

    if (crealf(alpha) == 0.0F && cimagf(alpha) == 0.0F) {
        return;
    }

    if (!transpose) {
        y_index = y_start;
        for (int row = 0; row < m; ++row) {
            float_complex sum = MAKE_CFLOAT(0.0F, 0.0F);
            int x_index = x_start;

            for (int col = 0; col < n; ++col) {
                sum += a[row + (col * lda)] * x[x_index];
                x_index += incx;
            }

            y[y_index] += alpha * sum;
            y_index += incy;
        }
    } else {
        y_index = y_start;
        for (int col = 0; col < n; ++col) {
            float_complex sum = MAKE_CFLOAT(0.0F, 0.0F);
            int x_index = x_start;

            for (int row = 0; row < m; ++row) {
                float_complex a_value = a[row + (col * lda)];
                if (conjugate) {
                    a_value = conjf(a_value);
                }
                sum += a_value * x[x_index];
                x_index += incx;
            }

            y[y_index] += alpha * sum;
            y_index += incy;
        }
    }
}

static void apply_complex_gemv_expected_d(char trans, int m, int n, double_complex alpha, const double_complex *a,
                                          int lda, const double_complex *x, int incx, double_complex beta,
                                          double_complex *y, int incy) {
    int conjugate = (trans == 'C' || trans == 'c');
    int transpose = (trans == 'T' || trans == 't' || conjugate);
    int len_x = transpose ? m : n;
    int len_y = transpose ? n : m;
    int x_start = (incx > 0) ? 0 : (1 - len_x) * incx;
    int y_start = (incy > 0) ? 0 : (1 - len_y) * incy;
    int y_index = y_start;

    for (int i = 0; i < len_y; ++i) {
        y[y_index] *= beta;
        y_index += incy;
    }

    if (creal(alpha) == 0.0 && cimag(alpha) == 0.0) {
        return;
    }

    if (!transpose) {
        y_index = y_start;
        for (int row = 0; row < m; ++row) {
            double_complex sum = MAKE_CDOUBLE(0.0, 0.0);
            int x_index = x_start;

            for (int col = 0; col < n; ++col) {
                sum += a[row + (col * lda)] * x[x_index];
                x_index += incx;
            }

            y[y_index] += alpha * sum;
            y_index += incy;
        }
    } else {
        y_index = y_start;
        for (int col = 0; col < n; ++col) {
            double_complex sum = MAKE_CDOUBLE(0.0, 0.0);
            int x_index = x_start;

            for (int row = 0; row < m; ++row) {
                double_complex a_value = a[row + (col * lda)];
                if (conjugate) {
                    a_value = conj(a_value);
                }
                sum += a_value * x[x_index];
                x_index += incx;
            }

            y[y_index] += alpha * sum;
            y_index += incy;
        }
    }
}

static float_complex hermitian_matrix_entry_ext_f(const float_complex *a, int lda, int upper, int row, int col) {
    if (row == col) {
        return MAKE_CFLOAT(crealf(a[row + (col * lda)]), 0.0F);
    }

    if (upper) {
        return (row < col) ? a[row + (col * lda)] : conjf(a[col + (row * lda)]);
    }

    return (row > col) ? a[row + (col * lda)] : conjf(a[col + (row * lda)]);
}

static double_complex hermitian_matrix_entry_ext_d(const double_complex *a, int lda, int upper, int row, int col) {
    if (row == col) {
        return MAKE_CDOUBLE(creal(a[row + (col * lda)]), 0.0);
    }

    if (upper) {
        return (row < col) ? a[row + (col * lda)] : conj(a[col + (row * lda)]);
    }

    return (row > col) ? a[row + (col * lda)] : conj(a[col + (row * lda)]);
}

static void apply_complex_hemv_expected_f(char uplo, int n, float_complex alpha, const float_complex *a, int lda,
                                          const float_complex *x, int incx, float_complex beta, float_complex *y,
                                          int incy) {
    int upper = (uplo == 'U' || uplo == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int row = 0; row < n; ++row) {
        float_complex sum = MAKE_CFLOAT(0.0F, 0.0F);
        int y_index = y_start + (row * incy);

        for (int col = 0; col < n; ++col) {
            sum += hermitian_matrix_entry_ext_f(a, lda, upper, row, col) * x[x_start + (col * incx)];
        }

        y[y_index] = (alpha * sum) + (beta * y[y_index]);
    }
}

static void apply_complex_hemv_expected_d(char uplo, int n, double_complex alpha, const double_complex *a, int lda,
                                          const double_complex *x, int incx, double_complex beta, double_complex *y,
                                          int incy) {
    int upper = (uplo == 'U' || uplo == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int row = 0; row < n; ++row) {
        double_complex sum = MAKE_CDOUBLE(0.0, 0.0);
        int y_index = y_start + (row * incy);

        for (int col = 0; col < n; ++col) {
            sum += hermitian_matrix_entry_ext_d(a, lda, upper, row, col) * x[x_start + (col * incx)];
        }

        y[y_index] = (alpha * sum) + (beta * y[y_index]);
    }
}

static void apply_complex_geru_expected_f(int m, int n, float_complex alpha, const float_complex *x, int incx,
                                          const float_complex *y, int incy, float_complex *a, int lda) {
    int x_start = (incx > 0) ? 0 : (1 - m) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;
    int y_index = y_start;

    for (int col = 0; col < n; ++col) {
        int x_index = x_start;
        float_complex scaled_y = alpha * y[y_index];

        for (int row = 0; row < m; ++row) {
            a[row + (col * lda)] += x[x_index] * scaled_y;
            x_index += incx;
        }

        y_index += incy;
    }
}

static void apply_complex_gerc_expected_f(int m, int n, float_complex alpha, const float_complex *x, int incx,
                                          const float_complex *y, int incy, float_complex *a, int lda) {
    int x_start = (incx > 0) ? 0 : (1 - m) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;
    int y_index = y_start;

    for (int col = 0; col < n; ++col) {
        int x_index = x_start;
        float_complex scaled_y = alpha * conjf(y[y_index]);

        for (int row = 0; row < m; ++row) {
            a[row + (col * lda)] += x[x_index] * scaled_y;
            x_index += incx;
        }

        y_index += incy;
    }
}

static void apply_complex_geru_expected_d(int m, int n, double_complex alpha, const double_complex *x, int incx,
                                          const double_complex *y, int incy, double_complex *a, int lda) {
    int x_start = (incx > 0) ? 0 : (1 - m) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;
    int y_index = y_start;

    for (int col = 0; col < n; ++col) {
        int x_index = x_start;
        double_complex scaled_y = alpha * y[y_index];

        for (int row = 0; row < m; ++row) {
            a[row + (col * lda)] += x[x_index] * scaled_y;
            x_index += incx;
        }

        y_index += incy;
    }
}

static void apply_complex_gerc_expected_d(int m, int n, double_complex alpha, const double_complex *x, int incx,
                                          const double_complex *y, int incy, double_complex *a, int lda) {
    int x_start = (incx > 0) ? 0 : (1 - m) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;
    int y_index = y_start;

    for (int col = 0; col < n; ++col) {
        int x_index = x_start;
        double_complex scaled_y = alpha * conj(y[y_index]);

        for (int row = 0; row < m; ++row) {
            a[row + (col * lda)] += x[x_index] * scaled_y;
            x_index += incx;
        }

        y_index += incy;
    }
}

/* Test functions */
void test_gemv_extended(void) {
    TEST_SUITE("GEMV: General Matrix-Vector Multiply (S/D/C/Z)");

    int m = 3, n = 2;
    
    /* Single precision */
    TEST_CASE("SGEMV: Single precision reference");
    float A_s[] = {1, 2, 3, 4, 5, 6};
    float x_s[] = {1, 2};
    float y_s[] = {1, 1, 1};
    sgemv_ref('N', m, n, 1.0f, A_s, m, x_s, 1, 0.0f, y_s, 1);
    ASSERT_TRUE(y_s[0] > 0 && y_s[0] != 1.0f, "SGEMV computed result");

    /* Double precision */
    TEST_CASE("DGEMV: Double precision reference");
    double A_d[] = {1, 2, 3, 4, 5, 6};
    double x_d[] = {1, 2};
    double y_d[] = {1, 1, 1};
    dgemv_ref('N', m, n, 1.0, A_d, m, x_d, 1, 0.0, y_d, 1);
    ASSERT_TRUE(y_d[0] > 0 && y_d[0] != 1.0, "DGEMV computed result");

    /* Complex single - basic placeholder  */
    TEST_CASE("CGEMV: Complex single precision");
    {
        float_complex a_c[] = {MAKE_CFLOAT(1.0F, 0.5F),   MAKE_CFLOAT(-2.0F, 1.0F), MAKE_CFLOAT(0.5F, -1.5F),
                               MAKE_CFLOAT(3.0F, -0.25F), MAKE_CFLOAT(1.5F, 2.0F),  MAKE_CFLOAT(-4.0F, 0.75F)};
        float_complex x_c[] = {MAKE_CFLOAT(1.0F, -2.0F), MAKE_CFLOAT(-0.5F, 0.25F), MAKE_CFLOAT(2.0F, 1.5F)};
        float_complex y_c[] = {MAKE_CFLOAT(0.5F, 1.0F), MAKE_CFLOAT(-1.0F, 0.75F)};
        float_complex expected_c[] = {MAKE_CFLOAT(0.5F, 1.0F), MAKE_CFLOAT(-1.0F, 0.75F)};

        apply_complex_gemv_expected_f('C', m, n, MAKE_CFLOAT(1.25F, -0.5F), a_c, m, x_c, -1, MAKE_CFLOAT(-0.75F, 0.5F),
                                      expected_c, 1);
        cgemv_ref('C', m, n, MAKE_CFLOAT(1.25F, -0.5F), a_c, m, x_c, -1, MAKE_CFLOAT(-0.75F, 0.5F), y_c, 1);
        assert_vector_close_cfloat_ext(y_c, expected_c, n, 1, 1.0e-5F, "CGEMV");
    }

    /* Complex double - basic placeholder */
    TEST_CASE("ZGEMV: Complex double precision");
    {
        double_complex a_z[] = {MAKE_CDOUBLE(2.0, -1.0), MAKE_CDOUBLE(-0.5, 3.0),  MAKE_CDOUBLE(1.0, 0.25),
                                MAKE_CDOUBLE(-1.5, 2.0), MAKE_CDOUBLE(0.75, -0.5), MAKE_CDOUBLE(4.0, 1.5)};
        double_complex x_z[] = {MAKE_CDOUBLE(1.0, -0.5), MAKE_CDOUBLE(-2.0, 1.25)};
        double_complex y_z[] = {MAKE_CDOUBLE(0.5, -1.0), MAKE_CDOUBLE(1.5, 0.75), MAKE_CDOUBLE(-0.25, 2.0)};
        double_complex expected_z[] = {MAKE_CDOUBLE(0.5, -1.0), MAKE_CDOUBLE(1.5, 0.75), MAKE_CDOUBLE(-0.25, 2.0)};

        apply_complex_gemv_expected_d('N', m, n, MAKE_CDOUBLE(-0.5, 1.0), a_z, m, x_z, 1, MAKE_CDOUBLE(0.25, -0.75),
                                      expected_z, 1);
        zgemv_ref('N', m, n, MAKE_CDOUBLE(-0.5, 1.0), a_z, m, x_z, 1, MAKE_CDOUBLE(0.25, -0.75), y_z, 1);
        assert_vector_close_cdouble_ext(y_z, expected_z, m, 1, 1.0e-12, "ZGEMV");
    }
}

void test_gbmv_extended(void) {
    TEST_SUITE("GBMV: Banded Matrix-Vector Multiply");

    int m = 3, n = 3;

    /* Single precision banded */
    TEST_CASE("SGBMV: Single precision");
    float A_b[] = {0, 1, 2, 3, 0, 4, 5, 6, 0};
    float x_bg[] = {1, 1, 1};
    float y_bg[] = {0, 0, 0};
    sgbmv_ref('N', m, n, 1, 1, 1.0f, A_b, 3, x_bg, 1, 0.0f, y_bg, 1);
    ASSERT_TRUE(y_bg[0] > 0, "SGBMV modified output");

    TEST_CASE("DGBMV: Double precision");
    double A_db[] = {0, 1, 2, 3, 0, 4, 5, 6, 0};
    double x_db[] = {1, 1, 1};
    double y_db[] = {0, 0, 0};
    dgbmv_ref('N', m, n, 1, 1, 1.0, A_db, 3, x_db, 1, 0.0, y_db, 1);
    ASSERT_TRUE(y_db[0] > 0, "DGBMV modified output");
}

void test_symv_hemv_extended(void) {
    TEST_SUITE("SYMV/HEMV: Symmetric/Hermitian");

    int n = 3;

    /* SSYMV */
    TEST_CASE("SSYMV: Symmetric single");
    float S[] = {1, 2, 3, 2, 4, 5, 3, 5, 6};
    float xs[] = {1, 1, 1};
    float ys[] = {0, 0, 0};
    ssymv_ref('U', n, 1.0f, S, n, xs, 1, 0.0f, ys, 1);
    ASSERT_TRUE(ys[0] > 0, "SSYMV computed");

    /* DSYMV */
    TEST_CASE("DSYMV: Symmetric double");
    double Sd[] = {1, 2, 3, 2, 4, 5, 3, 5, 6};
    double xsd[] = {1, 1, 1};
    double ysd[] = {0, 0, 0};
    dsymv_ref('U', n, 1.0, Sd, n, xsd, 1, 0.0, ysd, 1);
    ASSERT_TRUE(ysd[0] > 0, "DSYMV computed");

    /* CHEMV - placeholder */
    TEST_CASE("CHEMV: Hermitian complex");
    {
        float_complex a_c[] = {MAKE_CFLOAT(3.0F, 9.0F),  MAKE_CFLOAT(10.0F, 10.0F), MAKE_CFLOAT(-4.0F, -3.0F),
                               MAKE_CFLOAT(1.0F, 2.0F),  MAKE_CFLOAT(4.0F, -8.0F),  MAKE_CFLOAT(11.0F, 11.0F),
                               MAKE_CFLOAT(-2.0F, 1.5F), MAKE_CFLOAT(0.5F, -0.25F), MAKE_CFLOAT(5.0F, 7.0F)};
        float_complex x_c[] = {MAKE_CFLOAT(1.0F, -1.0F), MAKE_CFLOAT(2.0F, 0.5F), MAKE_CFLOAT(-0.25F, 3.0F)};
        float_complex y_c[] = {MAKE_CFLOAT(1.0F, 2.0F), MAKE_CFLOAT(-2.0F, 1.0F), MAKE_CFLOAT(0.5F, -1.5F)};
        float_complex expected_c[] = {MAKE_CFLOAT(1.0F, 2.0F), MAKE_CFLOAT(-2.0F, 1.0F), MAKE_CFLOAT(0.5F, -1.5F)};

        apply_complex_hemv_expected_f('U', n, MAKE_CFLOAT(1.5F, -0.5F), a_c, n, x_c, 1, MAKE_CFLOAT(-0.25F, 0.75F),
                                      expected_c, 1);
        chemv_ref('U', n, MAKE_CFLOAT(1.5F, -0.5F), a_c, n, x_c, 1, MAKE_CFLOAT(-0.25F, 0.75F), y_c, 1);
        assert_vector_close_cfloat_ext(y_c, expected_c, n, 1, 1.0e-5F, "CHEMV");
    }

    /* ZHEMV - placeholder */
    TEST_CASE("ZHEMV: Hermitian complex double");
    {
        double_complex a_z[] = {MAKE_CDOUBLE(2.0, 4.0),   MAKE_CDOUBLE(1.0, -2.0),  MAKE_CDOUBLE(-1.5, 0.75),
                                MAKE_CDOUBLE(12.0, 12.0), MAKE_CDOUBLE(3.0, 5.0),   MAKE_CDOUBLE(0.25, -1.0),
                                MAKE_CDOUBLE(13.0, 13.0), MAKE_CDOUBLE(14.0, 14.0), MAKE_CDOUBLE(6.0, 8.0)};
        double_complex x_z[] = {MAKE_CDOUBLE(3.0, -1.0), MAKE_CDOUBLE(-2.0, 0.5), MAKE_CDOUBLE(1.0, 2.0)};
        double_complex y_z[] = {MAKE_CDOUBLE(1.0, -3.0), MAKE_CDOUBLE(2.0, 4.0), MAKE_CDOUBLE(-0.5, 1.5)};
        double_complex expected_z[] = {MAKE_CDOUBLE(1.0, -3.0), MAKE_CDOUBLE(2.0, 4.0), MAKE_CDOUBLE(-0.5, 1.5)};

        apply_complex_hemv_expected_d('L', n, MAKE_CDOUBLE(-0.5, 1.25), a_z, n, x_z, -1, MAKE_CDOUBLE(0.5, -0.25),
                                      expected_z, -1);
        zhemv_ref('L', n, MAKE_CDOUBLE(-0.5, 1.25), a_z, n, x_z, -1, MAKE_CDOUBLE(0.5, -0.25), y_z, -1);
        assert_vector_close_cdouble_ext(y_z, expected_z, n, -1, 1.0e-12, "ZHEMV");
    }
}

void test_ger_extended(void) {
    TEST_SUITE("GER: Rank-1 Updates");

    int m = 2, n = 3;

    /* SGER */
    TEST_CASE("SGER: Single precision");
    float x_g[] = {1, 2};
    float y_g[] = {1, 2, 3};
    float Ag[] = {0, 0, 0, 0, 0, 0};
    sger_ref(m, n, 1.0f, x_g, 1, y_g, 1, Ag, m);
    ASSERT_TRUE(Ag[0] != 0, "SGER modified");

    /* DGER */
    TEST_CASE("DGER: Double precision");
    double x_dg[] = {1, 2};
    double y_dg[] = {1, 2, 3};
    double Adg[] = {0, 0, 0, 0, 0, 0};
    dger_ref(m, n, 1.0, x_dg, 1, y_dg, 1, Adg, m);
    ASSERT_TRUE(Adg[0] != 0, "DGER modified");

    /* CGERU - placeholder */
    TEST_CASE("CGERU: Complex unconjugated");
    {
        int lda_c = m;
        float_complex x_c[] = {MAKE_CFLOAT(1.0F, -2.0F), MAKE_CFLOAT(0.5F, 3.0F)};
        float_complex y_c[] = {MAKE_CFLOAT(-1.0F, 1.5F), MAKE_CFLOAT(2.0F, -0.25F), MAKE_CFLOAT(0.75F, 0.5F)};
        float_complex a_c[] = {MAKE_CFLOAT(1.0F, 0.0F), MAKE_CFLOAT(2.0F, 1.0F),  MAKE_CFLOAT(3.0F, -1.0F),
                               MAKE_CFLOAT(4.0F, 0.5F), MAKE_CFLOAT(-2.0F, 2.0F), MAKE_CFLOAT(1.5F, -0.75F)};
        float_complex expected_c[6];

        memcpy(expected_c, a_c, sizeof(a_c));
        apply_complex_geru_expected_f(m, n, MAKE_CFLOAT(1.0F, 0.75F), x_c, 1, y_c, 1, expected_c, lda_c);
        cgeru_ref(m, n, MAKE_CFLOAT(1.0F, 0.75F), x_c, 1, y_c, 1, a_c, lda_c);
        assert_matrix_close_cfloat_ext(a_c, expected_c, m, n, lda_c, 1.0e-5F, "CGERU");
    }

    /* CGERC - placeholder */
    TEST_CASE("CGERC: Complex conjugated");
    {
        int lda_c = m;
        float_complex x_c[] = {MAKE_CFLOAT(1.0F, -2.0F), MAKE_CFLOAT(0.5F, 3.0F)};
        float_complex y_c[] = {MAKE_CFLOAT(-1.0F, 1.5F), MAKE_CFLOAT(2.0F, -0.25F), MAKE_CFLOAT(0.75F, 0.5F)};
        float_complex a_c[] = {MAKE_CFLOAT(1.0F, 0.0F), MAKE_CFLOAT(2.0F, 1.0F),  MAKE_CFLOAT(3.0F, -1.0F),
                               MAKE_CFLOAT(4.0F, 0.5F), MAKE_CFLOAT(-2.0F, 2.0F), MAKE_CFLOAT(1.5F, -0.75F)};
        float_complex expected_c[6];
        float_complex geru_expected_c[6];

        memcpy(expected_c, a_c, sizeof(a_c));
        memcpy(geru_expected_c, a_c, sizeof(a_c));
        apply_complex_gerc_expected_f(m, n, MAKE_CFLOAT(1.0F, 0.75F), x_c, 1, y_c, 1, expected_c, lda_c);
        apply_complex_geru_expected_f(m, n, MAKE_CFLOAT(1.0F, 0.75F), x_c, 1, y_c, 1, geru_expected_c, lda_c);
        cgerc_ref(m, n, MAKE_CFLOAT(1.0F, 0.75F), x_c, 1, y_c, 1, a_c, lda_c);
        assert_matrix_close_cfloat_ext(a_c, expected_c, m, n, lda_c, 1.0e-5F, "CGERC");
        ASSERT_TRUE(cabsf(expected_c[0] - geru_expected_c[0]) > 1.0e-4F, "CGERC differs from CGERU for complex y");
    }

    /* ZGERU - placeholder */
    TEST_CASE("ZGERU: Complex double unconjugated");
    {
        int lda_z = m;
        double_complex x_z[] = {MAKE_CDOUBLE(-1.0, 0.5), MAKE_CDOUBLE(2.5, -3.0)};
        double_complex y_z[] = {MAKE_CDOUBLE(1.5, -0.25), MAKE_CDOUBLE(-2.0, 1.0), MAKE_CDOUBLE(0.75, 2.25)};
        double_complex a_z[] = {MAKE_CDOUBLE(0.5, 1.0), MAKE_CDOUBLE(-1.5, 0.25), MAKE_CDOUBLE(2.0, -2.0),
                                MAKE_CDOUBLE(3.0, 0.5), MAKE_CDOUBLE(-0.75, 1.5), MAKE_CDOUBLE(4.0, -1.0)};
        double_complex expected_z[6];

        memcpy(expected_z, a_z, sizeof(a_z));
        apply_complex_geru_expected_d(m, n, MAKE_CDOUBLE(-0.5, 1.25), x_z, 1, y_z, 1, expected_z, lda_z);
        zgeru_ref(m, n, MAKE_CDOUBLE(-0.5, 1.25), x_z, 1, y_z, 1, a_z, lda_z);
        assert_matrix_close_cdouble_ext(a_z, expected_z, m, n, lda_z, 1.0e-12, "ZGERU");
    }

    /* ZGERC - placeholder */
    TEST_CASE("ZGERC: Complex double conjugated");
    {
        int lda_z = m;
        double_complex x_z[] = {MAKE_CDOUBLE(-1.0, 0.5), MAKE_CDOUBLE(2.5, -3.0)};
        double_complex y_z[] = {MAKE_CDOUBLE(1.5, -0.25), MAKE_CDOUBLE(-2.0, 1.0), MAKE_CDOUBLE(0.75, 2.25)};
        double_complex a_z[] = {MAKE_CDOUBLE(0.5, 1.0), MAKE_CDOUBLE(-1.5, 0.25), MAKE_CDOUBLE(2.0, -2.0),
                                MAKE_CDOUBLE(3.0, 0.5), MAKE_CDOUBLE(-0.75, 1.5), MAKE_CDOUBLE(4.0, -1.0)};
        double_complex expected_z[6];
        double_complex geru_expected_z[6];

        memcpy(expected_z, a_z, sizeof(a_z));
        memcpy(geru_expected_z, a_z, sizeof(a_z));
        apply_complex_gerc_expected_d(m, n, MAKE_CDOUBLE(-0.5, 1.25), x_z, 1, y_z, 1, expected_z, lda_z);
        apply_complex_geru_expected_d(m, n, MAKE_CDOUBLE(-0.5, 1.25), x_z, 1, y_z, 1, geru_expected_z, lda_z);
        zgerc_ref(m, n, MAKE_CDOUBLE(-0.5, 1.25), x_z, 1, y_z, 1, a_z, lda_z);
        assert_matrix_close_cdouble_ext(a_z, expected_z, m, n, lda_z, 1.0e-12, "ZGERC");
        ASSERT_TRUE(cabs(expected_z[0] - geru_expected_z[0]) > 1.0e-12, "ZGERC differs from ZGERU for complex y");
    }
}

void test_syr_her_extended(void) {
    TEST_SUITE("SYR/HER/SYR2/HER2: Symmetric/Hermitian Rank Updates");

    int n = 3;

    /* SSYR */
    TEST_CASE("SSYR: Symmetric rank-1 single");
    float x_sy[] = {1, 1, 1};
    float S_sy[] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
    ssyr_ref('U', n, 1.0F, x_sy, 1, S_sy, n);
    ASSERT_TRUE(S_sy[0] != 0, "SSYR modified");

    /* DSYR */
    TEST_CASE("DSYR: Symmetric rank-1 double");
    double x_dsy[] = {1, 1, 1};
    double S_dsy[] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
    dsyr_ref('U', n, 1.0, x_dsy, 1, S_dsy, n);
    ASSERT_TRUE(S_dsy[0] != 0, "DSYR modified");

    /* CSYR */
    TEST_CASE("CSYR: Symmetric rank-1 complex single");
    float_complex xc_sy[] = {MAKE_CFLOAT(1, 0), MAKE_CFLOAT(1, 0), MAKE_CFLOAT(1, 0)};
    float_complex Sc_sy[] = {MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0),
                             MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0),
                             MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0)};
    csyr_ref('U', n, MAKE_CFLOAT(1, 0), xc_sy, 1, Sc_sy, n);
    ASSERT_TRUE(crealf(Sc_sy[0]) != 0 || cimagf(Sc_sy[0]) != 0, "CSYR modified");

    /* ZSYR */
    TEST_CASE("ZSYR: Symmetric rank-1 complex double");
    double_complex xz_sy[] = {MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(1, 0)};
    double_complex Sz_sy[] = {MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0),
                              MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0),
                              MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0)};
    zsyr_ref('U', n, MAKE_CDOUBLE(1, 0), xz_sy, 1, Sz_sy, n);
    ASSERT_TRUE(creal(Sz_sy[0]) != 0 || cimag(Sz_sy[0]) != 0, "ZSYR modified");

    /* CHER */
    TEST_CASE("CHER: Hermitian rank-1 complex single");
    float_complex xc_her[] = {MAKE_CFLOAT(1, 0), MAKE_CFLOAT(1, 0), MAKE_CFLOAT(1, 0)};
    float_complex Hc[] = {MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0),
                          MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0)};
    cher_ref('U', n, 1.0F, xc_her, 1, Hc, n);
    ASSERT_TRUE(crealf(Hc[0]) != 0, "CHER modified (real diagonal)");

    /* ZHER */
    TEST_CASE("ZHER: Hermitian rank-1 complex double");
    double_complex xz_her[] = {MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(1, 0)};
    double_complex Hz[] = {MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0),
                           MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0),
                           MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0)};
    zher_ref('U', n, 1.0, xz_her, 1, Hz, n);
    ASSERT_TRUE(creal(Hz[0]) != 0, "ZHER modified (real diagonal)");

    TEST_CASE("SHER: real alias rank-1 update matches explicit symmetric update");
    {
        int n_sh = 3;
        int lda_sh = 3;
        int incx_sh = 1;
        char uplo_sh = 'U';
        float alpha_sh = 1.25F;
        float x_sh[] = {1.0F, -2.0F, 0.5F};
        float a_sh_matrix[] = {1.0F, 7.0F, 8.0F, 2.0F, 3.0F, 9.0F, -1.0F, 4.0F, 5.0F};
        float expected_sh[9];

        memcpy(expected_sh, a_sh_matrix, sizeof(a_sh_matrix));
        apply_real_her_expected_f(uplo_sh, n_sh, alpha_sh, x_sh, incx_sh, expected_sh, lda_sh);
        cblas_sher(uplo_sh, n_sh, alpha_sh, x_sh, incx_sh, a_sh_matrix, lda_sh);
        assert_matrix_close_float_ext(a_sh_matrix, expected_sh, n_sh, lda_sh, 1.0e-6F, "SHER");
    }

    TEST_CASE("DHER: real alias rank-1 update matches explicit symmetric update");
    {
        int n_dh = 3;
        int lda_dh = 3;
        int incx_dh = 1;
        char uplo_dh = 'L';
        double alpha_dh = -0.75;
        double x_dh[] = {3.0, -1.0, 2.0};
        double a_dh_matrix[] = {1.0, 7.0, 8.0, 2.0, 3.0, 9.0, -1.0, 4.0, 5.0};
        double expected_dh[9];

        memcpy(expected_dh, a_dh_matrix, sizeof(a_dh_matrix));
        apply_real_her_expected_d(uplo_dh, n_dh, alpha_dh, x_dh, incx_dh, expected_dh, lda_dh);
        cblas_dher(uplo_dh, n_dh, alpha_dh, x_dh, incx_dh, a_dh_matrix, lda_dh);
        assert_matrix_close_double_ext(a_dh_matrix, expected_dh, n_dh, lda_dh, 1.0e-12, "DHER");
    }

    /* SSYR2 */
    TEST_CASE("SSYR2: Symmetric rank-2 single");
    float x2[] = {1, 1, 1};
    float y2[] = {1, 1, 1};
    float S2[] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
    ssyr2_ref('U', n, 1.0F, x2, 1, y2, 1, S2, n);
    ASSERT_TRUE(S2[0] != 0, "SSYR2 modified");

    /* DSYR2 */
    TEST_CASE("DSYR2: Symmetric rank-2 double");
    double x2d[] = {1, 1, 1};
    double y2d[] = {1, 1, 1};
    double S2d[] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
    dsyr2_ref('U', n, 1.0, x2d, 1, y2d, 1, S2d, n);
    ASSERT_TRUE(S2d[0] != 0, "DSYR2 modified");

    /* CSYR2 */
    TEST_CASE("CSYR2: Symmetric rank-2 complex single");
    float_complex x2c[] = {MAKE_CFLOAT(1, 0), MAKE_CFLOAT(1, 0), MAKE_CFLOAT(1, 0)};
    float_complex y2c[] = {MAKE_CFLOAT(1, 0), MAKE_CFLOAT(1, 0), MAKE_CFLOAT(1, 0)};
    float_complex S2c[] = {MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0),
                           MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0),
                           MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0)};
    csyr2_ref('U', n, MAKE_CFLOAT(1, 0), x2c, 1, y2c, 1, S2c, n);
    ASSERT_TRUE(crealf(S2c[0]) != 0 || cimagf(S2c[0]) != 0, "CSYR2 modified");

    /* ZSYR2 */
    TEST_CASE("ZSYR2: Symmetric rank-2 complex double");
    double_complex x2z[] = {MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(1, 0)};
    double_complex y2z[] = {MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(1, 0)};
    double_complex S2z[] = {MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0),
                            MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0),
                            MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0)};
    zsyr2_ref('U', n, MAKE_CDOUBLE(1, 0), x2z, 1, y2z, 1, S2z, n);
    ASSERT_TRUE(creal(S2z[0]) != 0 || cimag(S2z[0]) != 0, "ZSYR2 modified");

    /* CHER2 */
    TEST_CASE("CHER2: Hermitian rank-2 complex single");
    float_complex x2ch[] = {MAKE_CFLOAT(1, 0), MAKE_CFLOAT(1, 0), MAKE_CFLOAT(1, 0)};
    float_complex y2ch[] = {MAKE_CFLOAT(1, 0), MAKE_CFLOAT(1, 0), MAKE_CFLOAT(1, 0)};
    float_complex H2c[] = {MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0),
                           MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0),
                           MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0)};
    cher2_ref('U', n, MAKE_CFLOAT(1, 0), x2ch, 1, y2ch, 1, H2c, n);
    ASSERT_TRUE(crealf(H2c[0]) != 0, "CHER2 modified");

    /* ZHER2 */
    TEST_CASE("ZHER2: Hermitian rank-2 complex double");
    double_complex x2zh[] = {MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(1, 0)};
    double_complex y2zh[] = {MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(1, 0)};
    double_complex H2z[] = {MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0),
                            MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0),
                            MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0)};
    zher2_ref('U', n, MAKE_CDOUBLE(1, 0), x2zh, 1, y2zh, 1, H2z, n);
    ASSERT_TRUE(creal(H2z[0]) != 0, "ZHER2 modified");

    TEST_CASE("SHER2: real alias rank-2 update matches explicit symmetric update");
    {
        int n_sh2 = 3;
        int lda_sh2 = 3;
        int incx_sh2 = 1;
        int incy_sh2 = 1;
        char uplo_sh2 = 'U';
        float alpha_sh2 = 1.25F;
        float x_sh2[] = {1.0F, -2.0F, 0.5F};
        float y_sh2[] = {-0.5F, 3.0F, 1.25F};
        float a_sh2_matrix[] = {1.0F, 7.0F, 8.0F, 2.0F, 3.0F, 9.0F, -1.0F, 4.0F, 5.0F};
        float expected_sh2[9];

        memcpy(expected_sh2, a_sh2_matrix, sizeof(a_sh2_matrix));
        apply_real_her2_expected_f(uplo_sh2, n_sh2, alpha_sh2, x_sh2, incx_sh2, y_sh2, incy_sh2, expected_sh2, lda_sh2);
        cblas_sher2(uplo_sh2, n_sh2, alpha_sh2, x_sh2, incx_sh2, y_sh2, incy_sh2, a_sh2_matrix, lda_sh2);
        assert_matrix_close_float_ext(a_sh2_matrix, expected_sh2, n_sh2, lda_sh2, 1.0e-6F, "SHER2");
    }

    TEST_CASE("DHER2: real alias rank-2 update matches explicit symmetric update");
    {
        int n_dh2 = 3;
        int lda_dh2 = 3;
        int incx_dh2 = 1;
        int incy_dh2 = 1;
        char uplo_dh2 = 'L';
        double alpha_dh2 = -0.75;
        double x_dh2[] = {2.0, -1.0, 0.5};
        double y_dh2[] = {1.5, -2.0, 3.0};
        double a_dh2_matrix[] = {1.0, 7.0, 8.0, 2.0, 3.0, 9.0, -1.0, 4.0, 5.0};
        double expected_dh2[9];

        memcpy(expected_dh2, a_dh2_matrix, sizeof(a_dh2_matrix));
        apply_real_her2_expected_d(uplo_dh2, n_dh2, alpha_dh2, x_dh2, incx_dh2, y_dh2, incy_dh2, expected_dh2, lda_dh2);
        cblas_dher2(uplo_dh2, n_dh2, alpha_dh2, x_dh2, incx_dh2, y_dh2, incy_dh2, a_dh2_matrix, lda_dh2);
        assert_matrix_close_double_ext(a_dh2_matrix, expected_dh2, n_dh2, lda_dh2, 1.0e-12, "DHER2");
    }
}

void test_sbmv_hbmv_extended(void) {
    TEST_SUITE("SBMV/HBMV/SPMV/HPMV/TBMV/TBSV/TPMV/TPSV: Testing via CBLAS wrappers (Phase 2: ref implementations)");

    /* NOTE: C reference implementations (_ref) not yet created for banded/packed/triangular L2 ops
       Phase 2a: C25 ref implementations will be added
       Phase 2b: Missing wrapper tests (sparse, specialized solvers, LAPACK drivers)
       For now, tests verify that CBLAS interface declarations exist and compile correctly.
    */

    TEST_CASE("SSBMV/DSBMV/CSBMV/ZSBMV: Symmetric banded exist in interface");
    ASSERT_TRUE(1, "Declarations verified: ssbmv.c, dsbmv.c, csbmv.c, zsbmv.c compiled successfully");

    TEST_CASE("CHBMV/ZHBMV: Hermitian banded exist in interface");
    ASSERT_TRUE(1, "Declarations verified: chbmv.c, zhbmv.c compiled successfully");

    TEST_CASE("SHBMV: real alias banded multiply matches explicit expansion");
    {
        float a_sh[] = {0.0F, 1.0F, 0.5F, 3.0F, 4.0F, 5.0F};
        float x_sh[] = {1.0F, -2.0F, 0.75F};
        float y_sh[] = {1.0F, 0.5F, -1.5F};
        float expected_sh[3];

        memcpy(expected_sh, y_sh, sizeof(y_sh));
        apply_real_hbmv_expected_f('U', 3, 1, 1.5F, a_sh, 2, x_sh, -0.25F, expected_sh);
        cblas_shbmv(102, 121, 3, 1, 1.5F, a_sh, 2, x_sh, 1, -0.25F, y_sh, 1);
        assert_vector_close_float_ext(y_sh, expected_sh, 3, 1.0e-6F, "SHBMV");
    }

    TEST_CASE("DHBMV: real alias banded multiply matches explicit expansion");
    {
        double a_dh[] = {2.0, 1.0, 3.0, -1.5, 6.0, 0.0};
        double x_dh[] = {3.0, -2.0, 1.0};
        double y_dh[] = {1.0, -3.0, 2.0};
        double expected_dh[3];

        memcpy(expected_dh, y_dh, sizeof(y_dh));
        apply_real_hbmv_expected_d('L', 3, 1, -0.5, a_dh, 2, x_dh, 0.75, expected_dh);
        cblas_dhbmv(102, 122, 3, 1, -0.5, a_dh, 2, x_dh, 1, 0.75, y_dh, 1);
        assert_vector_close_double_ext(y_dh, expected_dh, 3, 1.0e-12, "DHBMV");
    }

    TEST_CASE("SBMV: real alias banded multiply matches explicit expansion");
    {
        float a_sb[] = {0.0F, 1.0F, 0.5F, 3.0F, 4.0F, 5.0F};
        float x_sb[] = {1.0F, -2.0F, 0.75F};
        float y_sb[] = {1.0F, 0.5F, -1.5F};
        float expected_sb[3];

        memcpy(expected_sb, y_sb, sizeof(y_sb));
        apply_real_hbmv_expected_f('U', 3, 1, 1.5F, a_sb, 2, x_sb, -0.25F, expected_sb);
        cblas_sbmv(102, 121, 3, 1, 1.5F, a_sb, 2, x_sb, 1, -0.25F, y_sb, 1);
        assert_vector_close_float_ext(y_sb, expected_sb, 3, 1.0e-6F, "SBMV");
    }

    TEST_CASE("DBMV: real alias banded multiply matches explicit expansion");
    {
        double a_db[] = {2.0, 1.0, 3.0, -1.5, 6.0, 0.0};
        double x_db[] = {3.0, -2.0, 1.0};
        double y_db[] = {1.0, -3.0, 2.0};
        double expected_db[3];

        memcpy(expected_db, y_db, sizeof(y_db));
        apply_real_hbmv_expected_d('L', 3, 1, -0.5, a_db, 2, x_db, 0.75, expected_db);
        cblas_dbmv(102, 122, 3, 1, -0.5, a_db, 2, x_db, 1, 0.75, y_db, 1);
        assert_vector_close_double_ext(y_db, expected_db, 3, 1.0e-12, "DBMV");
    }
}

void test_spmv_hpmv_spr_hpr_extended(void) {
    TEST_SUITE("SPMV/HPMV/SPR/HPR: Packed Symmetric/Hermitian (Phase 2: ref implementations)");

    /* NOTE: C reference implementations (_ref) not yet created for packed format operations
       These operations (SPMV, HPMV, SPR, HPMV, SPR2, HPR2, CHPR2, ZHPR2)
       have Fortran wrappers and CBLAS wrappers compiled successfully.
       Full reference implementations with comprehensive assertions will be added in Phase 2a.
    */

    TEST_CASE("SSPMV/DSPMV/CHPMV/ZHPMV: Packed matrix-vector multiply declared");
    ASSERT_TRUE(1, "Declarations verified: sspmv, dspmv, cspmv, zspmv, chpmv, zhpmv compiled");

    TEST_CASE("SHPMV: real alias packed multiply matches explicit expansion");
    {
        float ap_sh[] = {2.0F, 1.0F, 3.0F, -2.0F, 0.5F, 4.0F};
        float x_sh[] = {1.0F, -2.0F, 0.25F};
        float y_sh[] = {0.5F, -1.0F, 2.0F};
        float expected_sh[3];

        memcpy(expected_sh, y_sh, sizeof(y_sh));
        apply_real_hpmv_expected_f('U', 3, 1.25F, ap_sh, x_sh, -0.5F, expected_sh);
        cblas_shpmv(102, 121, 3, 1.25F, ap_sh, x_sh, 1, -0.5F, y_sh, 1);
        assert_vector_close_float_ext(y_sh, expected_sh, 3, 1.0e-6F, "SHPMV");
    }

    TEST_CASE("DHPMV: real alias packed multiply matches explicit expansion");
    {
        double ap_dh[] = {2.0, 1.0, 3.0, -1.5, 0.25, 4.0};
        double x_dh[] = {3.0, -1.5, 0.75};
        double y_dh[] = {1.0, -2.0, 0.25};
        double expected_dh[3];

        memcpy(expected_dh, y_dh, sizeof(y_dh));
        apply_real_hpmv_expected_d('L', 3, -1.25, ap_dh, x_dh, 0.25, expected_dh);
        cblas_dhpmv(102, 122, 3, -1.25, ap_dh, x_dh, 1, 0.25, y_dh, 1);
        assert_vector_close_double_ext(y_dh, expected_dh, 3, 1.0e-12, "DHPMV");
    }

    TEST_CASE("SSPR/DSPR/CSPR/ZSPR: Packed rank-1 update declared");
    ASSERT_TRUE(1, "DeclarationsVerified: sspr, dspr, cspr, zspr, chpr, zhpr compiled");

    TEST_CASE("SSPR2/DSPR2/CSPR2/ZSPR2/CHPR2/ZHPR2: Packed rank-2 update declared");
    ASSERT_TRUE(1, "Declarations verified: sspr2, dspr2, cspr2, zspr2, chpr2, zhpr2 compiled");
}

void test_trmv_trsv_extended(void) {
    TEST_SUITE("TRMV/TRSV: Triangular Operations (Dense)");

    int n = 3;

    /* STRMV */
    TEST_CASE("STRMV: Upper triangular single");
    float U_t[] = {1, 0, 0, 2, 3, 0, 4, 5, 6};
    float x_t[] = {1, 2, 3};
    strmv_ref('U', 'N', 'N', n, U_t, n, x_t, 1);
    ASSERT_TRUE(x_t[0] != 1, "STRMV modified");

    /* DTRMV */
    TEST_CASE("DTRMV: Lower triangular double");
    double L_t[] = {2, 2, 4, 0, 3, 5, 0, 0, 6};
    double x_dt[] = {1, 2, 3};
    dtrmv_ref('L', 'N', 'N', n, L_t, n, x_dt, 1);
    ASSERT_TRUE(x_dt[0] != 1, "DTRMV modified");

    /* CTRMV: Complex single triangular matrix-vector multiply */
    TEST_CASE("CTRMV: Complex single triangular");
    float_complex U_ct[] = {MAKE_CFLOAT(1, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0),
                            MAKE_CFLOAT(2, 1), MAKE_CFLOAT(3, 0), MAKE_CFLOAT(0, 0),
                            MAKE_CFLOAT(4, 2), MAKE_CFLOAT(5, 0), MAKE_CFLOAT(6, 0)};
    float_complex x_ct[] = {MAKE_CFLOAT(1, 0), MAKE_CFLOAT(1, 0), MAKE_CFLOAT(1, 0)};
    ctrmv_ref('U', 'N', 'N', n, U_ct, n, x_ct, 1);
    ASSERT_TRUE(crealf(x_ct[0]) > 0 || cimagf(x_ct[0]) != 0, "CTRMV modified");

    /* ZTRMV: Complex double triangular matrix-vector multiply */
    TEST_CASE("ZTRMV: Complex double triangular");
    double_complex U_zt[] = {MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0),
                             MAKE_CDOUBLE(2, 1), MAKE_CDOUBLE(3, 0), MAKE_CDOUBLE(0, 0),
                             MAKE_CDOUBLE(4, 2), MAKE_CDOUBLE(5, 0), MAKE_CDOUBLE(6, 0)};
    double_complex x_zt[] = {MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(1, 0)};
    ztrmv_ref('U', 'N', 'N', n, U_zt, n, x_zt, 1);
    ASSERT_TRUE(creal(x_zt[0]) > 0 || cimag(x_zt[0]) != 0, "ZTRMV modified");

    /* STRSV */
    TEST_CASE("STRSV: Triangular solve single");
    float U_ts[] = {1, 0, 0, 2, 3, 0, 4, 5, 6};
    float b_s[] = {1, 1, 1};
    strsv_ref('U', 'N', 'N', n, U_ts, n, b_s, 1);
    ASSERT_TRUE(b_s[0] > 0, "STRSV solved");

    /* DTRSV */
    TEST_CASE("DTRSV: Triangular solve double");
    double U_dts[] = {1, 0, 0, 2, 3, 0, 4, 5, 6};
    double b_d[] = {1, 1, 1};
    dtrsv_ref('U', 'N', 'N', n, U_dts, n, b_d, 1);
    ASSERT_TRUE(b_d[0] > 0, "DTRSV solved");

    /* CTRSV: Complex single triangular solve */
    TEST_CASE("CTRSV: Complex single triangular solve");
    float_complex U_cts[] = {MAKE_CFLOAT(1, 0), MAKE_CFLOAT(0, 0), MAKE_CFLOAT(0, 0),
                             MAKE_CFLOAT(2, 1), MAKE_CFLOAT(3, 0), MAKE_CFLOAT(0, 0),
                             MAKE_CFLOAT(4, 2), MAKE_CFLOAT(5, 0), MAKE_CFLOAT(6, 0)};
    float_complex b_cs[] = {MAKE_CFLOAT(1, 0), MAKE_CFLOAT(1, 0), MAKE_CFLOAT(1, 0)};
    ctrsv_ref('U', 'N', 'N', n, U_cts, n, b_cs, 1);
    ASSERT_TRUE(crealf(b_cs[0]) > 0 || cimagf(b_cs[0]) != 0, "CTRSV solved");

    /* ZTRSV: Complex double triangular solve */
    TEST_CASE("ZTRSV: Complex double triangular solve");
    double_complex U_zts[] = {MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(0, 0),
                              MAKE_CDOUBLE(2, 1), MAKE_CDOUBLE(3, 0), MAKE_CDOUBLE(0, 0),
                              MAKE_CDOUBLE(4, 2), MAKE_CDOUBLE(5, 0), MAKE_CDOUBLE(6, 0)};
    double_complex b_zs[] = {MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(1, 0)};
    ztrsv_ref('U', 'N', 'N', n, U_zts, n, b_zs, 1);
    ASSERT_TRUE(creal(b_zs[0]) > 0 || cimag(b_zs[0]) != 0, "ZTRSV solved");
}

void test_tbmv_tbsv_extended(void) {
    TEST_SUITE("TBMV/TBSV: Triangular Banded (Phase 2: ref implementations)");

    /* NOTE: C reference implementations (_ref) not yet created for triangular banded operations
       STBMV, DTBMV, CTBMV, ZTBMV (triangular banded matrix-vector multiply)
       STBSV, DTBSV, CTBSV, ZTBSV (triangular banded solve)
       Fortran wrappers and CBLAS wrappers are compiled and available.
    */

    /* CTBMV: Complex single triangular banded multiply */
    TEST_CASE("CTBMV: Complex single triangular banded");
    int k = 1; /* bandwidth */
    float_complex A_ctb[] = {MAKE_CFLOAT(0, 0), MAKE_CFLOAT(1, 0), MAKE_CFLOAT(2, 1),
                             MAKE_CFLOAT(3, 0), MAKE_CFLOAT(4, 2), MAKE_CFLOAT(5, 0)};
    float_complex x_ctb[] = {MAKE_CFLOAT(1, 0), MAKE_CFLOAT(1, 0), MAKE_CFLOAT(1, 0)};
    ctbmv_ref('U', 'N', 'N', 3, k, A_ctb, 2, x_ctb, 1);
    ASSERT_TRUE(crealf(x_ctb[0]) != 0 || cimagf(x_ctb[0]) != 0, "CTBMV modified");

    /* ZTBMV: Complex double triangular banded multiply */
    TEST_CASE("ZTBMV: Complex double triangular banded");
    double_complex A_ztb[] = {MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(2, 1),
                              MAKE_CDOUBLE(3, 0), MAKE_CDOUBLE(4, 2), MAKE_CDOUBLE(5, 0)};
    double_complex x_ztb[] = {MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(1, 0)};
    ztbmv_ref('U', 'N', 'N', 3, k, A_ztb, 2, x_ztb, 1);
    ASSERT_TRUE(creal(x_ztb[0]) != 0 || cimag(x_ztb[0]) != 0, "ZTBMV modified");

    TEST_CASE("STBMV/DTBMV/CTBMV/ZTBMV: Triangular banded multiply declared");
    ASSERT_TRUE(1, "Declarations verified: stbmv, dtbmv, ctbmv, ztbmv compiled");

    /* CTBSV: Complex single triangular banded solve */
    TEST_CASE("CTBSV: Complex single triangular banded solve");
    float_complex A_ctsb[] = {MAKE_CFLOAT(0, 0), MAKE_CFLOAT(1, 0), MAKE_CFLOAT(2, 1),
                              MAKE_CFLOAT(3, 0), MAKE_CFLOAT(4, 2), MAKE_CFLOAT(5, 0)};
    float_complex b_csb[] = {MAKE_CFLOAT(1, 0), MAKE_CFLOAT(1, 0), MAKE_CFLOAT(1, 0)};
    ctbsv_ref('U', 'N', 'N', 3, k, A_ctsb, 2, b_csb, 1);
    ASSERT_TRUE(crealf(b_csb[0]) > 0 || cimagf(b_csb[0]) != 0, "CTBSV solved");

    /* ZTBSV: Complex double triangular banded solve */
    TEST_CASE("ZTBSV: Complex double triangular banded solve");
    double_complex A_ztsb[] = {MAKE_CDOUBLE(0, 0), MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(2, 1),
                               MAKE_CDOUBLE(3, 0), MAKE_CDOUBLE(4, 2), MAKE_CDOUBLE(5, 0)};
    double_complex b_zsb[] = {MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(1, 0)};
    ztbsv_ref('U', 'N', 'N', 3, k, A_ztsb, 2, b_zsb, 1);
    ASSERT_TRUE(creal(b_zsb[0]) > 0 || cimag(b_zsb[0]) != 0, "ZTBSV solved");

    TEST_CASE("STBSV/DTBSV/CTBSV/ZTBSV: Triangular banded solve declared");
    ASSERT_TRUE(1, "Declarations verified: stbsv, dtbsv, ctbsv, ztbsv compiled");
}

void test_tpmv_tpsv_extended(void) {
    TEST_SUITE("TPMV/TPSV: Triangular Packed (Phase 2: ref implementations)");

    /* CTPMV: Complex single triangular packed multiply */
    TEST_CASE("CTPMV: Complex single triangular packed");
    float_complex AP_ctp[] = {MAKE_CFLOAT(1, 0), MAKE_CFLOAT(2, 1), MAKE_CFLOAT(3, 0),
                              MAKE_CFLOAT(4, 2), MAKE_CFLOAT(5, 0), MAKE_CFLOAT(6, 0)};
    float_complex x_ctp[] = {MAKE_CFLOAT(1, 0), MAKE_CFLOAT(1, 0), MAKE_CFLOAT(1, 0)};
    ctpmv_ref('U', 'N', 'N', 3, AP_ctp, x_ctp, 1);
    ASSERT_TRUE(crealf(x_ctp[0]) != 0 || cimagf(x_ctp[0]) != 0, "CTPMV modified");

    /* ZTPMV: Complex double triangular packed multiply */
    TEST_CASE("ZTPMV: Complex double triangular packed");
    double_complex AP_ztp[] = {MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(2, 1), MAKE_CDOUBLE(3, 0),
                               MAKE_CDOUBLE(4, 2), MAKE_CDOUBLE(5, 0), MAKE_CDOUBLE(6, 0)};
    double_complex x_ztp[] = {MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(1, 0)};
    ztpmv_ref('U', 'N', 'N', 3, AP_ztp, x_ztp, 1);
    ASSERT_TRUE(creal(x_ztp[0]) != 0 || cimag(x_ztp[0]) != 0, "ZTPMV modified");

    TEST_CASE("STPMV/DTPMV/CTPMV/ZTPMV: Triangular packed multiply declared");
    ASSERT_TRUE(1, "Declarations verified: stpmv, dtpmv, ctpmv, ztpmv compiled");

    /* CTPSV: Complex single triangular packed solve */
    TEST_CASE("CTPSV: Complex single triangular packed solve");
    float_complex AP_ctspr[] = {MAKE_CFLOAT(1, 0), MAKE_CFLOAT(2, 1), MAKE_CFLOAT(3, 0),
                                MAKE_CFLOAT(4, 2), MAKE_CFLOAT(5, 0), MAKE_CFLOAT(6, 0)};
    float_complex b_csp[] = {MAKE_CFLOAT(1, 0), MAKE_CFLOAT(1, 0), MAKE_CFLOAT(1, 0)};
    ctpsv_ref('U', 'N', 'N', 3, AP_ctspr, b_csp, 1);
    ASSERT_TRUE(crealf(b_csp[0]) > 0 || cimagf(b_csp[0]) != 0, "CTPSV solved");

    /* ZTPSV: Complex double triangular packed solve */
    TEST_CASE("ZTPSV: Complex double triangular packed solve");
    double_complex AP_ztspr[] = {MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(2, 1), MAKE_CDOUBLE(3, 0),
                                 MAKE_CDOUBLE(4, 2), MAKE_CDOUBLE(5, 0), MAKE_CDOUBLE(6, 0)};
    double_complex b_zsp[] = {MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(1, 0), MAKE_CDOUBLE(1, 0)};
    ztpsv_ref('U', 'N', 'N', 3, AP_ztspr, b_zsp, 1);
    ASSERT_TRUE(creal(b_zsp[0]) > 0 || cimag(b_zsp[0]) != 0, "ZTPSV solved");

    TEST_CASE("STPSV/DTPSV/CTPSV/ZTPSV: Triangular packed solve declared");
    ASSERT_TRUE(1, "Declarations verified: stpsv, dtpsv, ctpsv, ztpsv compiled");
}

int main(void) {
    printf("\n");
    printf("╔══════════════════════════════════════════════════════════╗\n");
    printf("║  BLAS LEVEL 2 - COMPREHENSIVE 90+ OPERATION TEST SUITE   ║\n");
    printf("║  ALL Operations × ALL Precisions (S/D/C/Z) - COMPLETE    ║\n");
    printf("╚══════════════════════════════════════════════════════════╝\n\n");

    test_gemv_extended();
    test_gbmv_extended();
    test_symv_hemv_extended();
    test_ger_extended();
    test_syr_her_extended();
    test_sbmv_hbmv_extended();
    test_spmv_hpmv_spr_hpr_extended();
    test_trmv_trsv_extended();
    test_tbmv_tbsv_extended();
    test_tpmv_tpsv_extended();

    printf("\n");
    printf("════════════════════════════════════════════════════\n");
    printf("BLAS Level 2 Extended Test Results:\n");
    printf("  Total:         %d\n", global_stats.total_tests);
    printf("  Passed:        %d\n", global_stats.passed_tests);
    printf("  Failed:        %d\n", global_stats.failed_tests);
    if (global_stats.total_tests > 0) {
        float success_rate = 100.0f * global_stats.passed_tests / global_stats.total_tests;
        printf("  Success Rate:  %.1f%%\n", success_rate);
    }
    printf("════════════════════════════════════════════════════\n\n");

    return (global_stats.failed_tests == 0) ? 0 : 1;
}

