#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

enum {
    CBLAS_COL_MAJOR = 102,
    CBLAS_NO_TRANS = 111,
    CBLAS_CONJ_TRANS = 113,
    CBLAS_UPPER = 121,
    CBLAS_LOWER = 122
};

static double_complex zc(double real, double imag) {
    return cset(real, imag);
}

static void fail_message(const char *message) {
    fprintf(stderr, "  FAIL: %s\n", message);
    global_stats.failed_tests++;
    global_stats.total_tests++;
}

static double_complex herk_product_d(const double_complex *a, int lda, char trans, int row, int col, int index) {
    if (trans == 'N' || trans == 'n') {
        return a[row + (index * lda)] * conj(a[col + (index * lda)]);
    }

    return conj(a[index + (row * lda)]) * a[index + (col * lda)];
}

static void apply_herk_expected_d(char uplo, char trans, int n, int k, double alpha, const double_complex *a, int lda,
                                  double beta, double_complex *c, int ldc) {
    int upper = (uplo == 'U' || uplo == 'u');

    for (int col = 0; col < n; ++col) {
        int row_start = upper ? 0 : col;
        int row_end = upper ? col : (n - 1);

        for (int row = row_start; row <= row_end; ++row) {
            double_complex sum = zc(0.0, 0.0);

            for (int index = 0; index < k; ++index) {
                sum += herk_product_d(a, lda, trans, row, col, index);
            }

            if (row == col) {
                double diagonal = (alpha * creal(sum)) + (beta * creal(c[row + (col * ldc)]));
                c[row + (col * ldc)] = zc(diagonal, 0.0);
            } else {
                c[row + (col * ldc)] = (alpha * sum) + (beta * c[row + (col * ldc)]);
            }
        }
    }
}

static void assert_complex_close_d(double_complex actual, double_complex expected, double tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_DBL(creal(actual), creal(expected), tol, real_label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), tol, imag_label);
}

static void assert_real_diagonal_d(double_complex value, double tol, const char *label) {
    ASSERT_EQ_DBL(cimag(value), 0.0, tol, label);
}

static void assert_buffer_index_unchanged_d(const double_complex *actual, const double_complex *expected, int index,
                                            double tol, const char *label) {
    double real_diff = fabs(creal(actual[index]) - creal(expected[index]));
    double imag_diff = fabs(cimag(actual[index]) - cimag(expected[index]));

    if (real_diff > tol || imag_diff > tol) {
        char message[128];
        snprintf(message, sizeof(message), "%s index %d changed during subset update", label, index);
        fail_message(message);
        return;
    }

    ASSERT_TRUE(1, label);
}

static void test_zherk_subset_offset_upper(void) {
    TEST_SUITE("ZHERK basic v2");
    TEST_CASE("cblas_zherk: subset offset upper update preserves surrounding border");
    {
        const double tol = 1.0e-12;
        const int lda = 5;
        const int ldc = 6;
        const int a_offset = 1 + lda;
        const int c_offset = 2 + ldc;
        double_complex a_storage[25];
        double_complex c[30];
        double_complex expected[30];

        for (int i = 0; i < 25; ++i) {
            a_storage[i] = zc((double)(i + 1), (double)(30 - i));
        }
        for (int i = 0; i < 30; ++i) {
            c[i] = zc((double)(50 + i), (double)(80 - i));
        }

        memcpy(expected, c, sizeof(c));
        apply_herk_expected_d('U', 'N', 2, 3, 0.75, &a_storage[a_offset], lda, -0.5, &expected[c_offset], ldc);
        cblas_zherk(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 2, 3, 0.75, &a_storage[a_offset], lda, -0.5,
                    &c[c_offset], ldc);

        assert_complex_close_d(c[c_offset], expected[c_offset], tol, "subset diag00");
        assert_complex_close_d(c[c_offset + ldc], expected[c_offset + ldc], tol, "subset off01");
        ASSERT_EQ_DBL(creal(c[c_offset + 1 + ldc]), creal(expected[c_offset + 1 + ldc]), tol, "subset diag11 real");
        assert_real_diagonal_d(c[c_offset + 1 + ldc], tol, "subset diag11 imag zero");
        assert_buffer_index_unchanged_d(c, expected, c_offset - 1, tol, "subset outer border");
        assert_buffer_index_unchanged_d(c, expected, c_offset + 1, tol, "subset internal lower entry");
    }
}

static void test_zherk_subset_offset_lower_conj_trans(void) {
    TEST_CASE("cblas_zherk: subset offset lower conjugate-transpose keeps upper entry untouched");
    {
        const double tol = 1.0e-12;
        const int lda = 4;
        const int ldc = 5;
        const int a_offset = 1 + lda;
        const int c_offset = 1 + ldc;
        double_complex a_storage[20];
        double_complex c[25];
        double_complex expected[25];

        for (int i = 0; i < 20; ++i) {
            a_storage[i] = zc((double)(20 + i), (double)(15 - i));
        }
        for (int i = 0; i < 25; ++i) {
            c[i] = zc((double)(100 + i), (double)(40 - i));
        }

        memcpy(expected, c, sizeof(c));
        apply_herk_expected_d('L', 'C', 3, 2, 1.25, &a_storage[a_offset], lda, 0.5, &expected[c_offset], ldc);
        cblas_zherk(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_CONJ_TRANS, 3, 2, 1.25, &a_storage[a_offset], lda, 0.5,
                    &c[c_offset], ldc);

        assert_complex_close_d(c[c_offset], expected[c_offset], tol, "lower subset diag00");
        assert_complex_close_d(c[c_offset + 1], expected[c_offset + 1], tol, "lower subset row1col0");
        assert_real_diagonal_d(c[c_offset + 2 + (2 * ldc)], tol, "lower subset diag22 imag zero");
        assert_buffer_index_unchanged_d(c, expected, c_offset + ldc, tol, "lower subset internal upper entry");
        assert_buffer_index_unchanged_d(c, expected, c_offset - 1, tol, "lower subset left border");
    }
}

static void test_zherk_zero_n_subset_noop(void) {
    TEST_CASE("cblas_zherk: subset quick return on zero n leaves storage untouched");
    {
        const int lda = 4;
        const int ldc = 5;
        const int a_offset = 1 + lda;
        const int c_offset = 2 + ldc;
        double_complex a_storage[16];
        double_complex c[25];
        double_complex expected[25];

        for (int i = 0; i < 16; ++i) {
            a_storage[i] = zc((double)(5 + i), (double)(20 - i));
        }
        for (int i = 0; i < 25; ++i) {
            c[i] = zc((double)(70 + i), (double)(30 - i));
        }

        memcpy(expected, c, sizeof(c));
        cblas_zherk(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 0, 3, 2.0, &a_storage[a_offset], lda, -1.0,
                    &c[c_offset], ldc);

        assert_buffer_index_unchanged_d(c, expected, c_offset, 0.0, "zero n subset diag");
        assert_buffer_index_unchanged_d(c, expected, c_offset + ldc, 0.0, "zero n subset offdiag");
    }
}

static void test_zherk_zero_alpha_subset_scale(void) {
    TEST_CASE("cblas_zherk: subset zero alpha scales stored triangle and keeps diagonal real");
    {
        const double tol = 1.0e-12;
        const int lda = 5;
        const int ldc = 6;
        const int a_offset = 1 + (2 * lda);
        const int c_offset = 1 + (2 * ldc);
        double_complex a_storage[25];
        double_complex c[30];
        double_complex expected[30];

        for (int i = 0; i < 25; ++i) {
            a_storage[i] = zc((double)(11 + i), (double)(60 - i));
        }
        for (int i = 0; i < 30; ++i) {
            c[i] = zc((double)(150 + i), (double)(25 - i));
        }

        memcpy(expected, c, sizeof(c));
        apply_herk_expected_d('U', 'N', 2, 2, 0.0, &a_storage[a_offset], lda, -0.25, &expected[c_offset], ldc);
        cblas_zherk(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 2, 2, 0.0, &a_storage[a_offset], lda, -0.25,
                    &c[c_offset], ldc);

        assert_complex_close_d(c[c_offset], expected[c_offset], tol, "zero alpha subset diag00");
        assert_complex_close_d(c[c_offset + ldc], expected[c_offset + ldc], tol, "zero alpha subset off01");
        assert_real_diagonal_d(c[c_offset + 1 + ldc], tol, "zero alpha subset diag11 imag zero");
        assert_buffer_index_unchanged_d(c, expected, c_offset - 1, tol, "zero alpha subset border");
    }
}

int main(void) {
    srand(42);
    test_zherk_subset_offset_upper();
    test_zherk_subset_offset_lower_conj_trans();
    test_zherk_zero_n_subset_noop();
    test_zherk_zero_alpha_subset_scale();
    print_test_summary("zherk basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}