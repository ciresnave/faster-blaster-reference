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

static float_complex fc(float real, float imag) {
    return csetf(real, imag);
}

static void fail_message(const char *message) {
    fprintf(stderr, "  FAIL: %s\n", message);
    global_stats.failed_tests++;
    global_stats.total_tests++;
}

static float_complex her2k_term1_f(const float_complex *a, int lda, const float_complex *b, int ldb, char trans,
                                   int row, int col, int index) {
    if (trans == 'N' || trans == 'n') {
        return a[row + (index * lda)] * conjf(b[col + (index * ldb)]);
    }

    return conjf(a[index + (row * lda)]) * b[index + (col * ldb)];
}

static float_complex her2k_term2_f(const float_complex *a, int lda, const float_complex *b, int ldb, char trans,
                                   int row, int col, int index) {
    if (trans == 'N' || trans == 'n') {
        return b[row + (index * ldb)] * conjf(a[col + (index * lda)]);
    }

    return conjf(b[index + (row * ldb)]) * a[index + (col * lda)];
}

static void apply_her2k_expected_f(char uplo, char trans, int n, int k, float_complex alpha, const float_complex *a,
                                   int lda, const float_complex *b, int ldb, float beta, float_complex *c, int ldc) {
    float_complex alpha_conj = conjf(alpha);
    int upper = (uplo == 'U' || uplo == 'u');

    for (int col = 0; col < n; ++col) {
        int row_start = upper ? 0 : col;
        int row_end = upper ? col : (n - 1);

        for (int row = row_start; row <= row_end; ++row) {
            float_complex sum = fc(0.0F, 0.0F);

            for (int index = 0; index < k; ++index) {
                sum += alpha * her2k_term1_f(a, lda, b, ldb, trans, row, col, index);
                sum += alpha_conj * her2k_term2_f(a, lda, b, ldb, trans, row, col, index);
            }

            if (row == col) {
                float diagonal = crealf(sum) + (beta * crealf(c[row + (col * ldc)]));
                c[row + (col * ldc)] = fc(diagonal, 0.0F);
            } else {
                c[row + (col * ldc)] = sum + (beta * c[row + (col * ldc)]);
            }
        }
    }
}

static void assert_complex_close_f(float_complex actual, float_complex expected, float tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), tol, real_label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), tol, imag_label);
}

static void assert_real_diagonal_f(float_complex value, float tol, const char *label) {
    ASSERT_EQ_FLT(cimagf(value), 0.0F, tol, label);
}

static void assert_buffer_index_unchanged_f(const float_complex *actual, const float_complex *expected, int index,
                                            float tol, const char *label) {
    float real_diff = fabsf(crealf(actual[index]) - crealf(expected[index]));
    float imag_diff = fabsf(cimagf(actual[index]) - cimagf(expected[index]));

    if (real_diff > tol || imag_diff > tol) {
        char message[128];
        snprintf(message, sizeof(message), "%s index %d changed during subset update", label, index);
        fail_message(message);
        return;
    }

    ASSERT_TRUE(1, label);
}

static void test_cher2k_subset_offset_upper(void) {
    TEST_SUITE("CHER2K basic v2");
    TEST_CASE("cblas_cher2k: subset offset upper update preserves surrounding border");
    {
        const float tol = 1.0e-5F;
        const int lda = 5;
        const int ldb = 5;
        const int ldc = 6;
        const int a_offset = 1 + lda;
        const int b_offset = 2 + ldb;
        const int c_offset = 1 + ldc;
        float_complex alpha = fc(0.75F, -0.5F);
        float_complex a_storage[25];
        float_complex b_storage[25];
        float_complex c[30];
        float_complex expected[30];

        for (int i = 0; i < 25; ++i) {
            a_storage[i] = fc((float)(i + 1), (float)(20 - i));
            b_storage[i] = fc((float)(40 + i), (float)(10 - i));
        }
        for (int i = 0; i < 30; ++i) {
            c[i] = fc((float)(90 + i), (float)(70 - i));
        }

        memcpy(expected, c, sizeof(c));
        apply_her2k_expected_f('U', 'N', 2, 2, alpha, &a_storage[a_offset], lda, &b_storage[b_offset], ldb, -0.25F,
                               &expected[c_offset], ldc);
        cblas_cher2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 2, 2, alpha, &a_storage[a_offset], lda,
                     &b_storage[b_offset], ldb, -0.25F, &c[c_offset], ldc);

        assert_complex_close_f(c[c_offset], expected[c_offset], tol, "subset diag00");
        assert_complex_close_f(c[c_offset + ldc], expected[c_offset + ldc], tol, "subset off01");
        ASSERT_EQ_FLT(crealf(c[c_offset + 1 + ldc]), crealf(expected[c_offset + 1 + ldc]), tol, "subset diag11 real");
        assert_real_diagonal_f(c[c_offset + 1 + ldc], tol, "subset diag11 imag zero");
        assert_buffer_index_unchanged_f(c, expected, c_offset - 1, tol, "subset outer border");
        assert_buffer_index_unchanged_f(c, expected, c_offset + 1, tol, "subset internal lower entry");
    }
}

static void test_cher2k_subset_offset_lower_conj_trans(void) {
    TEST_CASE("cblas_cher2k: subset offset lower conjugate-transpose keeps upper entry untouched");
    {
        const float tol = 1.0e-5F;
        const int lda = 4;
        const int ldb = 4;
        const int ldc = 5;
        const int a_offset = 1 + lda;
        const int b_offset = 2 + ldb;
        const int c_offset = 1 + (2 * ldc);
        float_complex alpha = fc(-0.5F, 1.25F);
        float_complex a_storage[20];
        float_complex b_storage[20];
        float_complex c[25];
        float_complex expected[25];

        for (int i = 0; i < 20; ++i) {
            a_storage[i] = fc((float)(10 + i), (float)(50 - i));
            b_storage[i] = fc((float)(60 + i), (float)(5 - i));
        }
        for (int i = 0; i < 25; ++i) {
            c[i] = fc((float)(130 + i), (float)(35 - i));
        }

        memcpy(expected, c, sizeof(c));
        apply_her2k_expected_f('L', 'C', 2, 2, alpha, &a_storage[a_offset], lda, &b_storage[b_offset], ldb, 0.5F,
                               &expected[c_offset], ldc);
        cblas_cher2k(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_CONJ_TRANS, 2, 2, alpha, &a_storage[a_offset], lda,
                     &b_storage[b_offset], ldb, 0.5F, &c[c_offset], ldc);

        assert_complex_close_f(c[c_offset], expected[c_offset], tol, "lower subset diag00");
        assert_complex_close_f(c[c_offset + 1], expected[c_offset + 1], tol, "lower subset row1col0");
        assert_real_diagonal_f(c[c_offset + 1 + ldc], tol, "lower subset diag11 imag zero");
        assert_buffer_index_unchanged_f(c, expected, c_offset + ldc, tol, "lower subset internal upper entry");
        assert_buffer_index_unchanged_f(c, expected, c_offset - 1, tol, "lower subset left border");
    }
}

static void test_cher2k_zero_n_subset_noop(void) {
    TEST_CASE("cblas_cher2k: subset quick return on zero n leaves storage untouched");
    {
        const int lda = 4;
        const int ldb = 4;
        const int ldc = 5;
        const int a_offset = 1 + lda;
        const int b_offset = 1 + ldb;
        const int c_offset = 2 + ldc;
        float_complex alpha = fc(2.0F, -1.0F);
        float_complex a_storage[16];
        float_complex b_storage[16];
        float_complex c[25];
        float_complex expected[25];

        for (int i = 0; i < 16; ++i) {
            a_storage[i] = fc((float)(5 + i), (float)(20 - i));
            b_storage[i] = fc((float)(25 + i), (float)(15 - i));
        }
        for (int i = 0; i < 25; ++i) {
            c[i] = fc((float)(70 + i), (float)(30 - i));
        }

        memcpy(expected, c, sizeof(c));
        cblas_cher2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 0, 3, alpha, &a_storage[a_offset], lda,
                     &b_storage[b_offset], ldb, -1.0F, &c[c_offset], ldc);

        assert_buffer_index_unchanged_f(c, expected, c_offset, 0.0F, "zero n subset diag");
        assert_buffer_index_unchanged_f(c, expected, c_offset + ldc, 0.0F, "zero n subset offdiag");
    }
}

static void test_cher2k_zero_alpha_subset_scale(void) {
    TEST_CASE("cblas_cher2k: subset zero alpha scales stored triangle and keeps diagonal real");
    {
        const float tol = 1.0e-5F;
        const int lda = 5;
        const int ldb = 5;
        const int ldc = 6;
        const int a_offset = 1 + (2 * lda);
        const int b_offset = 2 + ldb;
        const int c_offset = 1 + (2 * ldc);
        float_complex alpha = fc(0.0F, 0.0F);
        float_complex a_storage[25];
        float_complex b_storage[25];
        float_complex c[30];
        float_complex expected[30];

        for (int i = 0; i < 25; ++i) {
            a_storage[i] = fc((float)(11 + i), (float)(60 - i));
            b_storage[i] = fc((float)(90 + i), (float)(25 - i));
        }
        for (int i = 0; i < 30; ++i) {
            c[i] = fc((float)(150 + i), (float)(25 - i));
        }

        memcpy(expected, c, sizeof(c));
        apply_her2k_expected_f('U', 'N', 2, 2, alpha, &a_storage[a_offset], lda, &b_storage[b_offset], ldb, -0.25F,
                               &expected[c_offset], ldc);
        cblas_cher2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 2, 2, alpha, &a_storage[a_offset], lda,
                     &b_storage[b_offset], ldb, -0.25F, &c[c_offset], ldc);

        assert_complex_close_f(c[c_offset], expected[c_offset], tol, "zero alpha subset diag00");
        assert_complex_close_f(c[c_offset + ldc], expected[c_offset + ldc], tol, "zero alpha subset off01");
        assert_real_diagonal_f(c[c_offset + 1 + ldc], tol, "zero alpha subset diag11 imag zero");
        assert_buffer_index_unchanged_f(c, expected, c_offset - 1, tol, "zero alpha subset border");
    }
}

int main(void) {
    srand(42);
    test_cher2k_subset_offset_upper();
    test_cher2k_subset_offset_lower_conj_trans();
    test_cher2k_zero_n_subset_noop();
    test_cher2k_zero_alpha_subset_scale();
    print_test_summary("cher2k basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}