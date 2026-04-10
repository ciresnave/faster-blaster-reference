#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

enum {
    CBLAS_ROW_MAJOR = 101,
    CBLAS_COL_MAJOR = 102,
    CBLAS_NO_TRANS = 111,
    CBLAS_CONJ_TRANS = 113,
    CBLAS_UPPER = 121,
    CBLAS_LOWER = 122
};

static float_complex fc(float real, float imag) {
    return csetf(real, imag);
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

static void assert_complex_close_f(float_complex actual, float_complex expected, float tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), tol, real_label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), tol, imag_label);
}

static void assert_triangle_close_f(const float_complex *actual, const float_complex *expected, int n, int ldc,
                                    char uplo, float tol, const char *prefix) {
    for (int col = 0; col < n; ++col) {
        int row_start = (uplo == 'U' || uplo == 'u') ? 0 : col;
        int row_end = (uplo == 'U' || uplo == 'u') ? col : (n - 1);

        for (int row = row_start; row <= row_end; ++row) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            assert_complex_close_f(actual[row + (col * ldc)], expected[row + (col * n)], tol, label);
        }
    }
}

static void reconstruct_hermitian_f(const float_complex *stored, int n, int ldc, char uplo, float_complex *full) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            if (row == col) {
                full[row + (col * n)] = fc(crealf(stored[row + (col * ldc)]), 0.0F);
            } else if ((uplo == 'U' || uplo == 'u') ? (row < col) : (row > col)) {
                full[row + (col * n)] = stored[row + (col * ldc)];
            } else {
                full[row + (col * n)] = conjf(stored[col + (row * ldc)]);
            }
        }
    }
}

static void expected_her2k_f(char uplo, char trans, int n, int k, float_complex alpha, const float_complex *a, int lda,
                             const float_complex *b, int ldb, float beta, const float_complex *c_in, int ldc,
                             float_complex *expected) {
    float_complex alpha_conj = conjf(alpha);

    for (int col = 0; col < n; ++col) {
        int row_start = (uplo == 'U' || uplo == 'u') ? 0 : col;
        int row_end = (uplo == 'U' || uplo == 'u') ? col : (n - 1);

        for (int row = row_start; row <= row_end; ++row) {
            float_complex sum = fc(0.0F, 0.0F);

            for (int index = 0; index < k; ++index) {
                sum += alpha * her2k_term1_f(a, lda, b, ldb, trans, row, col, index);
                sum += alpha_conj * her2k_term2_f(a, lda, b, ldb, trans, row, col, index);
            }

            if (row == col) {
                float diagonal = crealf(sum) + (beta * crealf(c_in[row + (col * ldc)]));
                expected[row + (col * n)] = fc(diagonal, 0.0F);
            } else {
                expected[row + (col * n)] = sum + (beta * c_in[row + (col * ldc)]);
            }
        }
    }
}

static void assert_full_matrix_close_f(const float_complex *actual, const float_complex *expected, int n, float tol,
                                       const char *prefix) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            assert_complex_close_f(actual[row + (col * n)], expected[row + (col * n)], tol, label);
        }
    }
}

static void test_cher2k_alpha_zero_scales_triangle_and_real_diagonal(void) {
    TEST_SUITE("CHER2K basic");
    TEST_CASE("cblas_cher2k: alpha zero scales stored triangle and makes diagonal real");
    {
        float_complex a[6] = {fc(1.0F, 0.5F),   fc(-2.0F, 1.0F), fc(0.75F, -1.5F),
                              fc(3.0F, -0.25F), fc(-1.0F, 2.0F), fc(2.5F, 1.5F)};
        float_complex b[6] = {fc(0.5F, -1.0F), fc(1.0F, 1.5F),   fc(-0.75F, 0.25F),
                              fc(2.0F, -0.5F), fc(1.25F, -1.0F), fc(-0.5F, 2.0F)};
        float_complex c[9] = {fc(1.0F, -2.0F), fc(9.0F, 9.0F),  fc(8.0F, -1.0F), fc(0.5F, 3.0F), fc(-1.5F, 0.25F),
                              fc(7.0F, 2.0F),  fc(-6.0F, 4.0F), fc(3.5F, -0.5F), fc(2.0F, -0.5F)};
        float_complex expected[9] = {0};

        expected_her2k_f('U', 'N', 3, 2, fc(0.0F, 0.0F), a, 3, b, 3, -0.5F, c, 3, expected);
        cblas_cher2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 3, 2, fc(0.0F, 0.0F), a, 3, b, 3, -0.5F, c, 3);
        assert_triangle_close_f(c, expected, 3, 3, 'U', 1.0e-5F, "alpha zero");
        ASSERT_EQ_FLT(cimagf(c[0]), 0.0F, 1.0e-6F, "diag 0 imag cleared");
        ASSERT_EQ_FLT(cimagf(c[4]), 0.0F, 1.0e-6F, "diag 1 imag cleared");
        ASSERT_EQ_FLT(cimagf(c[8]), 0.0F, 1.0e-6F, "diag 2 imag cleared");
    }
}

static void test_cher2k_upper_no_trans_matches_explicit_formula(void) {
    TEST_CASE("cblas_cher2k: upper no-transpose matches explicit Hermitian rank-2k update");
    {
        float_complex a[6] = {fc(1.0F, 2.0F),  fc(-1.5F, 0.5F), fc(0.25F, -0.75F),
                              fc(2.5F, -1.0F), fc(-0.5F, 3.0F), fc(1.25F, 0.5F)};
        float_complex b[6] = {fc(-0.25F, 1.5F), fc(0.75F, -1.25F), fc(2.0F, 0.5F),
                              fc(1.0F, -2.0F),  fc(-1.5F, 1.0F),   fc(0.5F, 2.25F)};
        float_complex c[9] = {fc(0.5F, -0.5F), fc(1.0F, 1.5F),  fc(-2.0F, 0.25F), fc(0.75F, -1.25F), fc(-1.0F, 2.0F),
                              fc(2.0F, 2.5F),  fc(4.0F, -3.0F), fc(1.25F, 0.75F), fc(-0.25F, 1.5F)};
        float_complex c_in[9];
        float_complex expected[9] = {0};

        memcpy(c_in, c, sizeof(c));
        expected_her2k_f('U', 'N', 3, 2, fc(1.25F, -0.5F), a, 3, b, 3, -0.5F, c_in, 3, expected);
        cblas_cher2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 3, 2, fc(1.25F, -0.5F), a, 3, b, 3, -0.5F, c, 3);
        assert_triangle_close_f(c, expected, 3, 3, 'U', 1.0e-5F, "upper no-trans");
        ASSERT_EQ_FLT(cimagf(c[0]), 0.0F, 1.0e-6F, "diag 0 real");
        ASSERT_EQ_FLT(cimagf(c[4]), 0.0F, 1.0e-6F, "diag 1 real");
        ASSERT_EQ_FLT(cimagf(c[8]), 0.0F, 1.0e-6F, "diag 2 real");
    }
}

static void test_cher2k_lower_conj_trans_matches_explicit_formula(void) {
    TEST_CASE("cblas_cher2k: lower conjugate-transpose matches explicit Hermitian rank-2k update");
    {
        float_complex a[6] = {fc(1.0F, -1.0F), fc(0.25F, 2.0F),  fc(-2.5F, 1.5F),
                              fc(3.0F, 0.5F),  fc(-1.0F, -0.5F), fc(0.75F, 2.25F)};
        float_complex b[6] = {fc(-1.5F, 0.25F), fc(2.0F, -1.0F),  fc(0.5F, 1.75F),
                              fc(1.25F, -0.5F), fc(-0.75F, 2.5F), fc(3.0F, -1.5F)};
        float_complex c[9] = {fc(0.25F, -0.75F), fc(-1.5F, 0.5F), fc(2.0F, 1.0F),   fc(-0.5F, 1.5F), fc(1.25F, -2.0F),
                              fc(0.0F, 0.5F),    fc(3.0F, -1.0F), fc(-2.0F, 0.25F), fc(0.5F, 1.75F)};
        float_complex c_in[9];
        float_complex expected[9] = {0};

        memcpy(c_in, c, sizeof(c));
        expected_her2k_f('L', 'C', 3, 2, fc(0.75F, 0.25F), a, 2, b, 2, 0.5F, c_in, 3, expected);
        cblas_cher2k(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_CONJ_TRANS, 3, 2, fc(0.75F, 0.25F), a, 2, b, 2, 0.5F, c, 3);
        assert_triangle_close_f(c, expected, 3, 3, 'L', 1.0e-5F, "lower conj-trans");
        ASSERT_EQ_FLT(cimagf(c[0]), 0.0F, 1.0e-6F, "diag 0 real lower");
        ASSERT_EQ_FLT(cimagf(c[4]), 0.0F, 1.0e-6F, "diag 1 real lower");
        ASSERT_EQ_FLT(cimagf(c[8]), 0.0F, 1.0e-6F, "diag 2 real lower");
    }
}

static void test_cher2k_upper_and_lower_storage_agree(void) {
    TEST_CASE("cblas_cher2k: upper and lower storage produce the same Hermitian matrix");
    {
        float_complex c_seed[9] = {fc(0.5F, -0.5F),   fc(0.75F, 1.25F), fc(3.0F, -0.75F),
                                   fc(0.75F, -1.25F), fc(-1.0F, 2.0F),  fc(1.5F, 0.25F),
                                   fc(3.0F, 0.75F),   fc(1.5F, -0.25F), fc(-0.25F, 1.5F)};
        float_complex c_upper[9];
        float_complex c_lower[9];
        float_complex a[6] = {fc(1.0F, 2.0F),  fc(-1.5F, 0.5F), fc(0.25F, -0.75F),
                              fc(2.5F, -1.0F), fc(-0.5F, 3.0F), fc(1.25F, 0.5F)};
        float_complex b[6] = {fc(-0.25F, 1.5F), fc(0.75F, -1.25F), fc(2.0F, 0.5F),
                              fc(1.0F, -2.0F),  fc(-1.5F, 1.0F),   fc(0.5F, 2.25F)};
        float_complex full_upper[9];
        float_complex full_lower[9];

        memcpy(c_upper, c_seed, sizeof(c_seed));
        memcpy(c_lower, c_seed, sizeof(c_seed));
        cblas_cher2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 3, 2, fc(1.0F, -0.25F), a, 3, b, 3, 0.5F, c_upper,
                     3);
        cblas_cher2k(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_NO_TRANS, 3, 2, fc(1.0F, -0.25F), a, 3, b, 3, 0.5F, c_lower,
                     3);
        reconstruct_hermitian_f(c_upper, 3, 3, 'U', full_upper);
        reconstruct_hermitian_f(c_lower, 3, 3, 'L', full_lower);
        assert_full_matrix_close_f(full_upper, full_lower, 3, 1.0e-5F, "upper lower equivalence");
    }
}

static void test_cher2k_row_major_flip_matches_col_major(void) {
    TEST_CASE("cblas_cher2k: row-major upper/no-trans matches col-major lower/conj-trans with swapped A/B");
    {
        float_complex a[6] = {fc(1.0F, -1.0F), fc(0.25F, 2.0F),  fc(-2.5F, 1.5F),
                              fc(3.0F, 0.5F),  fc(-1.0F, -0.5F), fc(0.75F, 2.25F)};
        float_complex b[6] = {fc(-1.5F, 0.25F), fc(2.0F, -1.0F),  fc(0.5F, 1.75F),
                              fc(1.25F, -0.5F), fc(-0.75F, 2.5F), fc(3.0F, -1.5F)};
        float_complex c_col[9] = {fc(0.25F, -0.75F), fc(-1.5F, 0.5F),  fc(2.0F, 1.0F),
                                  fc(-0.5F, 1.5F),   fc(1.25F, -2.0F), fc(0.0F, 0.5F),
                                  fc(3.0F, -1.0F),   fc(-2.0F, 0.25F), fc(0.5F, 1.75F)};
        float_complex c_row[9];

        memcpy(c_row, c_col, sizeof(c_col));
        cblas_cher2k(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_CONJ_TRANS, 3, 2, fc(0.75F, 0.25F), b, 2, a, 2, 0.5F, c_col,
                     3);
        cblas_cher2k(CBLAS_ROW_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 3, 2, fc(0.75F, 0.25F), a, 2, b, 2, 0.5F, c_row, 3);
        assert_triangle_close_f(c_row, c_col, 3, 3, 'L', 1.0e-5F, "row-major flip raw");
        ASSERT_EQ_FLT(cimagf(c_row[0]), 0.0F, 1.0e-6F, "row-major diag real");
    }
}

int main(void) {
    srand(42);
    test_cher2k_alpha_zero_scales_triangle_and_real_diagonal();
    test_cher2k_upper_no_trans_matches_explicit_formula();
    test_cher2k_lower_conj_trans_matches_explicit_formula();
    test_cher2k_upper_and_lower_storage_agree();
    test_cher2k_row_major_flip_matches_col_major();
    print_test_summary("cher2k basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
