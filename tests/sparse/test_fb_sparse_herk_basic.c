#include "complex_math_builtins.h"
#include "fb_sparse.h"
#include "test_common.h"


#include <stdlib.h>

#define MAKE_CFLOAT(r, i) (__builtin_complex((float)(r), (float)(i)))
#define MAKE_CDOUBLE(r, i) (__builtin_complex((double)(r), (double)(i)))

static void assert_cfloat_close(float _Complex actual, float _Complex expected, float tol, const char *label) {
    char real_label[128];
    char imag_label[128];
    snprintf(real_label, sizeof(real_label), "%s.real", label);
    snprintf(imag_label, sizeof(imag_label), "%s.imag", label);
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), tol, real_label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), tol, imag_label);
}

static void assert_cdouble_close(double _Complex actual, double _Complex expected, double tol, const char *label) {
    char real_label[128];
    char imag_label[128];
    snprintf(real_label, sizeof(real_label), "%s.real", label);
    snprintf(imag_label, sizeof(imag_label), "%s.imag", label);
    ASSERT_EQ_DBL(creal(actual), creal(expected), tol, real_label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), tol, imag_label);
}

static void assert_cfloat_matrix_close(const float _Complex *actual, const float _Complex *expected, int rows, int cols,
                                       int ld, float tol, const char *name) {
    for (int col = 0; col < cols; ++col) {
        for (int row = 0; row < rows; ++row) {
            char label[128];
            snprintf(label, sizeof(label), "%s[%d,%d]", name, row, col);
            assert_cfloat_close(actual[row + (col * ld)], expected[row + (col * ld)], tol, label);
        }
    }
}

static void assert_cdouble_matrix_close(const double _Complex *actual, const double _Complex *expected, int rows,
                                        int cols, int ld, double tol, const char *name) {
    for (int col = 0; col < cols; ++col) {
        for (int row = 0; row < rows; ++row) {
            char label[128];
            snprintf(label, sizeof(label), "%s[%d,%d]", name, row, col);
            assert_cdouble_close(actual[row + (col * ld)], expected[row + (col * ld)], tol, label);
        }
    }
}

static fb_sparse_mat_t *make_sparse_c_a(void) {
    int row_ind[4] = {0, 0, 1, 1};
    int col_ind[4] = {0, 2, 1, 2};
    float _Complex values[4] = {
        MAKE_CFLOAT(1.0f, 1.0f),
        MAKE_CFLOAT(2.0f, -1.0f),
        MAKE_CFLOAT(3.0f, 2.0f),
        MAKE_CFLOAT(4.0f, 0.0f),
    };
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_c_create_coo(&mat, 2, 3, 4, row_ind, col_ind, values);
    if (st != FB_STATUS_SUCCESS) {
        return NULL;
    }
    return mat;
}

static fb_sparse_mat_t *make_sparse_z_a(void) {
    int row_ind[4] = {0, 0, 1, 1};
    int col_ind[4] = {0, 2, 1, 2};
    double _Complex values[4] = {
        MAKE_CDOUBLE(1.0, 1.0),
        MAKE_CDOUBLE(2.0, -1.0),
        MAKE_CDOUBLE(3.0, 2.0),
        MAKE_CDOUBLE(4.0, 0.0),
    };
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_z_create_coo(&mat, 2, 3, 4, row_ind, col_ind, values);
    if (st != FB_STATUS_SUCCESS) {
        return NULL;
    }
    return mat;
}

static fb_sparse_mat_t *make_sparse_c_b(void) {
    int row_ind[5] = {0, 0, 0, 1, 1};
    int col_ind[5] = {0, 1, 2, 0, 2};
    float _Complex values[5] = {
        MAKE_CFLOAT(2.0f, 0.0f),  MAKE_CFLOAT(0.0f, 1.0f), MAKE_CFLOAT(-1.0f, 2.0f),
        MAKE_CFLOAT(1.0f, -1.0f), MAKE_CFLOAT(3.0f, 0.0f),
    };
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_c_create_coo(&mat, 2, 3, 5, row_ind, col_ind, values);
    if (st != FB_STATUS_SUCCESS) {
        return NULL;
    }
    return mat;
}

static fb_sparse_mat_t *make_sparse_z_b(void) {
    int row_ind[5] = {0, 0, 0, 1, 1};
    int col_ind[5] = {0, 1, 2, 0, 2};
    double _Complex values[5] = {
        MAKE_CDOUBLE(2.0, 0.0),  MAKE_CDOUBLE(0.0, 1.0), MAKE_CDOUBLE(-1.0, 2.0),
        MAKE_CDOUBLE(1.0, -1.0), MAKE_CDOUBLE(3.0, 0.0),
    };
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_z_create_coo(&mat, 2, 3, 5, row_ind, col_ind, values);
    if (st != FB_STATUS_SUCCESS) {
        return NULL;
    }
    return mat;
}

static fb_sparse_mat_t *make_real_diag_s(float diag) {
    int row_ind[2] = {0, 1};
    int col_ind[2] = {0, 1};
    float values[2] = {diag, diag};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_s_create_coo(&mat, 2, 2, 2, row_ind, col_ind, values);
    if (st != FB_STATUS_SUCCESS) {
        return NULL;
    }
    return mat;
}

static void ref_c_herk(const float _Complex *A, int rows, int cols, fb_sparse_operation_t op, float alpha, float beta,
                       const float _Complex *C_in, float _Complex *C_out, int ldC) {
    int n = (op == FB_SPARSE_NON_TRANSPOSE) ? rows : cols;
    int inner = (op == FB_SPARSE_NON_TRANSPOSE) ? cols : rows;
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row <= col; ++row) {
            float _Complex dot = 0.0f;
            for (int k = 0; k < inner; ++k) {
                if (op == FB_SPARSE_NON_TRANSPOSE) {
                    dot += A[(row * cols) + k] * conjf(A[(col * cols) + k]);
                } else {
                    dot += conjf(A[(k * cols) + row]) * A[(k * cols) + col];
                }
            }
            float _Complex updated = (beta * C_in[row + (col * ldC)]) + (alpha * dot);
            if (row == col) {
                updated = MAKE_CFLOAT(crealf(updated), 0.0f);
            }
            C_out[row + (col * ldC)] = updated;
            if (row != col) {
                C_out[col + (row * ldC)] = conjf(updated);
            }
        }
    }
}

static void ref_z_herk(const double _Complex *A, int rows, int cols, fb_sparse_operation_t op, double alpha,
                       double beta, const double _Complex *C_in, double _Complex *C_out, int ldC) {
    int n = (op == FB_SPARSE_NON_TRANSPOSE) ? rows : cols;
    int inner = (op == FB_SPARSE_NON_TRANSPOSE) ? cols : rows;
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row <= col; ++row) {
            double _Complex dot = 0.0;
            for (int k = 0; k < inner; ++k) {
                if (op == FB_SPARSE_NON_TRANSPOSE) {
                    dot += A[(row * cols) + k] * conj(A[(col * cols) + k]);
                } else {
                    dot += conj(A[(k * cols) + row]) * A[(k * cols) + col];
                }
            }
            double _Complex updated = (beta * C_in[row + (col * ldC)]) + (alpha * dot);
            if (row == col) {
                updated = MAKE_CDOUBLE(creal(updated), 0.0);
            }
            C_out[row + (col * ldC)] = updated;
            if (row != col) {
                C_out[col + (row * ldC)] = conj(updated);
            }
        }
    }
}

static void ref_c_her2k(const float _Complex *A, const float _Complex *B, int rows, int cols, float _Complex alpha,
                        float beta, const float _Complex *C_in, float _Complex *C_out, int ldC) {
    for (int col = 0; col < rows; ++col) {
        for (int row = 0; row <= col; ++row) {
            float _Complex dot_ab = 0.0f;
            float _Complex dot_ba = 0.0f;
            for (int k = 0; k < cols; ++k) {
                dot_ab += A[(row * cols) + k] * conjf(B[(col * cols) + k]);
                dot_ba += B[(row * cols) + k] * conjf(A[(col * cols) + k]);
            }
            float _Complex updated = (beta * C_in[row + (col * ldC)]) + (alpha * dot_ab) + (conjf(alpha) * dot_ba);
            if (row == col) {
                updated = MAKE_CFLOAT(crealf(updated), 0.0f);
            }
            C_out[row + (col * ldC)] = updated;
            if (row != col) {
                C_out[col + (row * ldC)] = conjf(updated);
            }
        }
    }
}

static void ref_z_her2k(const double _Complex *A, const double _Complex *B, int rows, int cols, double _Complex alpha,
                        double beta, const double _Complex *C_in, double _Complex *C_out, int ldC) {
    for (int col = 0; col < rows; ++col) {
        for (int row = 0; row <= col; ++row) {
            double _Complex dot_ab = 0.0;
            double _Complex dot_ba = 0.0;
            for (int k = 0; k < cols; ++k) {
                dot_ab += A[(row * cols) + k] * conj(B[(col * cols) + k]);
                dot_ba += B[(row * cols) + k] * conj(A[(col * cols) + k]);
            }
            double _Complex updated = (beta * C_in[row + (col * ldC)]) + (alpha * dot_ab) + (conj(alpha) * dot_ba);
            if (row == col) {
                updated = MAKE_CDOUBLE(creal(updated), 0.0);
            }
            C_out[row + (col * ldC)] = updated;
            if (row != col) {
                C_out[col + (row * ldC)] = conj(updated);
            }
        }
    }
}

static void test_fb_sparse_c_herk_nontranspose(void) {
    const float _Complex dense_a[6] = {
        MAKE_CFLOAT(1.0f, 1.0f), MAKE_CFLOAT(0.0f, 0.0f), MAKE_CFLOAT(2.0f, -1.0f),
        MAKE_CFLOAT(0.0f, 0.0f), MAKE_CFLOAT(3.0f, 2.0f), MAKE_CFLOAT(4.0f, 0.0f),
    };
    float _Complex c_initial[4] = {
        MAKE_CFLOAT(2.0f, 7.0f),
        MAKE_CFLOAT(1.0f, -2.0f),
        MAKE_CFLOAT(1.0f, 2.0f),
        MAKE_CFLOAT(5.0f, -3.0f),
    };
    float _Complex expected[4] = {0};
    float _Complex actual[4] = {0};
    float alpha = 0.5f;
    float beta = 0.25f;
    fb_sparse_mat_t *A = make_sparse_c_a();
    ASSERT_TRUE(A != NULL, "make_sparse_c_a non-null");
    memcpy(actual, c_initial, sizeof(actual));
    ref_c_herk(dense_a, 2, 3, FB_SPARSE_NON_TRANSPOSE, alpha, beta, c_initial, expected, 2);

    fb_status_t st = fb_sparse_c_herk(A, FB_SPARSE_FILL_UPPER, FB_SPARSE_NON_TRANSPOSE, alpha, beta, actual, 2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "c_herk nontranspose status");
    assert_cfloat_matrix_close(actual, expected, 2, 2, 2, 1e-5f, "c_herk nontranspose");
    ASSERT_EQ_FLT(cimagf(actual[0]), 0.0f, 1e-6f, "c_herk diag(0,0) imag zero");
    ASSERT_EQ_FLT(cimagf(actual[3]), 0.0f, 1e-6f, "c_herk diag(1,1) imag zero");
    fb_sparse_destroy(A);
}

static void test_fb_sparse_z_herk_conj_transpose_and_generic(void) {
    const double _Complex dense_a[6] = {
        MAKE_CDOUBLE(1.0, 1.0), MAKE_CDOUBLE(0.0, 0.0), MAKE_CDOUBLE(2.0, -1.0),
        MAKE_CDOUBLE(0.0, 0.0), MAKE_CDOUBLE(3.0, 2.0), MAKE_CDOUBLE(4.0, 0.0),
    };
    double _Complex c_initial[9] = {
        MAKE_CDOUBLE(1.0, 4.0),   MAKE_CDOUBLE(2.0, -1.0), MAKE_CDOUBLE(-3.0, 2.0),
        MAKE_CDOUBLE(2.0, 1.0),   MAKE_CDOUBLE(5.0, -2.0), MAKE_CDOUBLE(1.0, -3.0),
        MAKE_CDOUBLE(-3.0, -2.0), MAKE_CDOUBLE(1.0, 3.0),  MAKE_CDOUBLE(6.0, 9.0),
    };
    double _Complex expected[9] = {0};
    double _Complex actual[9] = {0};
    double alpha = 1.25;
    double beta = 0.5;
    fb_sparse_mat_t *A = make_sparse_z_a();
    fb_sparse_mat_t *real_mat = make_real_diag_s(1.0f);
    ASSERT_TRUE(A != NULL, "make_sparse_z_a non-null");
    ASSERT_TRUE(real_mat != NULL, "make_real_diag_s non-null");
    memcpy(actual, c_initial, sizeof(actual));
    ref_z_herk(dense_a, 2, 3, FB_SPARSE_CONJUGATE_TRANSPOSE, alpha, beta, c_initial, expected, 3);

    fb_status_t st = fb_sparse_herk(A, FB_SPARSE_FILL_LOWER, FB_SPARSE_CONJUGATE_TRANSPOSE, &alpha, &beta, actual, 3);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "generic z_herk conj-transpose status");
    assert_cdouble_matrix_close(actual, expected, 3, 3, 3, 1e-12, "generic z_herk conj-transpose");
    ASSERT_EQ_DBL(cimag(actual[0]), 0.0, 1e-12, "z_herk diag(0,0) imag zero");
    ASSERT_EQ_DBL(cimag(actual[4]), 0.0, 1e-12, "z_herk diag(1,1) imag zero");
    ASSERT_EQ_DBL(cimag(actual[8]), 0.0, 1e-12, "z_herk diag(2,2) imag zero");

    memcpy(actual, c_initial, sizeof(actual));
    st = fb_sparse_z_herk(A, FB_SPARSE_FILL_LOWER, FB_SPARSE_TRANSPOSE, alpha, beta, actual, 3);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_NOT_SUPPORTED, "z_herk transpose rejected");

    st = fb_sparse_herk(real_mat, FB_SPARSE_FILL_LOWER, FB_SPARSE_NON_TRANSPOSE, &alpha, &beta, actual, 3);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_NOT_SUPPORTED, "generic herk real dtype rejected");

    fb_sparse_destroy(A);
    fb_sparse_destroy(real_mat);
}

static void test_fb_sparse_c_her2k_and_generic(void) {
    const float _Complex dense_a[6] = {
        MAKE_CFLOAT(1.0f, 1.0f), MAKE_CFLOAT(0.0f, 0.0f), MAKE_CFLOAT(2.0f, -1.0f),
        MAKE_CFLOAT(0.0f, 0.0f), MAKE_CFLOAT(3.0f, 2.0f), MAKE_CFLOAT(4.0f, 0.0f),
    };
    const float _Complex dense_b[6] = {
        MAKE_CFLOAT(2.0f, 0.0f),  MAKE_CFLOAT(0.0f, 1.0f), MAKE_CFLOAT(-1.0f, 2.0f),
        MAKE_CFLOAT(1.0f, -1.0f), MAKE_CFLOAT(0.0f, 0.0f), MAKE_CFLOAT(3.0f, 0.0f),
    };
    float _Complex c_initial[4] = {
        MAKE_CFLOAT(3.0f, 5.0f),
        MAKE_CFLOAT(-1.0f, 2.0f),
        MAKE_CFLOAT(-1.0f, -2.0f),
        MAKE_CFLOAT(4.0f, -6.0f),
    };
    float _Complex expected[4] = {0};
    float _Complex actual[4] = {0};
    float _Complex alpha = MAKE_CFLOAT(0.75f, -0.5f);
    float beta = 0.5f;
    fb_sparse_mat_t *A = make_sparse_c_a();
    fb_sparse_mat_t *B = make_sparse_c_b();
    ASSERT_TRUE(A != NULL, "make_sparse_c_a for her2k non-null");
    ASSERT_TRUE(B != NULL, "make_sparse_c_b non-null");
    memcpy(actual, c_initial, sizeof(actual));
    ref_c_her2k(dense_a, dense_b, 2, 3, alpha, beta, c_initial, expected, 2);

    fb_status_t st = fb_sparse_her2k(A, B, FB_SPARSE_FILL_UPPER, &alpha, &beta, actual, 2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "generic c_her2k status");
    assert_cfloat_matrix_close(actual, expected, 2, 2, 2, 1e-5f, "generic c_her2k");
    ASSERT_EQ_FLT(cimagf(actual[0]), 0.0f, 1e-6f, "c_her2k diag(0,0) imag zero");
    ASSERT_EQ_FLT(cimagf(actual[3]), 0.0f, 1e-6f, "c_her2k diag(1,1) imag zero");
    fb_sparse_destroy(A);
    fb_sparse_destroy(B);
}

static void test_fb_sparse_z_her2k(void) {
    const double _Complex dense_a[6] = {
        MAKE_CDOUBLE(1.0, 1.0), MAKE_CDOUBLE(0.0, 0.0), MAKE_CDOUBLE(2.0, -1.0),
        MAKE_CDOUBLE(0.0, 0.0), MAKE_CDOUBLE(3.0, 2.0), MAKE_CDOUBLE(4.0, 0.0),
    };
    const double _Complex dense_b[6] = {
        MAKE_CDOUBLE(2.0, 0.0),  MAKE_CDOUBLE(0.0, 1.0), MAKE_CDOUBLE(-1.0, 2.0),
        MAKE_CDOUBLE(1.0, -1.0), MAKE_CDOUBLE(0.0, 0.0), MAKE_CDOUBLE(3.0, 0.0),
    };
    double _Complex c_initial[4] = {
        MAKE_CDOUBLE(3.0, 5.0),
        MAKE_CDOUBLE(-1.0, 2.0),
        MAKE_CDOUBLE(-1.0, -2.0),
        MAKE_CDOUBLE(4.0, -6.0),
    };
    double _Complex expected[4] = {0};
    double _Complex actual[4] = {0};
    double _Complex alpha = MAKE_CDOUBLE(-0.25, 1.5);
    double beta = 0.125;
    fb_sparse_mat_t *A = make_sparse_z_a();
    fb_sparse_mat_t *B = make_sparse_z_b();
    ASSERT_TRUE(A != NULL, "make_sparse_z_a for her2k non-null");
    ASSERT_TRUE(B != NULL, "make_sparse_z_b non-null");
    memcpy(actual, c_initial, sizeof(actual));
    ref_z_her2k(dense_a, dense_b, 2, 3, alpha, beta, c_initial, expected, 2);

    fb_status_t st = fb_sparse_z_her2k(A, B, FB_SPARSE_FILL_LOWER, alpha, beta, actual, 2);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "z_her2k status");
    assert_cdouble_matrix_close(actual, expected, 2, 2, 2, 1e-12, "z_her2k");
    ASSERT_EQ_DBL(cimag(actual[0]), 0.0, 1e-12, "z_her2k diag(0,0) imag zero");
    ASSERT_EQ_DBL(cimag(actual[3]), 0.0, 1e-12, "z_her2k diag(1,1) imag zero");
    fb_sparse_destroy(A);
    fb_sparse_destroy(B);
}

int main(void) {
    printf("=== sparse herk/her2k tests ===\n");
    test_fb_sparse_c_herk_nontranspose();
    test_fb_sparse_z_herk_conj_transpose_and_generic();
    test_fb_sparse_c_her2k_and_generic();
    test_fb_sparse_z_her2k();
    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}