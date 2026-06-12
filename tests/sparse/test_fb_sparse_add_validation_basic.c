#include "fb_sparse.h"
#include "test_common.h"

#include <stdio.h>

#define MAKE_CFLOAT(r, i) (__builtin_complex((float)(r), (float)(i)))
#define MAKE_CDOUBLE(r, i) (__builtin_complex((double)(r), (double)(i)))

static fb_sparse_mat_t *make_sparse_s_diag_add(float a0, float a1) {
    int row_ind[2] = {0, 1};
    int col_ind[2] = {0, 1};
    float values[2] = {a0, a1};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_s_create_coo(&mat, 2, 2, 2, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static fb_sparse_mat_t *make_sparse_d_diag_add(double a0, double a1) {
    int row_ind[2] = {0, 1};
    int col_ind[2] = {0, 1};
    double values[2] = {a0, a1};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_d_create_coo(&mat, 2, 2, 2, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static fb_sparse_mat_t *make_sparse_c_diag_add(float _Complex a0, float _Complex a1) {
    int row_ind[2] = {0, 1};
    int col_ind[2] = {0, 1};
    float _Complex values[2] = {a0, a1};
    fb_sparse_mat_t *mat = NULL;
    fb_status_t st = fb_sparse_c_create_coo(&mat, 2, 2, 2, row_ind, col_ind, values);
    return (st == FB_STATUS_SUCCESS) ? mat : NULL;
}

static void test_fb_sparse_add_generic_null_alpha(void) {
    fb_sparse_mat_t *a = make_sparse_s_diag_add(1.0F, 2.0F);
    fb_sparse_mat_t *b = make_sparse_s_diag_add(3.0F, 4.0F);
    fb_sparse_mat_t *out = a;
    float beta = 0.5F;
    ASSERT_TRUE(a != NULL, "make_sparse_s_diag_add A non-null");
    ASSERT_TRUE(b != NULL, "make_sparse_s_diag_add B non-null");

    fb_status_t st = fb_sparse_add(&out, NULL, a, &beta, b);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "generic add null alpha");
    ASSERT_TRUE(out == a, "generic add preserves output pointer on null alpha");

    fb_sparse_destroy(a);
    fb_sparse_destroy(b);
}

static void test_fb_sparse_add_generic_dtype_mismatch(void) {
    fb_sparse_mat_t *a = make_sparse_s_diag_add(1.0F, 2.0F);
    fb_sparse_mat_t *b = make_sparse_d_diag_add(3.0, 4.0);
    fb_sparse_mat_t *out = b;
    float alpha = 1.0F;
    float beta = 0.25F;
    ASSERT_TRUE(a != NULL, "make_sparse_s_diag_add for mismatch non-null");
    ASSERT_TRUE(b != NULL, "make_sparse_d_diag_add for mismatch non-null");

    fb_status_t st = fb_sparse_add(&out, &alpha, a, &beta, b);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "generic add dtype mismatch");
    ASSERT_TRUE(out == b, "generic add preserves output pointer on dtype mismatch");

    fb_sparse_destroy(a);
    fb_sparse_destroy(b);
}

static void test_fb_sparse_add_c_dtype_rejected(void) {
    fb_sparse_mat_t *a = make_sparse_s_diag_add(1.0F, 2.0F);
    fb_sparse_mat_t *b = make_sparse_s_diag_add(3.0F, 4.0F);
    fb_sparse_mat_t *out = a;
    ASSERT_TRUE(a != NULL, "make_sparse_s_diag_add A for add_c non-null");
    ASSERT_TRUE(b != NULL, "make_sparse_s_diag_add B for add_c non-null");

    fb_status_t st = fb_sparse_add_c(&out, MAKE_CFLOAT(1.0F, 0.5F), a, MAKE_CFLOAT(0.25F, -1.0F), b);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "typed add_c dtype rejected");
    ASSERT_TRUE(out == a, "typed add_c preserves output pointer on dtype mismatch");

    fb_sparse_destroy(a);
    fb_sparse_destroy(b);
}

static void test_fb_sparse_add_z_dtype_rejected(void) {
    fb_sparse_mat_t *a = make_sparse_c_diag_add(MAKE_CFLOAT(1.0F, 0.0F), MAKE_CFLOAT(2.0F, 1.0F));
    fb_sparse_mat_t *b = make_sparse_c_diag_add(MAKE_CFLOAT(3.0F, -1.0F), MAKE_CFLOAT(4.0F, 0.5F));
    fb_sparse_mat_t *out = b;
    ASSERT_TRUE(a != NULL, "make_sparse_c_diag_add A for add_z non-null");
    ASSERT_TRUE(b != NULL, "make_sparse_c_diag_add B for add_z non-null");

    fb_status_t st = fb_sparse_add_z(&out, MAKE_CDOUBLE(1.0, 0.0), a, MAKE_CDOUBLE(0.5, -0.25), b);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_INVALID_ARG, "typed add_z dtype rejected");
    ASSERT_TRUE(out == b, "typed add_z preserves output pointer on dtype mismatch");

    fb_sparse_destroy(a);
    fb_sparse_destroy(b);
}

int main(void) {
    printf("=== sparse add validation tests ===\n");
    test_fb_sparse_add_generic_null_alpha();
    test_fb_sparse_add_generic_dtype_mismatch();
    test_fb_sparse_add_c_dtype_rejected();
    test_fb_sparse_add_z_dtype_rejected();
    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}