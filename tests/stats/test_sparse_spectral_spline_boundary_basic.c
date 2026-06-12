#include "complex_math_builtins.h"
#include "fb_sparse.h"
#include "fb_stats.h"
#include "test_common.h"

#define MAKE_CDOUBLE(r, i) (__builtin_complex((double)(r), (double)(i)))

static void run_sparse_z_trsm_smoke_without_destroy(void) {
    int row_ptr[3] = {0, 1, 2};
    int col_ind[2] = {0, 1};
    double _Complex values[2] = {MAKE_CDOUBLE(1.0, 0.0), MAKE_CDOUBLE(1.0, 0.0)};
    double _Complex b[2] = {MAKE_CDOUBLE(1.0, 0.0), MAKE_CDOUBLE(0.0, 0.0)};
    double _Complex x[2] = {MAKE_CDOUBLE(0.0, 0.0), MAKE_CDOUBLE(0.0, 0.0)};
    fb_sparse_mat_t *mat = NULL;

    ASSERT_EQ_INT((int)fb_sparse_z_create_csr(&mat, 2, 2, 2, row_ptr, col_ind, values),
                  (int)FB_STATUS_SUCCESS,
                  "boundary z_trsm matrix creation");
    ASSERT_EQ_INT((int)fb_sparse_z_trsm(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER,
                                        FB_SPARSE_DIAG_NON_UNIT, 1, MAKE_CDOUBLE(1.0, 0.0), b, 2, x, 2),
                  (int)FB_STATUS_SUCCESS,
                  "boundary z_trsm status");
}

static void run_sparse_z_trsv_smoke_without_destroy(void) {
    int row_ptr[3] = {0, 1, 2};
    int col_ind[2] = {0, 1};
    double _Complex values[2] = {MAKE_CDOUBLE(1.0, 0.0), MAKE_CDOUBLE(1.0, 0.0)};
    double _Complex x[2] = {MAKE_CDOUBLE(1.0, 0.0), MAKE_CDOUBLE(0.0, 0.0)};
    double _Complex y[2] = {MAKE_CDOUBLE(0.0, 0.0), MAKE_CDOUBLE(0.0, 0.0)};
    fb_sparse_mat_t *mat = NULL;

    ASSERT_EQ_INT((int)fb_sparse_z_create_csr(&mat, 2, 2, 2, row_ptr, col_ind, values),
                  (int)FB_STATUS_SUCCESS,
                  "boundary z_trsv matrix creation");
    ASSERT_EQ_INT((int)fb_sparse_z_trsv(mat, FB_SPARSE_NON_TRANSPOSE, FB_SPARSE_FILL_LOWER,
                                        FB_SPARSE_DIAG_NON_UNIT, MAKE_CDOUBLE(1.0, 0.0), x, y),
                  (int)FB_STATUS_SUCCESS,
                  "boundary z_trsv status");
}

static void run_spectral_clustering_smoke(void) {
    const float data[10] = {0.0f, 0.0f,
                            0.1f, 0.0f,
                            0.0f, 0.1f,
                            10.0f, 10.0f,
                            10.1f, 10.0f};
    int labels[5] = {-1, -1, -1, -1, -1};

    ASSERT_EQ_INT((int)fb_spectral_clustering_fit(data, 5, 2, 2, 1.0f, 20, labels),
                  (int)FB_STATUS_SUCCESS,
                  "boundary spectral status");
}

static void run_spline_kth_derivative_smoke(void) {
    float x[4] = {0.0f, 1.0f, 2.0f, 3.0f};
    float y[4] = {0.0f, 1.0f, 4.0f, 9.0f};
    float deriv = 0.0f;
    fb_spline_t *sp = NULL;

    ASSERT_EQ_INT((int)fb_spline_create_1d_cubic(x, y, 4, 0, &sp),
                  (int)FB_STATUS_SUCCESS,
                  "boundary spline creation");
    ASSERT_EQ_INT((int)fb_spline_eval_kth_derivative(sp, 1.5f, 1, &deriv),
                  (int)FB_STATUS_SUCCESS,
                  "boundary spline kth-derivative status");
}

int main(void) {
    TEST_SUITE("sparse spectral spline boundary basic");
    reset_test_stats();

    TEST_CASE("aggregate local boundary between sparse and stats cases");
    run_sparse_z_trsm_smoke_without_destroy();
    run_sparse_z_trsv_smoke_without_destroy();
    run_spectral_clustering_smoke();
    run_spline_kth_derivative_smoke();

    print_test_summary("sparse spectral spline boundary basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}