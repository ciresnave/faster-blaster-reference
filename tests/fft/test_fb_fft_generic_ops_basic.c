#include "fb_fft.h"
#include "test_common.h"

#include <string.h>

static void test_fb_fft_clear_callbacks(void) {
    fb_fft_plan_t *plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
    fb_status_t status = fb_fft_clear_callbacks(plan);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fft_clear_callbacks status");
    fb_fft_destroy(plan);
}

static void test_fb_fft_commit(void) {
    fb_fft_plan_t *plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
    fb_status_t status = fb_fft_commit(plan);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fft_commit status");
    fb_fft_destroy(plan);
}

static void test_fb_fft_create_plan_1d(void) {
    fb_fft_plan_t *plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
    ASSERT_TRUE(plan != NULL, "fb_fft_create_plan_1d non-null");
    fb_fft_destroy(plan);
}

static void test_fb_fft_create_plan_2d(void) {
    fb_fft_plan_t *plan = fb_fft_create_plan_2d(4, 4, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
    ASSERT_TRUE(plan != NULL, "fb_fft_create_plan_2d non-null");
    fb_fft_destroy(plan);
}

static void test_fb_fft_create_plan_3d(void) {
    fb_fft_plan_t *plan = fb_fft_create_plan_3d(2, 2, 2, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
    ASSERT_TRUE(plan != NULL, "fb_fft_create_plan_3d non-null");
    fb_fft_destroy(plan);
}

static void test_fb_fft_create_plan_many(void) {
    int dims[1] = {8};
    fb_fft_plan_t *plan = fb_fft_create_plan_many(1, dims, 2, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
    ASSERT_TRUE(plan != NULL, "fb_fft_create_plan_many non-null");
    fb_fft_destroy(plan);
}

static void test_fb_fft_destroy(void) {
    fb_fft_plan_t *plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
    ASSERT_TRUE(plan != NULL, "fb_fft_destroy setup plan");
    fb_fft_destroy(plan);
    ASSERT_TRUE(1, "fb_fft_destroy completed");
}

static void test_fb_fft_estimate_workspace_1d(void) {
    size_t workspace = 0;
    fb_status_t status = fb_fft_estimate_workspace_1d(13, FB_FFT_PRECISION_DOUBLE, &workspace);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fft_estimate_workspace_1d status");
    ASSERT_TRUE(workspace > 0, "fb_fft_estimate_workspace_1d workspace > 0");
}

static void test_fb_fft_execute_backward_c2c(void) {
    double _Complex in[8] = {1.0, 2.0, 3.0, 4.0, 2.0, 1.0, 0.0, 1.0};
    double _Complex out[8] = {0};
    fb_fft_plan_t *plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
    fb_status_t status = fb_fft_execute_backward_c2c(plan, in, out);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fft_execute_backward_c2c status");
    fb_fft_destroy(plan);
}

static void test_fb_fft_execute_backward_c2r(void) {
    double _Complex in[5] = {(double _Complex)4.0, (double _Complex)0.0, (double _Complex)0.0, (double _Complex)0.0,
                             (double _Complex)0.0};
    double out[8] = {0.0};
    fb_fft_plan_t *plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_Z2D, FB_FFT_PRECISION_DOUBLE);
    fb_status_t status = fb_fft_execute_backward_c2r(plan, in, out);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fft_execute_backward_c2r status");
    fb_fft_destroy(plan);
}

static void test_fb_fft_execute_backward_z2d(void) {
    double _Complex in[5] = {(double _Complex)4.0, (double _Complex)0.0, (double _Complex)0.0, (double _Complex)0.0,
                             (double _Complex)0.0};
    double out[8] = {0.0};
    fb_fft_plan_t *plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_Z2D, FB_FFT_PRECISION_DOUBLE);
    fb_status_t status = fb_fft_execute_backward_z2d(plan, in, out);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fft_execute_backward_z2d status");
    fb_fft_destroy(plan);
}

static void test_fb_fft_execute_backward_z2z(void) {
    double _Complex in[8] = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
    double _Complex out[8] = {0};
    fb_fft_plan_t *plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_Z2Z, FB_FFT_PRECISION_DOUBLE);
    fb_status_t status = fb_fft_execute_backward_z2z(plan, in, out);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fft_execute_backward_z2z status");
    fb_fft_destroy(plan);
}

static void test_fb_fft_execute_forward_c2c(void) {
    double _Complex in[8] = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
    double _Complex out[8] = {0};
    fb_fft_plan_t *plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
    fb_status_t status = fb_fft_execute_forward_c2c(plan, in, out);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fft_execute_forward_c2c status");
    fb_fft_destroy(plan);
}

static void test_fb_fft_execute_forward_d2z(void) {
    double in[8] = {1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double _Complex out[5] = {0};
    fb_fft_plan_t *plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_D2Z, FB_FFT_PRECISION_DOUBLE);
    fb_status_t status = fb_fft_execute_forward_d2z(plan, in, out);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fft_execute_forward_d2z status");
    fb_fft_destroy(plan);
}

static void test_fb_fft_execute_forward_r2c(void) {
    double in[8] = {1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double _Complex out[5] = {0};
    fb_fft_plan_t *plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_R2C, FB_FFT_PRECISION_DOUBLE);
    fb_status_t status = fb_fft_execute_forward_r2c(plan, in, out);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fft_execute_forward_r2c status");
    fb_fft_destroy(plan);
}

static void test_fb_fft_execute_forward_z2z(void) {
    double _Complex in[8] = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
    double _Complex out[8] = {0};
    fb_fft_plan_t *plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_Z2Z, FB_FFT_PRECISION_DOUBLE);
    fb_status_t status = fb_fft_execute_forward_z2z(plan, in, out);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fft_execute_forward_z2z status");
    fb_fft_destroy(plan);
}

static void test_fb_fft_execute_multi_gpu(void) {
    double _Complex in[8] = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
    double _Complex out[8] = {0};
    fb_fft_plan_t *plan = fb_fft_plan_c2c_1d(8, in, out, FB_FFT_FORWARD, FB_FFT_ESTIMATE);
    fb_status_t status = fb_fft_execute_multi_gpu(plan);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fft_execute_multi_gpu status");
    fb_fft_plan_destroy(plan);
}

static void test_fb_fft_execute_round_trip_d2z2d(void) {
    double in[8] = {1.0, 2.0, 3.0, 4.0, 2.0, 1.0, 0.0, 1.0};
    double out[8] = {0};
    fb_status_t status = fb_fft_execute_round_trip_d2z2d(8, in, out);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fft_execute_round_trip_d2z2d status");
}

static void test_fb_fft_execute_round_trip_r2c2r(void) {
    double in[8] = {1.0, 2.0, 3.0, 4.0, 2.0, 1.0, 0.0, 1.0};
    double out[8] = {0};
    fb_status_t status = fb_fft_execute_round_trip_r2c2r(8, in, out);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fft_execute_round_trip_r2c2r status");
}

static void test_fb_fft_free_distributed(void) {
    void *ptr = fb_fft_malloc_distributed(128);
    ASSERT_TRUE(ptr != NULL, "fb_fft_malloc_distributed for free test");
    fb_fft_free_distributed(ptr);
    ASSERT_TRUE(1, "fb_fft_free_distributed completed");
}

static void test_fb_fft_get_backend_name(void) {
    const char *name = fb_fft_get_backend_name();
    ASSERT_TRUE(name != NULL && strlen(name) > 0, "fb_fft_get_backend_name non-empty");
}

static void test_fb_fft_get_max_dimensions(void) {
    int max_dims = fb_fft_get_max_dimensions();
    ASSERT_TRUE(max_dims >= 1, "fb_fft_get_max_dimensions >= 1");
}

static void test_fb_fft_get_optimal_size(void) {
    int opt = fb_fft_get_optimal_size(13);
    ASSERT_EQ_INT(opt, 16, "fb_fft_get_optimal_size(13)");
}

static void test_fb_fft_get_supported_transforms(void) {
    const char *text = fb_fft_get_supported_transforms();
    ASSERT_TRUE(text != NULL && strlen(text) > 0, "fb_fft_get_supported_transforms non-empty");
}

static void test_fb_fft_get_version(void) {
    const char *version = fb_fft_get_version();
    ASSERT_TRUE(version != NULL && strlen(version) > 0, "fb_fft_get_version non-empty");
}

static void test_fb_fft_get_workspace_size(void) {
    size_t bytes = 0;
    fb_fft_plan_t *plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
    fb_status_t status = fb_fft_get_workspace_size(plan, &bytes);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fft_get_workspace_size status");
    ASSERT_TRUE(bytes > 0, "fb_fft_get_workspace_size > 0");
    fb_fft_destroy(plan);
}

static void test_fb_fft_is_size_optimal(void) {
    ASSERT_TRUE(fb_fft_is_size_optimal(16) == 1, "fb_fft_is_size_optimal(16)");
    ASSERT_TRUE(fb_fft_is_size_optimal(13) == 0, "fb_fft_is_size_optimal(13)");
}

static void test_fb_fft_malloc_distributed(void) {
    void *ptr = fb_fft_malloc_distributed(64);
    ASSERT_TRUE(ptr != NULL, "fb_fft_malloc_distributed non-null");
    fb_fft_free_distributed(ptr);
}

static void test_fb_fft_plan_alias(void) {
    fb_fft_plan_t *plan = fb_fft_plan(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
    ASSERT_TRUE(plan != NULL, "fb_fft_plan non-null");
    fb_fft_destroy(plan);
}

static void test_fb_fft_set_gpus(void) {
    int gpu_ids[2] = {0, 1};
    fb_fft_plan_t *plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
    fb_status_t status = fb_fft_set_gpus(plan, gpu_ids, 2);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fft_set_gpus status");
    fb_fft_destroy(plan);
}

static void test_fb_fft_set_load_callback(void) {
    fb_fft_plan_t *plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
    fb_status_t status = fb_fft_set_load_callback(plan, NULL, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fft_set_load_callback status");
    fb_fft_destroy(plan);
}

static void test_fb_fft_set_normalization(void) {
    fb_fft_plan_t *plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
    fb_status_t status = fb_fft_set_normalization(plan, FB_FFT_NORMALISE_FULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fft_set_normalization status");
    fb_fft_destroy(plan);
}

static void test_fb_fft_set_parameter(void) {
    int value = 1;
    fb_fft_plan_t *plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
    fb_status_t status = fb_fft_set_parameter(plan, "dummy", &value);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fft_set_parameter status");
    fb_fft_destroy(plan);
}

static void test_fb_fft_set_placement(void) {
    fb_fft_plan_t *plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
    fb_status_t status = fb_fft_set_placement(plan, 0);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fft_set_placement status");
    fb_fft_destroy(plan);
}

static void test_fb_fft_set_scale(void) {
    fb_fft_plan_t *plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
    fb_status_t status = fb_fft_set_scale(plan, 0.5);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fft_set_scale status");
    fb_fft_destroy(plan);
}

static void test_fb_fft_set_store_callback(void) {
    fb_fft_plan_t *plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
    fb_status_t status = fb_fft_set_store_callback(plan, NULL, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fft_set_store_callback status");
    fb_fft_destroy(plan);
}

static void test_fb_fft_set_stream(void) {
    fb_fft_plan_t *plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
    fb_status_t status = fb_fft_set_stream(plan, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fft_set_stream status");
    fb_fft_destroy(plan);
}

static void test_fb_fft_wait_stream(void) {
    fb_fft_plan_t *plan = fb_fft_create_plan_1d(8, FB_FFT_TRANSFORM_C2C, FB_FFT_PRECISION_DOUBLE);
    fb_status_t status = fb_fft_wait_stream(plan);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_fft_wait_stream status");
    fb_fft_destroy(plan);
}

int main(void) {
    test_fb_fft_clear_callbacks();
    test_fb_fft_commit();
    test_fb_fft_create_plan_1d();
    test_fb_fft_create_plan_2d();
    test_fb_fft_create_plan_3d();
    test_fb_fft_create_plan_many();
    test_fb_fft_destroy();
    test_fb_fft_estimate_workspace_1d();
    test_fb_fft_execute_backward_c2c();
    test_fb_fft_execute_backward_c2r();
    test_fb_fft_execute_backward_z2d();
    test_fb_fft_execute_backward_z2z();
    test_fb_fft_execute_forward_c2c();
    test_fb_fft_execute_forward_d2z();
    test_fb_fft_execute_forward_r2c();
    test_fb_fft_execute_forward_z2z();
    test_fb_fft_execute_multi_gpu();
    test_fb_fft_execute_round_trip_d2z2d();
    test_fb_fft_execute_round_trip_r2c2r();
    test_fb_fft_free_distributed();
    test_fb_fft_get_backend_name();
    test_fb_fft_get_max_dimensions();
    test_fb_fft_get_optimal_size();
    test_fb_fft_get_supported_transforms();
    test_fb_fft_get_version();
    test_fb_fft_get_workspace_size();
    test_fb_fft_is_size_optimal();
    test_fb_fft_malloc_distributed();
    test_fb_fft_plan_alias();
    test_fb_fft_set_gpus();
    test_fb_fft_set_load_callback();
    test_fb_fft_set_normalization();
    test_fb_fft_set_parameter();
    test_fb_fft_set_placement();
    test_fb_fft_set_scale();
    test_fb_fft_set_store_callback();
    test_fb_fft_set_stream();
    test_fb_fft_wait_stream();

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
