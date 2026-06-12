#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_scatter_basic");

    TEST_CASE("fb_prim_scatter writes elements to indexed destinations");
    float input[3] = {100.0F, 200.0F, 300.0F};
    int indices[3] = {1, 3, 0};
    float output[5] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    fb_status_t status = fb_prim_scatter(3, input, indices, output, 5);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_scatter status");
    ASSERT_EQ_FLT(output[0], 300.0F, 1e-6F, "fb_prim_scatter out[0]");
    ASSERT_EQ_FLT(output[1], 100.0F, 1e-6F, "fb_prim_scatter out[1]");
    ASSERT_EQ_FLT(output[2], 0.0F, 1e-6F, "fb_prim_scatter out[2]");
    ASSERT_EQ_FLT(output[3], 200.0F, 1e-6F, "fb_prim_scatter out[3]");
    ASSERT_EQ_FLT(output[4], 0.0F, 1e-6F, "fb_prim_scatter out[4]");

    TEST_CASE("fb_prim_scatter ignores out-of-range indices and NULL output is invalid");
    {
        float boundary_output[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int boundary_indices[3] = {0, 4, -1};
        status = fb_prim_scatter(3, input, boundary_indices, boundary_output, 4);
        ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_scatter boundary status");
        ASSERT_EQ_FLT(boundary_output[0], 100.0F, 1e-6F, "fb_prim_scatter boundary out[0]");
        ASSERT_EQ_FLT(boundary_output[1], 0.0F, 1e-6F, "fb_prim_scatter boundary out[1]");
        ASSERT_EQ_FLT(boundary_output[3], 0.0F, 1e-6F, "fb_prim_scatter boundary out[3]");
    }
    status = fb_prim_scatter(3, input, indices, NULL, 5);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_scatter NULL output invalid");

    print_test_summary("fb_prim_scatter_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
