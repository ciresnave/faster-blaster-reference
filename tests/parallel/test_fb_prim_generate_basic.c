#include "fb_prim.h"
#include "test_common.h"

static float generate_square_plus_half(int index) {
    return (float)(index * index) + 0.5F;
}

int main(void) {
    TEST_SUITE("fb_prim_generate_basic");

    TEST_CASE("fb_prim_generate fills output from the generator callback");
    float output[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    fb_status_t status = fb_prim_generate(4, output, generate_square_plus_half);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_generate status");
    ASSERT_EQ_FLT(output[0], 0.5F, 1e-6F, "fb_prim_generate out[0]");
    ASSERT_EQ_FLT(output[1], 1.5F, 1e-6F, "fb_prim_generate out[1]");
    ASSERT_EQ_FLT(output[2], 4.5F, 1e-6F, "fb_prim_generate out[2]");
    ASSERT_EQ_FLT(output[3], 9.5F, 1e-6F, "fb_prim_generate out[3]");

    TEST_CASE("fb_prim_generate invalid n = 0 and NULL generator return invalid");
    status = fb_prim_generate(0, output, generate_square_plus_half);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_generate n = 0 invalid");
    status = fb_prim_generate(4, output, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_generate NULL generator invalid");

    print_test_summary("fb_prim_generate_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
