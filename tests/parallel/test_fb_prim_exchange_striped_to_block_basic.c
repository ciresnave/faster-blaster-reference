#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_exchange_striped_to_block_basic");

    TEST_CASE("fb_prim_exchange_striped_to_block remaps stripes back into blocks");
    float input[6] = {0.0F, 2.0F, 4.0F, 1.0F, 3.0F, 5.0F};
    float output[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    fb_status_t status = fb_prim_exchange_striped_to_block(6, input, output, 2);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_exchange_striped_to_block status");
    ASSERT_EQ_FLT(output[0], 0.0F, 1e-6F, "fb_prim_exchange_striped_to_block out[0]");
    ASSERT_EQ_FLT(output[1], 1.0F, 1e-6F, "fb_prim_exchange_striped_to_block out[1]");
    ASSERT_EQ_FLT(output[2], 2.0F, 1e-6F, "fb_prim_exchange_striped_to_block out[2]");
    ASSERT_EQ_FLT(output[3], 3.0F, 1e-6F, "fb_prim_exchange_striped_to_block out[3]");
    ASSERT_EQ_FLT(output[4], 4.0F, 1e-6F, "fb_prim_exchange_striped_to_block out[4]");
    ASSERT_EQ_FLT(output[5], 5.0F, 1e-6F, "fb_prim_exchange_striped_to_block out[5]");

    TEST_CASE("fb_prim_exchange_striped_to_block invalid block_size and NULL input return invalid");
    status = fb_prim_exchange_striped_to_block(6, input, output, 0);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_exchange_striped_to_block block_size invalid");
    status = fb_prim_exchange_striped_to_block(6, NULL, output, 2);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_exchange_striped_to_block NULL input invalid");

    print_test_summary("fb_prim_exchange_striped_to_block_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
