#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_exchange_block_to_striped_basic");

    TEST_CASE("fb_prim_exchange_block_to_striped remaps block layout into stripes");
    float input[6] = {0.0F, 1.0F, 2.0F, 3.0F, 4.0F, 5.0F};
    float output[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    fb_status_t status = fb_prim_exchange_block_to_striped(6, input, output, 2);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_exchange_block_to_striped status");
    ASSERT_EQ_FLT(output[0], 0.0F, 1e-6F, "fb_prim_exchange_block_to_striped out[0]");
    ASSERT_EQ_FLT(output[1], 2.0F, 1e-6F, "fb_prim_exchange_block_to_striped out[1]");
    ASSERT_EQ_FLT(output[2], 4.0F, 1e-6F, "fb_prim_exchange_block_to_striped out[2]");
    ASSERT_EQ_FLT(output[3], 1.0F, 1e-6F, "fb_prim_exchange_block_to_striped out[3]");
    ASSERT_EQ_FLT(output[4], 3.0F, 1e-6F, "fb_prim_exchange_block_to_striped out[4]");
    ASSERT_EQ_FLT(output[5], 5.0F, 1e-6F, "fb_prim_exchange_block_to_striped out[5]");

    TEST_CASE("fb_prim_exchange_block_to_striped invalid block_size and NULL output return invalid");
    status = fb_prim_exchange_block_to_striped(6, input, output, 0);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_exchange_block_to_striped block_size invalid");
    status = fb_prim_exchange_block_to_striped(6, input, NULL, 2);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_exchange_block_to_striped NULL output invalid");

    print_test_summary("fb_prim_exchange_block_to_striped_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
