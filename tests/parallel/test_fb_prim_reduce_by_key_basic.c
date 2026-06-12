#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_reduce_by_key_basic");

    TEST_CASE("fb_prim_reduce_by_key collapses contiguous key runs");
    int keys[6] = {1, 1, 2, 2, 2, 4};
    float values[6] = {1.5F, 2.5F, 10.0F, 20.0F, -5.0F, 7.0F};
    int unique_keys[6] = {0, 0, 0, 0, 0, 0};
    float results[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    int out_n = -1;
    fb_status_t status = fb_prim_reduce_by_key(6, keys, values, unique_keys, results, &out_n);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_reduce_by_key status");
    ASSERT_EQ_INT(out_n, 3, "fb_prim_reduce_by_key group count");
    ASSERT_EQ_INT(unique_keys[0], 1, "fb_prim_reduce_by_key key[0]");
    ASSERT_EQ_INT(unique_keys[1], 2, "fb_prim_reduce_by_key key[1]");
    ASSERT_EQ_INT(unique_keys[2], 4, "fb_prim_reduce_by_key key[2]");
    ASSERT_EQ_FLT(results[0], 4.0F, 1e-6F, "fb_prim_reduce_by_key result[0]");
    ASSERT_EQ_FLT(results[1], 25.0F, 1e-6F, "fb_prim_reduce_by_key result[1]");
    ASSERT_EQ_FLT(results[2], 7.0F, 1e-6F, "fb_prim_reduce_by_key result[2]");

    TEST_CASE("fb_prim_reduce_by_key invalid n = 0 and NULL buffers return invalid");
    status = fb_prim_reduce_by_key(0, keys, values, unique_keys, results, &out_n);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_reduce_by_key n = 0 invalid");
    status = fb_prim_reduce_by_key(6, NULL, values, unique_keys, results, &out_n);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_reduce_by_key NULL keys invalid");
    status = fb_prim_reduce_by_key(6, keys, values, unique_keys, results, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_reduce_by_key NULL out_n invalid");

    print_test_summary("fb_prim_reduce_by_key_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
