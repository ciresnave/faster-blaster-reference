#include "fb_dnn.h"
#include "test_common.h"

#include <math.h>

static void test_fb_multi_head_attention_matches_single_head_attention_without_projection_weights(void) {
    TEST_SUITE("fb_multi_head_attention basic");
    TEST_CASE("fb_multi_head_attention matches the single-head attention result when projection weights are omitted");

    const float q[4] = {1.0f, 0.0f, 0.0f, 1.0f};
    const float k_mat[4] = {1.0f, 0.0f, 0.0f, 1.0f};
    const float v_mat[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float output[4] = {0.0f};
    const float scale = 1.0f / sqrtf(2.0f);
    const float e = expf(scale);
    const float weight_diag = e / (e + 1.0f);
    const float weight_off = 1.0f / (e + 1.0f);

    ASSERT_EQ_INT((int)fb_multi_head_attention(q, k_mat, v_mat, NULL, NULL, NULL, NULL, output, 1, 2, 2, 1),
                  (int)FB_STATUS_SUCCESS, "fb_multi_head_attention status");
    ASSERT_EQ_FLT(output[0], weight_diag * 1.0f + weight_off * 3.0f, 1e-5f, "output[0]");
    ASSERT_EQ_FLT(output[1], weight_diag * 2.0f + weight_off * 4.0f, 1e-5f, "output[1]");
    ASSERT_EQ_FLT(output[2], weight_off * 1.0f + weight_diag * 3.0f, 1e-5f, "output[2]");
    ASSERT_EQ_FLT(output[3], weight_off * 2.0f + weight_diag * 4.0f, 1e-5f, "output[3]");
}

int main(void) {
    reset_test_stats();
    test_fb_multi_head_attention_matches_single_head_attention_without_projection_weights();
    print_test_summary("fb_multi_head_attention basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}