#include "fb_dnn.h"
#include "test_common.h"

#include <math.h>

static void test_fb_rnn_forward_matches_single_step_tanh_dynamics(void) {
    TEST_SUITE("fb_rnn_forward basic");
    TEST_CASE("fb_rnn_forward computes a single-step tanh state update");

    const float input[1] = {2.0f};
    const float w_ih[1] = {1.0f};
    const float w_hh[1] = {0.0f};
    float output[1] = {0.0f};
    float h_n[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_rnn_forward(input, NULL, w_ih, w_hh, NULL, output, h_n, 1, 1, 1, 1),
                  (int)FB_STATUS_SUCCESS, "fb_rnn_forward status");
    ASSERT_EQ_FLT(output[0], tanhf(2.0f), 1e-5f, "fb_rnn_forward output");
    ASSERT_EQ_FLT(h_n[0], tanhf(2.0f), 1e-5f, "fb_rnn_forward hidden");
}

int main(void) {
    reset_test_stats();
    test_fb_rnn_forward_matches_single_step_tanh_dynamics();
    print_test_summary("fb_rnn_forward basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}