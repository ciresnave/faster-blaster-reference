#include "fb_stats.h"
#include "test_common.h"

#include <math.h>

static void test_fb_svd_truncated_recovers_rank_one_diagonal_matrix(void) {
    TEST_CASE("fb_svd_truncated recovers the leading singular triplet of a rank-one diagonal matrix");

    const float A[4] = {
        3.0f, 0.0f,
        0.0f, 0.0f
    };
    float U[2] = {0.0f, 0.0f};
    float S[1] = {0.0f};
    float Vt[2] = {0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_svd_truncated(A, 2, 2, 1, U, S, Vt),
                  (int)FB_STATUS_SUCCESS,
                  "fb_svd_truncated status");
    ASSERT_EQ_FLT(S[0], 3.0f, 1e-4f, "fb_svd_truncated singular value");
    ASSERT_TRUE(fabsf(U[0]) > 0.999f, "fb_svd_truncated leading left vector aligns with first basis axis");
    ASSERT_TRUE(fabsf(U[1]) < 1e-4f, "fb_svd_truncated leading left vector has negligible second component");
    ASSERT_TRUE(fabsf(Vt[0]) > 0.999f, "fb_svd_truncated leading right vector aligns with first basis axis");
    ASSERT_TRUE(fabsf(Vt[1]) < 1e-4f, "fb_svd_truncated leading right vector has negligible second component");
}

static void test_fb_svd_truncated_invalid_args(void) {
    TEST_CASE("fb_svd_truncated rejects invalid arguments");

    const float A[1] = {1.0f};
    float U[1] = {0.0f};
    float S[1] = {0.0f};
    float Vt[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_svd_truncated(A, 1, 1, 0, U, S, Vt),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_svd_truncated rejects nonpositive rank");
}

int main(void) {
    TEST_SUITE("fb_svd_truncated basic");
    reset_test_stats();

    test_fb_svd_truncated_recovers_rank_one_diagonal_matrix();
    test_fb_svd_truncated_invalid_args();

    print_test_summary("fb_svd_truncated basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}