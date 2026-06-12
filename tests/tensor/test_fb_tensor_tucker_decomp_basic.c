#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_tucker_decomp_rejects_invalid_arguments(void) {
    TEST_SUITE("fb_tensor_tucker_decomp basic");
    TEST_CASE("fb_tensor_tucker_decomp rejects invalid arguments");

    const int shape[3] = {2, 2, 2};
    const int ranks[3] = {1, 1, 1};
    const int bad_ranks[3] = {1, 0, 1};
    const float tensor[8] = {0.0f};
    float core[1] = {0.0f};
    float f0[2] = {0.0f, 0.0f};
    float f1[2] = {0.0f, 0.0f};
    float f2[2] = {0.0f, 0.0f};
    float *factors[3] = {f0, f1, f2};
    float *bad_factors[3] = {f0, NULL, f2};

    ASSERT_EQ_INT((int)fb_tensor_tucker_decomp(NULL, shape, ranks, core, factors),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_tucker_decomp rejects null tensor");
    ASSERT_EQ_INT((int)fb_tensor_tucker_decomp(tensor, NULL, ranks, core, factors),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_tucker_decomp rejects null shape");
    ASSERT_EQ_INT((int)fb_tensor_tucker_decomp(tensor, shape, NULL, core, factors),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_tucker_decomp rejects null ranks");
    ASSERT_EQ_INT((int)fb_tensor_tucker_decomp(tensor, shape, ranks, NULL, factors),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_tucker_decomp rejects null core");
    ASSERT_EQ_INT((int)fb_tensor_tucker_decomp(tensor, shape, ranks, core, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_tucker_decomp rejects null factors array");
    ASSERT_EQ_INT((int)fb_tensor_tucker_decomp(tensor, shape, bad_ranks, core, factors),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_tucker_decomp rejects nonpositive ranks");
    ASSERT_EQ_INT((int)fb_tensor_tucker_decomp(tensor, shape, ranks, core, bad_factors),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_tucker_decomp rejects missing factor matrix");
}

static void test_fb_tensor_tucker_decomp_extracts_basis_factors_for_a_basis_tensor(void) {
    TEST_CASE("fb_tensor_tucker_decomp extracts unit basis factors for a basis tensor");

    const int shape[3] = {2, 2, 2};
    const int ranks[3] = {1, 1, 1};
    const float tensor[8] = {
        6.0f, 0.0f,
        0.0f, 0.0f,
        0.0f, 0.0f,
        0.0f, 0.0f
    };
    float core[1] = {0.0f};
    float f0[2] = {0.0f, 0.0f};
    float f1[2] = {0.0f, 0.0f};
    float f2[2] = {0.0f, 0.0f};
    float *factors[3] = {f0, f1, f2};

    ASSERT_EQ_INT((int)fb_tensor_tucker_decomp(tensor, shape, ranks, core, factors),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_tucker_decomp status");

    ASSERT_EQ_FLT(f0[0], 1.0f, 1e-6f, "fb_tensor_tucker_decomp factor 0 support basis");
    ASSERT_EQ_FLT(f0[1], 0.0f, 1e-6f, "fb_tensor_tucker_decomp factor 0 off-support basis");
    ASSERT_EQ_FLT(f1[0], 1.0f, 1e-6f, "fb_tensor_tucker_decomp factor 1 support basis");
    ASSERT_EQ_FLT(f1[1], 0.0f, 1e-6f, "fb_tensor_tucker_decomp factor 1 off-support basis");
    ASSERT_EQ_FLT(f2[0], 1.0f, 1e-6f, "fb_tensor_tucker_decomp factor 2 support basis");
    ASSERT_EQ_FLT(f2[1], 0.0f, 1e-6f, "fb_tensor_tucker_decomp factor 2 off-support basis");
    ASSERT_EQ_FLT(core[0], 6.0f, 1e-5f, "fb_tensor_tucker_decomp core value");
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_tucker_decomp_rejects_invalid_arguments();
    test_fb_tensor_tucker_decomp_extracts_basis_factors_for_a_basis_tensor();
    print_test_summary("fb_tensor_tucker_decomp basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}