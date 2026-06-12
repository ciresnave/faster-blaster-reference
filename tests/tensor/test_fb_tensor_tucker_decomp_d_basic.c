#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_tucker_decomp_d_rejects_invalid_arguments(void) {
    TEST_SUITE("fb_tensor_tucker_decomp_d basic");
    TEST_CASE("fb_tensor_tucker_decomp_d rejects invalid arguments");

    const int shape[3] = {2, 2, 2};
    const int ranks[3] = {1, 1, 1};
    const int bad_ranks[3] = {1, 1, 0};
    const double tensor[8] = {0.0};
    double core[1] = {0.0};
    double f0[2] = {0.0, 0.0};
    double f1[2] = {0.0, 0.0};
    double f2[2] = {0.0, 0.0};
    double *factors[3] = {f0, f1, f2};
    double *bad_factors[3] = {NULL, f1, f2};

    ASSERT_EQ_INT((int)fb_tensor_tucker_decomp_d(NULL, shape, ranks, core, factors),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_tucker_decomp_d rejects null tensor");
    ASSERT_EQ_INT((int)fb_tensor_tucker_decomp_d(tensor, NULL, ranks, core, factors),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_tucker_decomp_d rejects null shape");
    ASSERT_EQ_INT((int)fb_tensor_tucker_decomp_d(tensor, shape, NULL, core, factors),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_tucker_decomp_d rejects null ranks");
    ASSERT_EQ_INT((int)fb_tensor_tucker_decomp_d(tensor, shape, ranks, NULL, factors),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_tucker_decomp_d rejects null core");
    ASSERT_EQ_INT((int)fb_tensor_tucker_decomp_d(tensor, shape, ranks, core, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_tucker_decomp_d rejects null factors array");
    ASSERT_EQ_INT((int)fb_tensor_tucker_decomp_d(tensor, shape, bad_ranks, core, factors),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_tucker_decomp_d rejects nonpositive ranks");
    ASSERT_EQ_INT((int)fb_tensor_tucker_decomp_d(tensor, shape, ranks, core, bad_factors),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_tucker_decomp_d rejects missing factor matrix");
}

static void test_fb_tensor_tucker_decomp_d_extracts_basis_factors_for_a_basis_tensor(void) {
    TEST_CASE("fb_tensor_tucker_decomp_d extracts unit basis factors for a basis tensor");

    const int shape[3] = {2, 2, 2};
    const int ranks[3] = {1, 1, 1};
    const double tensor[8] = {
        6.0, 0.0,
        0.0, 0.0,
        0.0, 0.0,
        0.0, 0.0
    };
    double core[1] = {0.0};
    double f0[2] = {0.0, 0.0};
    double f1[2] = {0.0, 0.0};
    double f2[2] = {0.0, 0.0};
    double *factors[3] = {f0, f1, f2};

    ASSERT_EQ_INT((int)fb_tensor_tucker_decomp_d(tensor, shape, ranks, core, factors),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_tucker_decomp_d status");

    ASSERT_EQ_DBL(f0[0], 1.0, 1e-6, "fb_tensor_tucker_decomp_d factor 0 support basis");
    ASSERT_EQ_DBL(f0[1], 0.0, 1e-12, "fb_tensor_tucker_decomp_d factor 0 off-support basis");
    ASSERT_EQ_DBL(f1[0], 1.0, 1e-6, "fb_tensor_tucker_decomp_d factor 1 support basis");
    ASSERT_EQ_DBL(f1[1], 0.0, 1e-12, "fb_tensor_tucker_decomp_d factor 1 off-support basis");
    ASSERT_EQ_DBL(f2[0], 1.0, 1e-6, "fb_tensor_tucker_decomp_d factor 2 support basis");
    ASSERT_EQ_DBL(f2[1], 0.0, 1e-12, "fb_tensor_tucker_decomp_d factor 2 off-support basis");
    ASSERT_EQ_DBL(core[0], 6.0, 1e-5, "fb_tensor_tucker_decomp_d core value");
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_tucker_decomp_d_rejects_invalid_arguments();
    test_fb_tensor_tucker_decomp_d_extracts_basis_factors_for_a_basis_tensor();
    print_test_summary("fb_tensor_tucker_decomp_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}