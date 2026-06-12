#include "fb_geodl.h"
#include "test_common.h"

static void test_fb_irrep_tensor_product_rejects_invalid_args(void) {
    TEST_CASE("fb_irrep_tensor_product rejects invalid arguments");

    const float x1[1] = {1.0f};
    const float x2[1] = {2.0f};
    const float coeffs[1] = {1.0f};
    float result[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_irrep_tensor_product(NULL, 0, x2, 0, coeffs, 0, result),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_irrep_tensor_product rejects null x1");
    ASSERT_EQ_INT((int)fb_irrep_tensor_product(x1, 0, NULL, 0, coeffs, 0, result),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_irrep_tensor_product rejects null x2");
    ASSERT_EQ_INT((int)fb_irrep_tensor_product(x1, 0, x2, 0, NULL, 0, result),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_irrep_tensor_product rejects null coefficients");
    ASSERT_EQ_INT((int)fb_irrep_tensor_product(x1, 0, x2, 0, coeffs, 0, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_irrep_tensor_product rejects null output");
}

static void test_fb_irrep_tensor_product_matches_known_scalar_coupling(void) {
    TEST_CASE("fb_irrep_tensor_product matches a known l=1 x l=1 -> l=0 coupling");

    const float x1[3] = {1.0f, 2.0f, 3.0f};
    const float x2[3] = {4.0f, 5.0f, 6.0f};
    float coeffs[9] = {0.0f};
    float result[1] = {0.0f};
    const float expected = -4.6188021535f;

    ASSERT_EQ_INT((int)fb_clebsch_gordan_coefficients(1, 1, 0, coeffs),
                  (int)FB_STATUS_SUCCESS,
                  "fb_irrep_tensor_product coefficient setup status");
    ASSERT_EQ_INT((int)fb_irrep_tensor_product(x1, 1, x2, 1, coeffs, 0, result),
                  (int)FB_STATUS_SUCCESS,
                  "fb_irrep_tensor_product status");
    ASSERT_EQ_FLT(result[0], expected, 1e-5f, "fb_irrep_tensor_product scalar result");
}

int main(void) {
    TEST_SUITE("fb_irrep_tensor_product basic");
    reset_test_stats();

    test_fb_irrep_tensor_product_rejects_invalid_args();
    test_fb_irrep_tensor_product_matches_known_scalar_coupling();

    print_test_summary("fb_irrep_tensor_product basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}