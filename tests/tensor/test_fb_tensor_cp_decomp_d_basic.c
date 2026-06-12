#include "fb_tensor.h"
#include "test_common.h"

static void reconstruct_rank1_tensor_d(const double *a,
                                       const double *b,
                                       const double *c,
                                       double *tensor) {
    int index = 0;
    for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 2; ++j) {
            for (int k = 0; k < 2; ++k) {
                tensor[index++] = a[i] * b[j] * c[k];
            }
        }
    }
}

static void test_fb_tensor_cp_decomp_d_rejects_invalid_arguments(void) {
    TEST_SUITE("fb_tensor_cp_decomp_d basic");
    TEST_CASE("fb_tensor_cp_decomp_d rejects invalid arguments");

    const int shape[3] = {2, 2, 2};
    const double tensor[8] = {0.0};
    double f0[2] = {0.0, 0.0};
    double f1[2] = {0.0, 0.0};
    double f2[2] = {0.0, 0.0};
    double *factors[3] = {f0, f1, f2};
    double *bad_factors[3] = {f0, f1, NULL};

    ASSERT_EQ_INT((int)fb_tensor_cp_decomp_d(NULL, shape, 1, 4, 0.0, factors),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_cp_decomp_d rejects null tensor");
    ASSERT_EQ_INT((int)fb_tensor_cp_decomp_d(tensor, NULL, 1, 4, 0.0, factors),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_cp_decomp_d rejects null shape");
    ASSERT_EQ_INT((int)fb_tensor_cp_decomp_d(tensor, shape, 1, 4, 0.0, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_cp_decomp_d rejects null factors array");
    ASSERT_EQ_INT((int)fb_tensor_cp_decomp_d(tensor, shape, 0, 4, 0.0, factors),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_cp_decomp_d rejects nonpositive rank");
    ASSERT_EQ_INT((int)fb_tensor_cp_decomp_d(tensor, shape, 1, 0, 0.0, factors),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_cp_decomp_d rejects nonpositive max_iter");
    ASSERT_EQ_INT((int)fb_tensor_cp_decomp_d(tensor, shape, 1, 4, 0.0, bad_factors),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_cp_decomp_d rejects missing factor matrix");
}

static void test_fb_tensor_cp_decomp_d_reconstructs_a_rank1_basis_tensor(void) {
    TEST_CASE("fb_tensor_cp_decomp_d reconstructs a rank-1 basis tensor with exact support");

    const int shape[3] = {2, 2, 2};
    const double tensor[8] = {
        6.0, 0.0,
        0.0, 0.0,
        0.0, 0.0,
        0.0, 0.0
    };
    double f0[2] = {0.0, 0.0};
    double f1[2] = {0.0, 0.0};
    double f2[2] = {0.0, 0.0};
    double reconstructed[8] = {0.0};
    double *factors[3] = {f0, f1, f2};

    ASSERT_EQ_INT((int)fb_tensor_cp_decomp_d(tensor, shape, 1, 3, 0.0, factors),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_cp_decomp_d status");

    ASSERT_TRUE(f0[0] > 0.0, "fb_tensor_cp_decomp_d keeps support coefficient in factor 0 positive");
    ASSERT_TRUE(f1[0] > 0.0, "fb_tensor_cp_decomp_d keeps support coefficient in factor 1 positive");
    ASSERT_TRUE(f2[0] > 0.0, "fb_tensor_cp_decomp_d keeps support coefficient in factor 2 positive");
    ASSERT_EQ_DBL(f0[1], 0.0, 1e-12, "fb_tensor_cp_decomp_d factor 0 off-support entry");
    ASSERT_EQ_DBL(f1[1], 0.0, 1e-12, "fb_tensor_cp_decomp_d factor 1 off-support entry");
    ASSERT_EQ_DBL(f2[1], 0.0, 1e-12, "fb_tensor_cp_decomp_d factor 2 off-support entry");

    reconstruct_rank1_tensor_d(f0, f1, f2, reconstructed);
    ASSERT_EQ_DBL(reconstructed[0], 6.0, 1e-3, "fb_tensor_cp_decomp_d reconstructed support value");
    for (int index = 1; index < 8; ++index) {
        char message[66];
        snprintf(message, sizeof(message), "fb_tensor_cp_decomp_d reconstructed zero entry %d", index);
        ASSERT_EQ_DBL(reconstructed[index], 0.0, 1e-12, message);
    }
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_cp_decomp_d_rejects_invalid_arguments();
    test_fb_tensor_cp_decomp_d_reconstructs_a_rank1_basis_tensor();
    print_test_summary("fb_tensor_cp_decomp_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}