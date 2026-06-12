#include "fb_tensor.h"
#include "test_common.h"

static void reconstruct_rank1_tensor(const float *a,
                                     const float *b,
                                     const float *c,
                                     float *tensor) {
    int index = 0;
    for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 2; ++j) {
            for (int k = 0; k < 2; ++k) {
                tensor[index++] = a[i] * b[j] * c[k];
            }
        }
    }
}

static void test_fb_tensor_cp_decomp_rejects_invalid_arguments(void) {
    TEST_SUITE("fb_tensor_cp_decomp basic");
    TEST_CASE("fb_tensor_cp_decomp rejects invalid arguments");

    const int shape[3] = {2, 2, 2};
    const float tensor[8] = {0.0f};
    float f0[2] = {0.0f, 0.0f};
    float f1[2] = {0.0f, 0.0f};
    float f2[2] = {0.0f, 0.0f};
    float *factors[3] = {f0, f1, f2};
    float *bad_factors[3] = {f0, NULL, f2};

    ASSERT_EQ_INT((int)fb_tensor_cp_decomp(NULL, shape, 1, 4, 0.0f, factors),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_cp_decomp rejects null tensor");
    ASSERT_EQ_INT((int)fb_tensor_cp_decomp(tensor, NULL, 1, 4, 0.0f, factors),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_cp_decomp rejects null shape");
    ASSERT_EQ_INT((int)fb_tensor_cp_decomp(tensor, shape, 1, 4, 0.0f, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_cp_decomp rejects null factors array");
    ASSERT_EQ_INT((int)fb_tensor_cp_decomp(tensor, shape, 0, 4, 0.0f, factors),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_cp_decomp rejects nonpositive rank");
    ASSERT_EQ_INT((int)fb_tensor_cp_decomp(tensor, shape, 1, 0, 0.0f, factors),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_cp_decomp rejects nonpositive max_iter");
    ASSERT_EQ_INT((int)fb_tensor_cp_decomp(tensor, shape, 1, 4, 0.0f, bad_factors),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_cp_decomp rejects missing factor matrix");
}

static void test_fb_tensor_cp_decomp_reconstructs_a_rank1_basis_tensor(void) {
    TEST_CASE("fb_tensor_cp_decomp reconstructs a rank-1 basis tensor with exact support");

    const int shape[3] = {2, 2, 2};
    const float tensor[8] = {
        6.0f, 0.0f,
        0.0f, 0.0f,
        0.0f, 0.0f,
        0.0f, 0.0f
    };
    float f0[2] = {0.0f, 0.0f};
    float f1[2] = {0.0f, 0.0f};
    float f2[2] = {0.0f, 0.0f};
    float reconstructed[8] = {0.0f};
    float *factors[3] = {f0, f1, f2};

    ASSERT_EQ_INT((int)fb_tensor_cp_decomp(tensor, shape, 1, 3, 0.0f, factors),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_cp_decomp status");

    ASSERT_TRUE(f0[0] > 0.0f, "fb_tensor_cp_decomp keeps support coefficient in factor 0 positive");
    ASSERT_TRUE(f1[0] > 0.0f, "fb_tensor_cp_decomp keeps support coefficient in factor 1 positive");
    ASSERT_TRUE(f2[0] > 0.0f, "fb_tensor_cp_decomp keeps support coefficient in factor 2 positive");
    ASSERT_EQ_FLT(f0[1], 0.0f, 1e-6f, "fb_tensor_cp_decomp factor 0 off-support entry");
    ASSERT_EQ_FLT(f1[1], 0.0f, 1e-6f, "fb_tensor_cp_decomp factor 1 off-support entry");
    ASSERT_EQ_FLT(f2[1], 0.0f, 1e-6f, "fb_tensor_cp_decomp factor 2 off-support entry");

    reconstruct_rank1_tensor(f0, f1, f2, reconstructed);
    ASSERT_EQ_FLT(reconstructed[0], 6.0f, 1e-3f, "fb_tensor_cp_decomp reconstructed support value");
    for (int index = 1; index < 8; ++index) {
        char message[64];
        snprintf(message, sizeof(message), "fb_tensor_cp_decomp reconstructed zero entry %d", index);
        ASSERT_EQ_FLT(reconstructed[index], 0.0f, 1e-6f, message);
    }
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_cp_decomp_rejects_invalid_arguments();
    test_fb_tensor_cp_decomp_reconstructs_a_rank1_basis_tensor();
    print_test_summary("fb_tensor_cp_decomp basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}