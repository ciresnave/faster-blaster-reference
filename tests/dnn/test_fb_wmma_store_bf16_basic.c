#include "fb_dnn.h"
#include "test_common.h"

#ifndef FB_WMMA_TILE
#define FB_WMMA_TILE 256
#endif

enum {
    FB_WMMA_DIM = 16,
    FB_WMMA_LDM = 18,
};

typedef struct { float data[FB_WMMA_TILE]; } fb_wmma_frag_bf16_t;

extern fb_status_t fb_wmma_store_bf16(float *ptr, int ldm, const fb_wmma_frag_bf16_t *frag);

static float pattern_value(int row, int col) {
    return (float)(row * 1000 + col) / 8.0f;
}

static void fill_fragment_pattern(fb_wmma_frag_bf16_t *frag) {
    for (int row = 0; row < FB_WMMA_DIM; ++row) {
        for (int col = 0; col < FB_WMMA_DIM; ++col) {
            frag->data[row * FB_WMMA_DIM + col] = pattern_value(row, col);
        }
    }
}

static void test_fb_wmma_store_bf16_invalid_args(void) {
    TEST_CASE("fb_wmma_store_bf16 rejects invalid arguments");

    fb_wmma_frag_bf16_t frag = {{0.0F}};
    float matrix[FB_WMMA_DIM * FB_WMMA_LDM] = {0.0F};

    ASSERT_EQ_INT((int)fb_wmma_store_bf16(NULL, FB_WMMA_LDM, &frag),
                  (int)FB_STATUS_INVALID_ARG, "fb_wmma_store_bf16 null matrix");
    ASSERT_EQ_INT((int)fb_wmma_store_bf16(matrix, FB_WMMA_LDM, NULL),
                  (int)FB_STATUS_INVALID_ARG, "fb_wmma_store_bf16 null fragment");
    ASSERT_EQ_INT((int)fb_wmma_store_bf16(matrix, FB_WMMA_DIM - 1, &frag),
                  (int)FB_STATUS_INVALID_ARG, "fb_wmma_store_bf16 short leading dimension");
}

static void test_fb_wmma_store_bf16_row_major_store(void) {
    TEST_CASE("fb_wmma_store_bf16 stores fragment into row-major matrix");

    fb_wmma_frag_bf16_t frag;
    float matrix[FB_WMMA_DIM * FB_WMMA_LDM];
    fb_status_t status;

    fill_fragment_pattern(&frag);
    for (int idx = 0; idx < FB_WMMA_DIM * FB_WMMA_LDM; ++idx) {
        matrix[idx] = -55.0F;
    }

    status = fb_wmma_store_bf16(matrix, FB_WMMA_LDM, &frag);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_wmma_store_bf16 status");
    ASSERT_EQ_FLT(matrix[0 * FB_WMMA_LDM + 0], pattern_value(0, 0), 1e-6F, "row0 col0");
    ASSERT_EQ_FLT(matrix[2 * FB_WMMA_LDM + 15], pattern_value(2, 15), 1e-6F, "row2 col15");
    ASSERT_EQ_FLT(matrix[7 * FB_WMMA_LDM + 5], pattern_value(7, 5), 1e-6F, "row7 col5");
    ASSERT_EQ_FLT(matrix[12 * FB_WMMA_LDM + 9], pattern_value(12, 9), 1e-6F, "row12 col9");
    ASSERT_EQ_FLT(matrix[15 * FB_WMMA_LDM + 15], pattern_value(15, 15), 1e-6F, "row15 col15");
    ASSERT_EQ_FLT(matrix[9 * FB_WMMA_LDM + 16], -55.0F, 1e-6F, "row9 padding untouched");
    ASSERT_EQ_FLT(matrix[15 * FB_WMMA_LDM + 17], -55.0F, 1e-6F, "last-row padding untouched");
}

int main(void) {
    TEST_SUITE("fb_wmma_store_bf16 basic");
    reset_test_stats();

    test_fb_wmma_store_bf16_invalid_args();
    test_fb_wmma_store_bf16_row_major_store();

    print_test_summary("fb_wmma_store_bf16 basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}