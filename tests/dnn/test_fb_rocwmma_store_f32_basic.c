#include "fb_dnn.h"
#include "test_common.h"

#ifndef FB_WMMA_TILE
#define FB_WMMA_TILE 256
#endif

enum {
    FB_WMMA_DIM = 16,
    FB_WMMA_LDM = 24,
};

typedef struct { float data[FB_WMMA_TILE]; } fb_wmma_frag_f32_t;

extern fb_status_t fb_rocwmma_store_f32(float *ptr, int ldm, const fb_wmma_frag_f32_t *frag);

static float pattern_value(int row, int col) {
    return (float)(row * 16 + col) * 0.5f;
}

static void fill_fragment_pattern(fb_wmma_frag_f32_t *frag) {
    for (int row = 0; row < FB_WMMA_DIM; ++row) {
        for (int col = 0; col < FB_WMMA_DIM; ++col) {
            frag->data[row * FB_WMMA_DIM + col] = pattern_value(row, col);
        }
    }
}

static void test_fb_rocwmma_store_f32_invalid_args(void) {
    TEST_CASE("fb_rocwmma_store_f32 rejects invalid arguments");

    fb_wmma_frag_f32_t frag = {{0.0f}};
    float matrix[FB_WMMA_DIM * FB_WMMA_LDM] = {0.0f};

    ASSERT_EQ_INT((int)fb_rocwmma_store_f32(NULL, FB_WMMA_LDM, &frag),
                  (int)FB_STATUS_INVALID_ARG, "fb_rocwmma_store_f32 null matrix");
    ASSERT_EQ_INT((int)fb_rocwmma_store_f32(matrix, FB_WMMA_LDM, NULL),
                  (int)FB_STATUS_INVALID_ARG, "fb_rocwmma_store_f32 null fragment");
    ASSERT_EQ_INT((int)fb_rocwmma_store_f32(matrix, FB_WMMA_DIM - 1, &frag),
                  (int)FB_STATUS_INVALID_ARG, "fb_rocwmma_store_f32 short leading dimension");
}

static void test_fb_rocwmma_store_f32_row_major_store(void) {
    TEST_CASE("fb_rocwmma_store_f32 stores fragment into row-major matrix");

    fb_wmma_frag_f32_t frag;
    float matrix[FB_WMMA_DIM * FB_WMMA_LDM];
    fb_status_t status;

    fill_fragment_pattern(&frag);
    for (int idx = 0; idx < FB_WMMA_DIM * FB_WMMA_LDM; ++idx) {
        matrix[idx] = -91.0f;
    }

    status = fb_rocwmma_store_f32(matrix, FB_WMMA_LDM, &frag);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_rocwmma_store_f32 status");
    ASSERT_EQ_FLT(matrix[0 * FB_WMMA_LDM + 0], pattern_value(0, 0), 1e-6f, "row0 col0");
    ASSERT_EQ_FLT(matrix[1 * FB_WMMA_LDM + 15], pattern_value(1, 15), 1e-6f, "row1 col15");
    ASSERT_EQ_FLT(matrix[6 * FB_WMMA_LDM + 8], pattern_value(6, 8), 1e-6f, "row6 col8");
    ASSERT_EQ_FLT(matrix[13 * FB_WMMA_LDM + 4], pattern_value(13, 4), 1e-6f, "row13 col4");
    ASSERT_EQ_FLT(matrix[15 * FB_WMMA_LDM + 15], pattern_value(15, 15), 1e-6f, "row15 col15");
    ASSERT_EQ_FLT(matrix[2 * FB_WMMA_LDM + 16], -91.0f, 1e-6f, "row2 padding untouched");
    ASSERT_EQ_FLT(matrix[15 * FB_WMMA_LDM + 23], -91.0f, 1e-6f, "last-row padding untouched");
}

int main(void) {
    TEST_SUITE("fb_rocwmma_store_f32 basic");
    reset_test_stats();

    test_fb_rocwmma_store_f32_invalid_args();
    test_fb_rocwmma_store_f32_row_major_store();

    print_test_summary("fb_rocwmma_store_f32 basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}