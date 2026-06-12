#include "fb_dnn.h"
#include "test_common.h"

#ifndef FB_WMMA_TILE
#define FB_WMMA_TILE 256
#endif

typedef struct { float data[FB_WMMA_TILE]; } fb_wmma_frag_f32_t;

extern fb_status_t fb_rocwmma_load_f32(fb_wmma_frag_f32_t *frag, const float *ptr, int ldm);

static void fill_row_major_matrix_f32(float *matrix, int rows, int cols, int ldm) {
    for (int row = 0; row < rows; ++row) {
        for (int col = 0; col < cols; ++col) {
            matrix[row * ldm + col] = (float)(row * 100 + col);
        }
    }
}

static void test_fb_rocwmma_load_f32_loads_row_major_fragment(void) {
    TEST_CASE("fb_rocwmma_load_f32 loads representative row-major fragment elements");

    float matrix[16 * 18] = {0.0F};
    fb_wmma_frag_f32_t frag = {{0.0F}};

    fill_row_major_matrix_f32(matrix, 16, 16, 18);

    fb_status_t status = fb_rocwmma_load_f32(&frag, matrix, 18);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_rocwmma_load_f32 status");
    ASSERT_EQ_FLT(frag.data[0], 0.0F, 1e-6F, "load_f32 elem(0,0)");
    ASSERT_EQ_FLT(frag.data[12], 12.0F, 1e-6F, "load_f32 elem(0,12)");
    ASSERT_EQ_FLT(frag.data[6 * 16 + 11], 611.0F, 1e-6F, "load_f32 elem(6,11)");
    ASSERT_EQ_FLT(frag.data[15 * 16 + 15], 1515.0F, 1e-6F, "load_f32 elem(15,15)");
}

static void test_fb_rocwmma_load_f32_invalid_args(void) {
    TEST_CASE("fb_rocwmma_load_f32 rejects invalid arguments");

    float matrix[16 * 16] = {0.0F};
    fb_wmma_frag_f32_t frag = {{0.0F}};

    ASSERT_EQ_INT((int)fb_rocwmma_load_f32(NULL, matrix, 16),
                  (int)FB_STATUS_INVALID_ARG,
                  "load_f32 rejects null fragment");
    ASSERT_EQ_INT((int)fb_rocwmma_load_f32(&frag, NULL, 16),
                  (int)FB_STATUS_INVALID_ARG,
                  "load_f32 rejects null matrix");
    ASSERT_EQ_INT((int)fb_rocwmma_load_f32(&frag, matrix, 15),
                  (int)FB_STATUS_INVALID_ARG,
                  "load_f32 rejects short leading dimension");
}

int main(void) {
    TEST_SUITE("fb_rocwmma_load_f32 basic");
    reset_test_stats();

    test_fb_rocwmma_load_f32_loads_row_major_fragment();
    test_fb_rocwmma_load_f32_invalid_args();

    print_test_summary("fb_rocwmma_load_f32 basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}