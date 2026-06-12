#include "fb_dnn.h"
#include "test_common.h"

#ifndef FB_WMMA_TILE
#define FB_WMMA_TILE 256
#endif

typedef struct { float data[FB_WMMA_TILE]; } fb_wmma_frag_f16_t;

extern fb_status_t fb_rocwmma_load_f16(fb_wmma_frag_f16_t *frag, const float *ptr, int ldm);

static void fill_row_major_matrix_f32(float *matrix, int rows, int cols, int ldm) {
    for (int row = 0; row < rows; ++row) {
        for (int col = 0; col < cols; ++col) {
            matrix[row * ldm + col] = (float)(row * 100 + col);
        }
    }
}

static void test_fb_rocwmma_load_f16_loads_row_major_fragment(void) {
    TEST_CASE("fb_rocwmma_load_f16 loads representative row-major fragment elements");

    float matrix[16 * 20] = {0.0F};
    fb_wmma_frag_f16_t frag = {{0.0F}};

    fill_row_major_matrix_f32(matrix, 16, 16, 20);

    fb_status_t status = fb_rocwmma_load_f16(&frag, matrix, 20);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_rocwmma_load_f16 status");
    ASSERT_EQ_FLT(frag.data[0], 0.0F, 1e-6F, "load_f16 elem(0,0)");
    ASSERT_EQ_FLT(frag.data[15], 15.0F, 1e-6F, "load_f16 elem(0,15)");
    ASSERT_EQ_FLT(frag.data[5 * 16 + 7], 507.0F, 1e-6F, "load_f16 elem(5,7)");
    ASSERT_EQ_FLT(frag.data[15 * 16 + 15], 1515.0F, 1e-6F, "load_f16 elem(15,15)");
}

static void test_fb_rocwmma_load_f16_invalid_args(void) {
    TEST_CASE("fb_rocwmma_load_f16 rejects invalid arguments");

    float matrix[16 * 16] = {0.0F};
    fb_wmma_frag_f16_t frag = {{0.0F}};

    ASSERT_EQ_INT((int)fb_rocwmma_load_f16(NULL, matrix, 16),
                  (int)FB_STATUS_INVALID_ARG,
                  "load_f16 rejects null fragment");
    ASSERT_EQ_INT((int)fb_rocwmma_load_f16(&frag, NULL, 16),
                  (int)FB_STATUS_INVALID_ARG,
                  "load_f16 rejects null matrix");
    ASSERT_EQ_INT((int)fb_rocwmma_load_f16(&frag, matrix, 15),
                  (int)FB_STATUS_INVALID_ARG,
                  "load_f16 rejects short leading dimension");
}

int main(void) {
    TEST_SUITE("fb_rocwmma_load_f16 basic");
    reset_test_stats();

    test_fb_rocwmma_load_f16_loads_row_major_fragment();
    test_fb_rocwmma_load_f16_invalid_args();

    print_test_summary("fb_rocwmma_load_f16 basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}