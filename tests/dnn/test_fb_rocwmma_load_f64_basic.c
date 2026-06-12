#include "fb_dnn.h"
#include "test_common.h"

#ifndef FB_WMMA_TILE
#define FB_WMMA_TILE 256
#endif

typedef struct { double data[FB_WMMA_TILE]; } fb_wmma_frag_f64_t;

extern fb_status_t fb_rocwmma_load_f64(fb_wmma_frag_f64_t *frag, const double *ptr, int ldm);

static void fill_row_major_matrix_f64(double *matrix, int rows, int cols, int ldm) {
    for (int row = 0; row < rows; ++row) {
        for (int col = 0; col < cols; ++col) {
            matrix[row * ldm + col] = (double)(row * 100 + col);
        }
    }
}

static void test_fb_rocwmma_load_f64_loads_row_major_fragment(void) {
    TEST_CASE("fb_rocwmma_load_f64 loads representative row-major fragment elements");

    double matrix[16 * 17] = {0.0};
    fb_wmma_frag_f64_t frag = {{0.0}};

    fill_row_major_matrix_f64(matrix, 16, 16, 17);

    fb_status_t status = fb_rocwmma_load_f64(&frag, matrix, 17);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_rocwmma_load_f64 status");
    ASSERT_EQ_DBL(frag.data[0], 0.0, 1e-12, "load_f64 elem(0,0)");
    ASSERT_EQ_DBL(frag.data[10], 10.0, 1e-12, "load_f64 elem(0,10)");
    ASSERT_EQ_DBL(frag.data[9 * 16 + 4], 904.0, 1e-12, "load_f64 elem(9,4)");
    ASSERT_EQ_DBL(frag.data[15 * 16 + 15], 1515.0, 1e-12, "load_f64 elem(15,15)");
}

static void test_fb_rocwmma_load_f64_invalid_args(void) {
    TEST_CASE("fb_rocwmma_load_f64 rejects invalid arguments");

    double matrix[16 * 16] = {0.0};
    fb_wmma_frag_f64_t frag = {{0.0}};

    ASSERT_EQ_INT((int)fb_rocwmma_load_f64(NULL, matrix, 16),
                  (int)FB_STATUS_INVALID_ARG,
                  "load_f64 rejects null fragment");
    ASSERT_EQ_INT((int)fb_rocwmma_load_f64(&frag, NULL, 16),
                  (int)FB_STATUS_INVALID_ARG,
                  "load_f64 rejects null matrix");
    ASSERT_EQ_INT((int)fb_rocwmma_load_f64(&frag, matrix, 15),
                  (int)FB_STATUS_INVALID_ARG,
                  "load_f64 rejects short leading dimension");
}

int main(void) {
    TEST_SUITE("fb_rocwmma_load_f64 basic");
    reset_test_stats();

    test_fb_rocwmma_load_f64_loads_row_major_fragment();
    test_fb_rocwmma_load_f64_invalid_args();

    print_test_summary("fb_rocwmma_load_f64 basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}