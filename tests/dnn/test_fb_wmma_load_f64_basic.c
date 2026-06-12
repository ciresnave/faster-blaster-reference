#include "fb_dnn.h"
#include "test_common.h"

#ifndef FB_WMMA_TILE
#define FB_WMMA_TILE 256
#endif

typedef struct { double data[FB_WMMA_TILE]; } fb_wmma_frag_f64_t;

extern fb_status_t fb_wmma_load_f64(fb_wmma_frag_f64_t *frag, const double *ptr, int ldm);

static void fill_row_major_matrix_f64(double *matrix, int rows, int cols, int ldm) {
    for (int row = 0; row < rows; ++row) {
        for (int col = 0; col < cols; ++col) {
            matrix[row * ldm + col] = (double)(row * 100 + col);
        }
    }
}

static void test_fb_wmma_load_f64_loads_row_major_fragment(void) {
    TEST_CASE("fb_wmma_load_f64 loads representative row-major fragment elements");

    double matrix[16 * 18] = {0.0};
    fb_wmma_frag_f64_t frag = {{0.0}};

    fill_row_major_matrix_f64(matrix, 16, 16, 18);

    fb_status_t status = fb_wmma_load_f64(&frag, matrix, 18);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_wmma_load_f64 status");
    ASSERT_EQ_DBL(frag.data[0], 0.0, 1e-12, "load_f64 elem(0,0)");
    ASSERT_EQ_DBL(frag.data[12], 12.0, 1e-12, "load_f64 elem(0,12)");
    ASSERT_EQ_DBL(frag.data[6 * 16 + 11], 611.0, 1e-12, "load_f64 elem(6,11)");
    ASSERT_EQ_DBL(frag.data[15 * 16 + 15], 1515.0, 1e-12, "load_f64 elem(15,15)");
}

static void test_fb_wmma_load_f64_invalid_args(void) {
    TEST_CASE("fb_wmma_load_f64 rejects invalid arguments");

    double matrix[16 * 16] = {0.0};
    fb_wmma_frag_f64_t frag = {{0.0}};

    ASSERT_EQ_INT((int)fb_wmma_load_f64(NULL, matrix, 16),
                  (int)FB_STATUS_INVALID_ARG,
                  "load_f64 rejects null fragment");
    ASSERT_EQ_INT((int)fb_wmma_load_f64(&frag, NULL, 16),
                  (int)FB_STATUS_INVALID_ARG,
                  "load_f64 rejects null matrix");
    ASSERT_EQ_INT((int)fb_wmma_load_f64(&frag, matrix, 15),
                  (int)FB_STATUS_INVALID_ARG,
                  "load_f64 rejects short leading dimension");
}

int main(void) {
    TEST_SUITE("fb_wmma_load_f64 basic");
    reset_test_stats();

    test_fb_wmma_load_f64_loads_row_major_fragment();
    test_fb_wmma_load_f64_invalid_args();

    print_test_summary("fb_wmma_load_f64 basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}