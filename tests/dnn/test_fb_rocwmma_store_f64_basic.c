#include "fb_dnn.h"
#include "test_common.h"

#ifndef FB_WMMA_TILE
#define FB_WMMA_TILE 256
#endif

enum {
    FB_WMMA_DIM = 16,
    FB_WMMA_LDM = 18,
};

typedef struct { double data[FB_WMMA_TILE]; } fb_wmma_frag_f64_t;

extern fb_status_t fb_rocwmma_store_f64(double *ptr, int ldm, const fb_wmma_frag_f64_t *frag);

static double pattern_value(int row, int col) {
    return (double)(row * 1000 + col) / 8.0;
}

static void fill_fragment_pattern(fb_wmma_frag_f64_t *frag) {
    for (int row = 0; row < FB_WMMA_DIM; ++row) {
        for (int col = 0; col < FB_WMMA_DIM; ++col) {
            frag->data[row * FB_WMMA_DIM + col] = pattern_value(row, col);
        }
    }
}

static void test_fb_rocwmma_store_f64_invalid_args(void) {
    TEST_CASE("fb_rocwmma_store_f64 rejects invalid arguments");

    fb_wmma_frag_f64_t frag = {{0.0}};
    double matrix[FB_WMMA_DIM * FB_WMMA_LDM] = {0.0};

    ASSERT_EQ_INT((int)fb_rocwmma_store_f64(NULL, FB_WMMA_LDM, &frag),
                  (int)FB_STATUS_INVALID_ARG, "fb_rocwmma_store_f64 null matrix");
    ASSERT_EQ_INT((int)fb_rocwmma_store_f64(matrix, FB_WMMA_LDM, NULL),
                  (int)FB_STATUS_INVALID_ARG, "fb_rocwmma_store_f64 null fragment");
    ASSERT_EQ_INT((int)fb_rocwmma_store_f64(matrix, FB_WMMA_DIM - 1, &frag),
                  (int)FB_STATUS_INVALID_ARG, "fb_rocwmma_store_f64 short leading dimension");
}

static void test_fb_rocwmma_store_f64_row_major_store(void) {
    TEST_CASE("fb_rocwmma_store_f64 stores fragment into row-major matrix");

    fb_wmma_frag_f64_t frag;
    double matrix[FB_WMMA_DIM * FB_WMMA_LDM];
    fb_status_t status;

    fill_fragment_pattern(&frag);
    for (int idx = 0; idx < FB_WMMA_DIM * FB_WMMA_LDM; ++idx) {
        matrix[idx] = -55.0;
    }

    status = fb_rocwmma_store_f64(matrix, FB_WMMA_LDM, &frag);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_rocwmma_store_f64 status");
    ASSERT_EQ_DBL(matrix[0 * FB_WMMA_LDM + 0], pattern_value(0, 0), 1e-12, "row0 col0");
    ASSERT_EQ_DBL(matrix[2 * FB_WMMA_LDM + 15], pattern_value(2, 15), 1e-12, "row2 col15");
    ASSERT_EQ_DBL(matrix[7 * FB_WMMA_LDM + 5], pattern_value(7, 5), 1e-12, "row7 col5");
    ASSERT_EQ_DBL(matrix[12 * FB_WMMA_LDM + 9], pattern_value(12, 9), 1e-12, "row12 col9");
    ASSERT_EQ_DBL(matrix[15 * FB_WMMA_LDM + 15], pattern_value(15, 15), 1e-12, "row15 col15");
    ASSERT_EQ_DBL(matrix[9 * FB_WMMA_LDM + 16], -55.0, 1e-12, "row9 padding untouched");
    ASSERT_EQ_DBL(matrix[15 * FB_WMMA_LDM + 17], -55.0, 1e-12, "last-row padding untouched");
}

int main(void) {
    TEST_SUITE("fb_rocwmma_store_f64 basic");
    reset_test_stats();

    test_fb_rocwmma_store_f64_invalid_args();
    test_fb_rocwmma_store_f64_row_major_store();

    print_test_summary("fb_rocwmma_store_f64 basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}