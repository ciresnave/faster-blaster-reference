#include "fb_dnn.h"
#include "test_common.h"

#ifndef FB_WMMA_TILE
#define FB_WMMA_TILE 256
#endif

typedef struct { double data[FB_WMMA_TILE]; } fb_wmma_frag_f64_t;

extern fb_status_t fb_rocwmma_fill_f64(fb_wmma_frag_f64_t *frag, double value);

static void assert_full_fragment_equals(const fb_wmma_frag_f64_t *frag, double expected) {
    char message[64];

    for (int idx = 0; idx < FB_WMMA_TILE; ++idx) {
        snprintf(message, sizeof(message), "fragment[%d]", idx);
        ASSERT_EQ_DBL(frag->data[idx], expected, 1e-12, message);
    }
}

static void test_fb_rocwmma_fill_f64_invalid_args(void) {
    TEST_CASE("fb_rocwmma_fill_f64 rejects null fragment");

    ASSERT_EQ_INT((int)fb_rocwmma_fill_f64(NULL, 2.0), (int)FB_STATUS_INVALID_ARG,
                  "fb_rocwmma_fill_f64 null fragment");
}

static void test_fb_rocwmma_fill_f64_fills_full_fragment(void) {
    TEST_CASE("fb_rocwmma_fill_f64 fills every fragment slot");

    fb_wmma_frag_f64_t frag;
    const double expected = -7.125;
    fb_status_t status;

    for (int idx = 0; idx < FB_WMMA_TILE; ++idx) {
        frag.data[idx] = 11.0;
    }

    status = fb_rocwmma_fill_f64(&frag, expected);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_rocwmma_fill_f64 status");
    assert_full_fragment_equals(&frag, expected);
}

int main(void) {
    TEST_SUITE("fb_rocwmma_fill_f64 basic");
    reset_test_stats();

    test_fb_rocwmma_fill_f64_invalid_args();
    test_fb_rocwmma_fill_f64_fills_full_fragment();

    print_test_summary("fb_rocwmma_fill_f64 basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}