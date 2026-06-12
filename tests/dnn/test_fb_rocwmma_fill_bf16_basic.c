#include "fb_dnn.h"
#include "test_common.h"

#ifndef FB_WMMA_TILE
#define FB_WMMA_TILE 256
#endif

typedef struct { float data[FB_WMMA_TILE]; } fb_wmma_frag_bf16_t;

extern fb_status_t fb_rocwmma_fill_bf16(fb_wmma_frag_bf16_t *frag, float value);

static void assert_full_fragment_equals(const fb_wmma_frag_bf16_t *frag, float expected) {
    char message[64];

    for (int idx = 0; idx < FB_WMMA_TILE; ++idx) {
        snprintf(message, sizeof(message), "fragment[%d]", idx);
        ASSERT_EQ_FLT(frag->data[idx], expected, 1e-6f, message);
    }
}

static void test_fb_rocwmma_fill_bf16_invalid_args(void) {
    TEST_CASE("fb_rocwmma_fill_bf16 rejects null fragment");

    ASSERT_EQ_INT((int)fb_rocwmma_fill_bf16(NULL, 0.75f), (int)FB_STATUS_INVALID_ARG,
                  "fb_rocwmma_fill_bf16 null fragment");
}

static void test_fb_rocwmma_fill_bf16_fills_full_fragment(void) {
    TEST_CASE("fb_rocwmma_fill_bf16 fills every fragment slot");

    fb_wmma_frag_bf16_t frag;
    const float expected = -2.5f;
    fb_status_t status;

    for (int idx = 0; idx < FB_WMMA_TILE; ++idx) {
        frag.data[idx] = 4.0f;
    }

    status = fb_rocwmma_fill_bf16(&frag, expected);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_rocwmma_fill_bf16 status");
    assert_full_fragment_equals(&frag, expected);
}

int main(void) {
    TEST_SUITE("fb_rocwmma_fill_bf16 basic");
    reset_test_stats();

    test_fb_rocwmma_fill_bf16_invalid_args();
    test_fb_rocwmma_fill_bf16_fills_full_fragment();

    print_test_summary("fb_rocwmma_fill_bf16 basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}