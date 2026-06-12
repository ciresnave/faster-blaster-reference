#include "fb_dnn.h"
#include "test_common.h"

#ifndef FB_WMMA_TILE
#define FB_WMMA_TILE 256
#endif

typedef struct { float data[FB_WMMA_TILE]; } fb_wmma_frag_f32_t;

extern fb_status_t fb_rocwmma_mma_sync_f32(fb_wmma_frag_f32_t *d,
                                           const fb_wmma_frag_f32_t *a,
                                           const fb_wmma_frag_f32_t *b,
                                           const fb_wmma_frag_f32_t *c);

static void fill_identity_fragment_f32(fb_wmma_frag_f32_t *frag) {
    for (int row = 0; row < 16; ++row) {
        for (int col = 0; col < 16; ++col) {
            frag->data[row * 16 + col] = (row == col) ? 1.0F : 0.0F;
        }
    }
}

static void fill_payload_fragment_f32(fb_wmma_frag_f32_t *frag) {
    for (int row = 0; row < 16; ++row) {
        for (int col = 0; col < 16; ++col) {
            frag->data[row * 16 + col] = (float)(row * 100 + col);
        }
    }
}

static void fill_constant_fragment_f32(fb_wmma_frag_f32_t *frag, float value) {
    for (int index = 0; index < FB_WMMA_TILE; ++index) {
        frag->data[index] = value;
    }
}

static void test_fb_rocwmma_mma_sync_f32_computes_d_equals_ab_plus_c(void) {
    TEST_CASE("fb_rocwmma_mma_sync_f32 computes D = A * B + C at representative positions");

    fb_wmma_frag_f32_t frag_d = {{0.0F}};
    fb_wmma_frag_f32_t frag_a = {{0.0F}};
    fb_wmma_frag_f32_t frag_b = {{0.0F}};
    fb_wmma_frag_f32_t frag_c = {{0.0F}};

    fill_identity_fragment_f32(&frag_a);
    fill_payload_fragment_f32(&frag_b);
    fill_constant_fragment_f32(&frag_c, 2.0F);

    fb_status_t status = fb_rocwmma_mma_sync_f32(&frag_d, &frag_a, &frag_b, &frag_c);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_rocwmma_mma_sync_f32 status");
    ASSERT_EQ_FLT(frag_d.data[0], 2.0F, 1e-6F, "mma_sync_f32 elem(0,0)");
    ASSERT_EQ_FLT(frag_d.data[2 * 16 + 14], 216.0F, 1e-6F, "mma_sync_f32 elem(2,14)");
    ASSERT_EQ_FLT(frag_d.data[15 * 16 + 15], 1517.0F, 1e-6F, "mma_sync_f32 elem(15,15)");
}

static void test_fb_rocwmma_mma_sync_f32_invalid_args(void) {
    TEST_CASE("fb_rocwmma_mma_sync_f32 rejects invalid arguments");

    fb_wmma_frag_f32_t frag = {{0.0F}};

    ASSERT_EQ_INT((int)fb_rocwmma_mma_sync_f32(NULL, &frag, &frag, &frag),
                  (int)FB_STATUS_INVALID_ARG,
                  "mma_sync_f32 rejects null destination");
    ASSERT_EQ_INT((int)fb_rocwmma_mma_sync_f32(&frag, NULL, &frag, &frag),
                  (int)FB_STATUS_INVALID_ARG,
                  "mma_sync_f32 rejects null A");
    ASSERT_EQ_INT((int)fb_rocwmma_mma_sync_f32(&frag, &frag, &frag, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "mma_sync_f32 rejects null C");
}

int main(void) {
    TEST_SUITE("fb_rocwmma_mma_sync_f32 basic");
    reset_test_stats();

    test_fb_rocwmma_mma_sync_f32_computes_d_equals_ab_plus_c();
    test_fb_rocwmma_mma_sync_f32_invalid_args();

    print_test_summary("fb_rocwmma_mma_sync_f32 basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}