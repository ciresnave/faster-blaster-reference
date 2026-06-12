#include "fb_geodl.h"
#include "test_common.h"

#include <stdio.h>

static void assert_float_array_close(const float *actual, const float *expected,
                                     int n, float tol, const char *name) {
    for (int i = 0; i < n; ++i) {
        char label[128];
        snprintf(label, sizeof(label), "%s[%d]", name, i);
        ASSERT_EQ_FLT(actual[i], expected[i], tol, label);
    }
}

static void test_fb_translate_positions_translates_each_atom(void) {
    TEST_CASE("fb_translate_positions applies the same translation to each coordinate triplet");

    const float positions[6] = {
        1.0f, -2.0f, 0.5f,
        -1.0f, 3.0f, 4.0f
    };
    const float translation[3] = {0.25f, -1.0f, 2.0f};
    const float expected[6] = {
        1.25f, -3.0f, 2.5f,
        -0.75f, 2.0f, 6.0f
    };
    float translated[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};

    fb_status_t status = fb_translate_positions(positions, 2, translation, translated);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_translate_positions status");
    assert_float_array_close(translated, expected, 6, 1e-6f, "fb_translate_positions output");
}

static void test_fb_translate_positions_invalid_args(void) {
    TEST_CASE("fb_translate_positions rejects invalid arguments");

    const float positions[3] = {0.0f, 0.0f, 0.0f};
    const float translation[3] = {1.0f, 2.0f, 3.0f};
    float translated[3] = {0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_translate_positions(NULL, 1, translation, translated),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_translate_positions rejects NULL positions");
    ASSERT_EQ_INT((int)fb_translate_positions(positions, 1, NULL, translated),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_translate_positions rejects NULL translation");
    ASSERT_EQ_INT((int)fb_translate_positions(positions, 1, translation, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_translate_positions rejects NULL output");
    ASSERT_EQ_INT((int)fb_translate_positions(positions, 0, translation, translated),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_translate_positions rejects non-positive atom count");
}

int main(void) {
    TEST_SUITE("fb_translate_positions basic");
    reset_test_stats();

    test_fb_translate_positions_translates_each_atom();
    test_fb_translate_positions_invalid_args();

    print_test_summary("fb_translate_positions basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}