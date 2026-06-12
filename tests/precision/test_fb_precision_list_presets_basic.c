#include "precision_test_helpers.h"

int main(void) {
    TEST_SUITE("fb_precision_list_presets_basic");

    TEST_CASE("fb_precision_list_presets NULL and zero max_count");
    ASSERT_EQ_INT(fb_precision_list_presets(NULL, 4), 0, "NULL preset buffer returns zero presets");
    fb_precision_preset_t presets[4] = {0};
    ASSERT_EQ_INT(fb_precision_list_presets(presets, 0), 0, "zero max_count returns zero presets");

    TEST_CASE("fb_precision_list_presets truncated buffer");
    memset(presets, 0, sizeof(presets));
    int count = fb_precision_list_presets(presets, 1);
    ASSERT_EQ_INT(count, 1, "single-slot buffer reports one preset");
    ASSERT_TRUE(presets[0].name != NULL, "single-slot preset name is populated");
    ASSERT_TRUE(strcmp(presets[0].name, "IEEE754") == 0, "single-slot preset is IEEE754");

    TEST_CASE("fb_precision_list_presets full buffer");
    memset(presets, 0, sizeof(presets));
    count = fb_precision_list_presets(presets, 4);
#if FB_USE_GMP_MPFR
    ASSERT_EQ_INT(count, 3, "full buffer reports all GMP/MPFR presets");
    ASSERT_TRUE(strcmp(presets[1].name, "EXTENDED") == 0, "second preset is EXTENDED");
    ASSERT_TRUE(strcmp(presets[2].name, "MAXIMUM") == 0, "third preset is MAXIMUM");
#else
    ASSERT_EQ_INT(count, 1, "full buffer reports only IEEE754 without GMP/MPFR");
#endif
    ASSERT_TRUE(strcmp(presets[0].name, "IEEE754") == 0, "first preset is IEEE754");

    print_test_summary("fb_precision_list_presets_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
