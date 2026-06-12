#include "faster-blaster/precision_dispatch.h"
#include "test_common.h"

static void test_fb_mpfr_version_populates_nonnegative_components(void) {
    TEST_SUITE("fb_mpfr_version basic");
    TEST_CASE("fb_mpfr_version populates nonnegative components");

    {
        int major = -1;
        int minor = -1;
        int patch = -1;

        fb_mpfr_version(&major, &minor, &patch);

        ASSERT_TRUE(major >= 0, "major should be nonnegative");
        ASSERT_TRUE(minor >= 0, "minor should be nonnegative");
        ASSERT_TRUE(patch >= 0, "patch should be nonnegative");

        major = -1;
        patch = -1;
        fb_mpfr_version(&major, NULL, &patch);
        ASSERT_TRUE(major >= 0, "major should be populated when minor is null");
        ASSERT_TRUE(patch >= 0, "patch should be populated when minor is null");
    }
}

int main(void) {
    reset_test_stats();
    test_fb_mpfr_version_populates_nonnegative_components();
    print_test_summary("fb_mpfr_version");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}