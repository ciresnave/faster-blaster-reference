/* Additional deterministic tests for slaqgb_. */
#include "../test_common.h"

extern void slaqgb_(int *m, int *n, int *kl, int *ku, float *ab, int *ldab, float *r, float *c, float *rowcnd,
                    float *colcnd, float *amax, char *equed);

static void test_slaqgb_active_subset_nonunit_layout(void) {
    TEST_SUITE("slaqgb_ v2");
    TEST_CASE("Scales only the active subset in a non-unit stride layout");
    {
        int m = 3;
        int n = 2;
        int kl = 1;
        int ku = 1;
        int ldab = 5;
        float ab[15] = {
            900.0F, 1.0F, 4.0F, 901.0F, 902.0F,
            2.0F, 5.0F, 7.0F, 903.0F, 904.0F,
            200.0F, 201.0F, 202.0F, 203.0F, 204.0F,
        };
        float r[3] = {2.0F, 3.0F, 4.0F};
        float c[2] = {5.0F, 7.0F};
        float rowcnd = 0.05F;
        float colcnd = 0.05F;
        float amax = 7.0F;
        char equed = '?';

        slaqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('B', equed, "slaqgb_ scales the active band subset");
        ASSERT_EQ_FLT(10.0F, ab[1], 1.0e-5F, "slaqgb_ scales the first active band entry");
        ASSERT_EQ_FLT(60.0F, ab[2], 1.0e-5F, "slaqgb_ scales the lower entry in the first active column");
        ASSERT_EQ_FLT(28.0F, ab[5], 1.0e-5F, "slaqgb_ scales the upper entry in the second active column");
        ASSERT_EQ_FLT(105.0F, ab[6], 1.0e-5F, "slaqgb_ scales the diagonal entry in the subset column");
        ASSERT_EQ_FLT(196.0F, ab[7], 1.0e-5F, "slaqgb_ scales the final active band entry");
        ASSERT_EQ_FLT(900.0F, ab[0], 0.0F, "slaqgb_ leaves padded band rows untouched");
        ASSERT_EQ_FLT(904.0F, ab[9], 0.0F, "slaqgb_ leaves lower padded rows untouched");
        ASSERT_EQ_FLT(200.0F, ab[10], 0.0F, "slaqgb_ leaves trailing subset columns untouched");
        ASSERT_EQ_FLT(204.0F, ab[14], 0.0F, "slaqgb_ leaves the final padded subset entry untouched");
    }
}

static void test_slaqgb_detects_small_ldab_nonunit_layout(void) {
    TEST_CASE("Detects a non-unit stride layout with ldab smaller than kl + ku + 1 and leaves the band storage unchanged");
    {
        int m = 3;
        int n = 2;
        int kl = 1;
        int ku = 1;
        int ldab = 2;
        float ab[6] = {1.0F, 4.0F, 2.0F, 5.0F, 7.0F, 6.0F};
        float r[3] = {2.0F, 3.0F, 4.0F};
        float c[2] = {5.0F, 7.0F};
        float rowcnd = 0.05F;
        float colcnd = 0.05F;
        float amax = 7.0F;
        char equed = '?';

        slaqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "slaqgb_ detects invalid ldab before scaling");
        ASSERT_EQ_FLT(1.0F, ab[0], 0.0F, "slaqgb_ leaves the first invalid-layout band entry untouched");
        ASSERT_EQ_FLT(6.0F, ab[5], 0.0F, "slaqgb_ leaves the last invalid-layout band entry untouched");
    }
}

int main(void) {
    srand(42);
    test_slaqgb_active_subset_nonunit_layout();
    test_slaqgb_detects_small_ldab_nonunit_layout();
    print_test_summary("slaqgb_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}