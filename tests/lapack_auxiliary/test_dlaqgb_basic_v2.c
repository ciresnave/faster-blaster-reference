/* Additional deterministic tests for dlaqgb_. */
#include "../test_common.h"

extern void dlaqgb_(int *m, int *n, int *kl, int *ku, double *ab, int *ldab, double *r, double *c, double *rowcnd,
                    double *colcnd, double *amax, char *equed);

static void test_dlaqgb_active_subset_nonunit_layout(void) {
    TEST_SUITE("dlaqgb_ v2");
    TEST_CASE("Scales only the active subset in a non-unit stride layout");
    {
        int m = 3;
        int n = 2;
        int kl = 1;
        int ku = 1;
        int ldab = 5;
        double ab[15] = {
            900.0, 1.0, 4.0, 901.0, 902.0,
            2.0, 5.0, 7.0, 903.0, 904.0,
            200.0, 201.0, 202.0, 203.0, 204.0,
        };
        double r[3] = {2.0, 3.0, 4.0};
        double c[2] = {5.0, 7.0};
        double rowcnd = 0.05;
        double colcnd = 0.05;
        double amax = 7.0;
        char equed = '?';

        dlaqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('B', equed, "dlaqgb_ scales the active band subset");
        ASSERT_EQ_DBL(10.0, ab[1], 1.0e-12, "dlaqgb_ scales the first active band entry");
        ASSERT_EQ_DBL(60.0, ab[2], 1.0e-12, "dlaqgb_ scales the lower entry in the first active column");
        ASSERT_EQ_DBL(28.0, ab[5], 1.0e-12, "dlaqgb_ scales the upper entry in the second active column");
        ASSERT_EQ_DBL(105.0, ab[6], 1.0e-12, "dlaqgb_ scales the diagonal entry in the subset column");
        ASSERT_EQ_DBL(196.0, ab[7], 1.0e-12, "dlaqgb_ scales the final active band entry");
        ASSERT_EQ_DBL(900.0, ab[0], 0.0, "dlaqgb_ leaves padded band rows untouched");
        ASSERT_EQ_DBL(904.0, ab[9], 0.0, "dlaqgb_ leaves lower padded rows untouched");
        ASSERT_EQ_DBL(200.0, ab[10], 0.0, "dlaqgb_ leaves trailing subset columns untouched");
        ASSERT_EQ_DBL(204.0, ab[14], 0.0, "dlaqgb_ leaves the final padded subset entry untouched");
    }
}

static void test_dlaqgb_detects_small_ldab_nonunit_layout(void) {
    TEST_CASE("Detects a non-unit stride layout with ldab smaller than kl + ku + 1 and leaves the band storage unchanged");
    {
        int m = 3;
        int n = 2;
        int kl = 1;
        int ku = 1;
        int ldab = 2;
        double ab[6] = {1.0, 4.0, 2.0, 5.0, 7.0, 6.0};
        double r[3] = {2.0, 3.0, 4.0};
        double c[2] = {5.0, 7.0};
        double rowcnd = 0.05;
        double colcnd = 0.05;
        double amax = 7.0;
        char equed = '?';

        dlaqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "dlaqgb_ detects invalid ldab before scaling");
        ASSERT_EQ_DBL(1.0, ab[0], 0.0, "dlaqgb_ leaves the first invalid-layout band entry untouched");
        ASSERT_EQ_DBL(6.0, ab[5], 0.0, "dlaqgb_ leaves the last invalid-layout band entry untouched");
    }
}

int main(void) {
    srand(42);
    test_dlaqgb_active_subset_nonunit_layout();
    test_dlaqgb_detects_small_ldab_nonunit_layout();
    print_test_summary("dlaqgb_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}