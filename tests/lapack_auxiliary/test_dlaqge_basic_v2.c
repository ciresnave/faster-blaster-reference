/* Additional deterministic tests for dlaqge_. */
#include "../test_common.h"

extern void dlaqge_(int *m, int *n, double *a, int *lda, double *r, double *c, double *rowcnd, double *colcnd,
                    double *amax, char *equed);

static void test_dlaqge_active_subset_nonunit_layout(void) {
    TEST_SUITE("dlaqge_ v2");
    TEST_CASE("Scales only the active subset in a non-unit stride layout");
    {
        int m = 2;
        int n = 2;
        int lda = 4;
        double a[12] = {
            1.0, 2.0, 101.0, 102.0,
            3.0, 4.0, 103.0, 104.0,
            201.0, 202.0, 203.0, 204.0,
        };
        double r[2] = {2.0, 3.0};
        double c[2] = {5.0, 7.0};
        double rowcnd = 0.05;
        double colcnd = 0.05;
        double amax = 4.0;
        char equed = '?';

        dlaqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('B', equed, "dlaqge_ scales the active subset");
        ASSERT_EQ_DBL(10.0, a[0], 1.0e-12, "dlaqge_ scales the first active entry");
        ASSERT_EQ_DBL(30.0, a[1], 1.0e-12, "dlaqge_ scales the second active row entry");
        ASSERT_EQ_DBL(42.0, a[4], 1.0e-12, "dlaqge_ scales the second active column entry");
        ASSERT_EQ_DBL(84.0, a[5], 1.0e-12, "dlaqge_ scales the final active entry");
        ASSERT_EQ_DBL(101.0, a[2], 0.0, "dlaqge_ leaves padded rows in the subset layout untouched");
        ASSERT_EQ_DBL(104.0, a[7], 0.0, "dlaqge_ leaves lower padded rows untouched");
        ASSERT_EQ_DBL(201.0, a[8], 0.0, "dlaqge_ leaves trailing subset columns untouched");
        ASSERT_EQ_DBL(204.0, a[11], 0.0, "dlaqge_ leaves the final padded subset entry untouched");
    }
}

static void test_dlaqge_detects_small_lda_nonunit_layout(void) {
    TEST_CASE("Detects a non-unit stride layout with lda smaller than m and leaves data unchanged");
    {
        int m = 2;
        int n = 2;
        int lda = 1;
        double a[4] = {1.0, 2.0, 3.0, 4.0};
        double r[2] = {2.0, 3.0};
        double c[2] = {5.0, 7.0};
        double rowcnd = 0.05;
        double colcnd = 0.05;
        double amax = 4.0;
        char equed = '?';

        dlaqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "dlaqge_ detects invalid lda before scaling");
        ASSERT_EQ_DBL(1.0, a[0], 0.0, "dlaqge_ leaves the first invalid-layout value untouched");
        ASSERT_EQ_DBL(4.0, a[3], 0.0, "dlaqge_ leaves the last invalid-layout value untouched");
    }
}

int main(void) {
    srand(42);
    test_dlaqge_active_subset_nonunit_layout();
    test_dlaqge_detects_small_lda_nonunit_layout();
    print_test_summary("dlaqge_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}