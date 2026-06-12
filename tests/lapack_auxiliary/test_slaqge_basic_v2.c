/* Additional deterministic tests for slaqge_. */
#include "../test_common.h"

extern void slaqge_(int *m, int *n, float *a, int *lda, float *r, float *c, float *rowcnd, float *colcnd,
                    float *amax, char *equed);

static void test_slaqge_active_subset_nonunit_layout(void) {
    TEST_SUITE("slaqge_ v2");
    TEST_CASE("Scales only the active subset in a non-unit stride layout");
    {
        int m = 2;
        int n = 2;
        int lda = 4;
        float a[12] = {
            1.0f, 2.0f, 101.0f, 102.0f,
            3.0f, 4.0f, 103.0f, 104.0f,
            201.0f, 202.0f, 203.0f, 204.0f,
        };
        float r[2] = {2.0f, 3.0f};
        float c[2] = {5.0f, 7.0f};
        float rowcnd = 0.05f;
        float colcnd = 0.05f;
        float amax = 4.0f;
        char equed = '?';

        slaqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('B', equed, "slaqge_ scales the active subset");
        ASSERT_EQ_FLT(10.0f, a[0], 1.0e-5f, "slaqge_ scales the first active entry");
        ASSERT_EQ_FLT(30.0f, a[1], 1.0e-5f, "slaqge_ scales the second active row entry");
        ASSERT_EQ_FLT(42.0f, a[4], 1.0e-5f, "slaqge_ scales the second active column entry");
        ASSERT_EQ_FLT(84.0f, a[5], 1.0e-5f, "slaqge_ scales the final active entry");
        ASSERT_EQ_FLT(101.0f, a[2], 0.0f, "slaqge_ leaves padded rows in the subset layout untouched");
        ASSERT_EQ_FLT(104.0f, a[7], 0.0f, "slaqge_ leaves lower padded rows untouched");
        ASSERT_EQ_FLT(201.0f, a[8], 0.0f, "slaqge_ leaves trailing subset columns untouched");
        ASSERT_EQ_FLT(204.0f, a[11], 0.0f, "slaqge_ leaves the final padded subset entry untouched");
    }
}

static void test_slaqge_detects_small_lda_nonunit_layout(void) {
    TEST_CASE("Detects a non-unit stride layout with lda smaller than m and leaves data unchanged");
    {
        int m = 2;
        int n = 2;
        int lda = 1;
        float a[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        float r[2] = {2.0f, 3.0f};
        float c[2] = {5.0f, 7.0f};
        float rowcnd = 0.05f;
        float colcnd = 0.05f;
        float amax = 4.0f;
        char equed = '?';

        slaqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "slaqge_ detects invalid lda before scaling");
        ASSERT_EQ_FLT(1.0f, a[0], 0.0f, "slaqge_ leaves the first invalid-layout value untouched");
        ASSERT_EQ_FLT(4.0f, a[3], 0.0f, "slaqge_ leaves the last invalid-layout value untouched");
    }
}

int main(void) {
    srand(42);
    test_slaqge_active_subset_nonunit_layout();
    test_slaqge_detects_small_lda_nonunit_layout();
    print_test_summary("slaqge_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}