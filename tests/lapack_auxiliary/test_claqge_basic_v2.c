/* Additional deterministic tests for claqge_. */
#include "../test_common.h"

extern void claqge_(int *m, int *n, float _Complex *a, int *lda, float *r, float *c, float *rowcnd, float *colcnd,
                    float *amax, char *equed);

static void test_claqge_active_subset_nonunit_layout(void) {
    TEST_SUITE("claqge_ v2");
    TEST_CASE("Scales only the active subset in a non-unit stride layout");
    {
        int m = 2;
        int n = 2;
        int lda = 4;
        float _Complex a[12] = {
            (1.0f + (1.0f * _Complex_I)), (2.0f + (2.0f * _Complex_I)), (101.0f + (101.0f * _Complex_I)),
            (102.0f + (102.0f * _Complex_I)), (3.0f + (3.0f * _Complex_I)), (4.0f + (4.0f * _Complex_I)),
            (103.0f + (103.0f * _Complex_I)), (104.0f + (104.0f * _Complex_I)), (201.0f + (201.0f * _Complex_I)),
            (202.0f + (202.0f * _Complex_I)), (203.0f + (203.0f * _Complex_I)), (204.0f + (204.0f * _Complex_I)),
        };
        float r[2] = {2.0f, 3.0f};
        float c[2] = {5.0f, 7.0f};
        float rowcnd = 0.05f;
        float colcnd = 0.05f;
        float amax = 4.0f;
        char equed = '?';

        claqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('B', equed, "claqge_ scales the active subset");
        ASSERT_EQ_FLT(10.0f, crealf(a[0]), 1.0e-5f, "claqge_ scales the first active real entry");
        ASSERT_EQ_FLT(10.0f, cimagf(a[0]), 1.0e-5f, "claqge_ scales the first active imaginary entry");
        ASSERT_EQ_FLT(30.0f, crealf(a[1]), 1.0e-5f, "claqge_ scales the second active row real entry");
        ASSERT_EQ_FLT(30.0f, cimagf(a[1]), 1.0e-5f, "claqge_ scales the second active row imaginary entry");
        ASSERT_EQ_FLT(42.0f, crealf(a[4]), 1.0e-5f, "claqge_ scales the second active column real entry");
        ASSERT_EQ_FLT(42.0f, cimagf(a[4]), 1.0e-5f, "claqge_ scales the second active column imaginary entry");
        ASSERT_EQ_FLT(84.0f, crealf(a[5]), 1.0e-5f, "claqge_ scales the final active real entry");
        ASSERT_EQ_FLT(84.0f, cimagf(a[5]), 1.0e-5f, "claqge_ scales the final active imaginary entry");
        ASSERT_EQ_FLT(101.0f, crealf(a[2]), 0.0f, "claqge_ leaves padded subset rows real parts untouched");
        ASSERT_EQ_FLT(101.0f, cimagf(a[2]), 0.0f, "claqge_ leaves padded subset rows imaginary parts untouched");
        ASSERT_EQ_FLT(201.0f, crealf(a[8]), 0.0f, "claqge_ leaves trailing subset columns real parts untouched");
        ASSERT_EQ_FLT(201.0f, cimagf(a[8]), 0.0f, "claqge_ leaves trailing subset columns imaginary parts untouched");
    }
}

static void test_claqge_detects_small_lda_nonunit_layout(void) {
    TEST_CASE("Detects a non-unit stride layout with lda smaller than m and leaves data unchanged");
    {
        int m = 2;
        int n = 2;
        int lda = 1;
        float _Complex a[4] = {
            (1.0f + (1.0f * _Complex_I)),
            (2.0f + (2.0f * _Complex_I)),
            (3.0f + (3.0f * _Complex_I)),
            (4.0f + (4.0f * _Complex_I)),
        };
        float r[2] = {2.0f, 3.0f};
        float c[2] = {5.0f, 7.0f};
        float rowcnd = 0.05f;
        float colcnd = 0.05f;
        float amax = 4.0f;
        char equed = '?';

        claqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "claqge_ detects invalid lda before scaling");
        ASSERT_EQ_FLT(1.0f, crealf(a[0]), 0.0f, "claqge_ leaves the first invalid-layout real part untouched");
        ASSERT_EQ_FLT(1.0f, cimagf(a[0]), 0.0f, "claqge_ leaves the first invalid-layout imaginary part untouched");
        ASSERT_EQ_FLT(4.0f, crealf(a[3]), 0.0f, "claqge_ leaves the last invalid-layout real part untouched");
        ASSERT_EQ_FLT(4.0f, cimagf(a[3]), 0.0f, "claqge_ leaves the last invalid-layout imaginary part untouched");
    }
}

int main(void) {
    srand(42);
    test_claqge_active_subset_nonunit_layout();
    test_claqge_detects_small_lda_nonunit_layout();
    print_test_summary("claqge_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}