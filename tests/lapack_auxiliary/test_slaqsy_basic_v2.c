/* Additional deterministic tests for slaqsy_. */
#include "../test_common.h"

extern void slaqsy_(char *uplo, int *n, float *a, int *lda, float *s, float *scond, float *amax, char *equed);

static void test_slaqsy_upper_subset_nonunit_layout(void) {
    TEST_SUITE("slaqsy_ v2");
    TEST_CASE("Scales only the upper active subset in a non-unit stride layout");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 4;
        float a[12] = {
            1.0F, -9.0F, -8.0F, -7.0F,
            7.0F, 2.0F, -6.0F, -5.0F,
            200.0F, 201.0F, 202.0F, 203.0F,
        };
        float s[2] = {2.0F, 3.0F};
        float scond = 0.05F;
        float amax = 7.0F;
        char equed = '?';

        slaqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "slaqsy_ scales the upper subset");
        ASSERT_EQ_FLT(4.0F, a[0], 1.0e-5F, "slaqsy_ scales the first upper subset entry");
        ASSERT_EQ_FLT(42.0F, a[4], 1.0e-5F, "slaqsy_ scales the upper off-diagonal subset entry");
        ASSERT_EQ_FLT(18.0F, a[5], 1.0e-5F, "slaqsy_ scales the upper diagonal subset entry");
        ASSERT_EQ_FLT(-9.0F, a[1], 0.0F, "slaqsy_ leaves lower upper-layout entries untouched");
        ASSERT_EQ_FLT(-5.0F, a[7], 0.0F, "slaqsy_ leaves padded upper rows untouched");
        ASSERT_EQ_FLT(200.0F, a[8], 0.0F, "slaqsy_ leaves trailing upper subset columns untouched");
        ASSERT_EQ_FLT(203.0F, a[11], 0.0F, "slaqsy_ leaves the final padded subset entry untouched");
    }
}

static void test_slaqsy_lower_subset_nonunit_layout(void) {
    TEST_CASE("Scales only the lower active subset in a non-unit stride layout");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 4;
        float a[12] = {
            1.0F, 7.0F, 901.0F, 902.0F,
            -3.0F, 2.0F, 903.0F, 904.0F,
            200.0F, 201.0F, 202.0F, 203.0F,
        };
        float s[2] = {2.0F, 3.0F};
        float scond = 0.05F;
        float amax = 7.0F;
        char equed = '?';

        slaqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "slaqsy_ scales the lower subset");
        ASSERT_EQ_FLT(4.0F, a[0], 1.0e-5F, "slaqsy_ scales the first lower subset entry");
        ASSERT_EQ_FLT(42.0F, a[1], 1.0e-5F, "slaqsy_ scales the lower off-diagonal subset entry");
        ASSERT_EQ_FLT(18.0F, a[5], 1.0e-5F, "slaqsy_ scales the lower diagonal subset entry");
        ASSERT_EQ_FLT(-3.0F, a[4], 0.0F, "slaqsy_ leaves upper lower-layout entries untouched");
        ASSERT_EQ_FLT(904.0F, a[7], 0.0F, "slaqsy_ leaves padded lower rows untouched");
        ASSERT_EQ_FLT(200.0F, a[8], 0.0F, "slaqsy_ leaves trailing lower subset columns untouched");
        ASSERT_EQ_FLT(203.0F, a[11], 0.0F, "slaqsy_ leaves the final lower padded subset entry untouched");
    }
}

static void test_slaqsy_detects_invalid_uplo_nonunit_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit stride layout and preserves upper subset entries");
    {
        char uplo = 'X';
        int n = 2;
        int lda = 4;
        float a[12] = {
            1.0F, 7.0F, 901.0F, 902.0F,
            99.0F, 2.0F, 903.0F, 904.0F,
            200.0F, 201.0F, 202.0F, 203.0F,
        };
        float s[2] = {2.0F, 3.0F};
        float scond = 0.05F;
        float amax = 7.0F;
        char equed = '?';

        slaqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "slaqsy_ detects invalid uplo by using lower-storage handling");
        ASSERT_EQ_FLT(4.0F, a[0], 1.0e-5F, "slaqsy_ scales the lower fallback diagonal entry");
        ASSERT_EQ_FLT(42.0F, a[1], 1.0e-5F, "slaqsy_ scales the lower fallback off-diagonal entry");
        ASSERT_EQ_FLT(18.0F, a[5], 1.0e-5F, "slaqsy_ scales the lower fallback trailing diagonal entry");
        ASSERT_EQ_FLT(99.0F, a[4], 0.0F, "slaqsy_ preserves invalid-uplo upper subset entries");
        ASSERT_EQ_FLT(200.0F, a[8], 0.0F, "slaqsy_ leaves invalid-uplo trailing subset columns untouched");
    }
}

int main(void) {
    srand(42);
    test_slaqsy_upper_subset_nonunit_layout();
    test_slaqsy_lower_subset_nonunit_layout();
    test_slaqsy_detects_invalid_uplo_nonunit_layout();
    print_test_summary("slaqsy_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}