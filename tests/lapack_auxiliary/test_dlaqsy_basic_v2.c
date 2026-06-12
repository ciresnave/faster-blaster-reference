/* Additional deterministic tests for dlaqsy_. */
#include "../test_common.h"

extern void dlaqsy_(char *uplo, int *n, double *a, int *lda, double *s, double *scond, double *amax, char *equed);

static void test_dlaqsy_upper_subset_nonunit_layout(void) {
    TEST_SUITE("dlaqsy_ v2");
    TEST_CASE("Scales only the upper active subset in a non-unit stride layout");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 4;
        double a[12] = {
            1.0, -9.0, -8.0, -7.0,
            7.0, 2.0, -6.0, -5.0,
            200.0, 201.0, 202.0, 203.0,
        };
        double s[2] = {2.0, 3.0};
        double scond = 0.05;
        double amax = 7.0;
        char equed = '?';

        dlaqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "dlaqsy_ scales the upper subset");
        ASSERT_EQ_DBL(4.0, a[0], 1.0e-12, "dlaqsy_ scales the first upper subset entry");
        ASSERT_EQ_DBL(42.0, a[4], 1.0e-12, "dlaqsy_ scales the upper off-diagonal subset entry");
        ASSERT_EQ_DBL(18.0, a[5], 1.0e-12, "dlaqsy_ scales the upper diagonal subset entry");
        ASSERT_EQ_DBL(-9.0, a[1], 0.0, "dlaqsy_ leaves lower upper-layout entries untouched");
        ASSERT_EQ_DBL(-5.0, a[7], 0.0, "dlaqsy_ leaves padded upper rows untouched");
        ASSERT_EQ_DBL(200.0, a[8], 0.0, "dlaqsy_ leaves trailing upper subset columns untouched");
        ASSERT_EQ_DBL(203.0, a[11], 0.0, "dlaqsy_ leaves the final padded subset entry untouched");
    }
}

static void test_dlaqsy_lower_subset_nonunit_layout(void) {
    TEST_CASE("Scales only the lower active subset in a non-unit stride layout");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 4;
        double a[12] = {
            1.0, 7.0, 901.0, 902.0,
            -3.0, 2.0, 903.0, 904.0,
            200.0, 201.0, 202.0, 203.0,
        };
        double s[2] = {2.0, 3.0};
        double scond = 0.05;
        double amax = 7.0;
        char equed = '?';

        dlaqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "dlaqsy_ scales the lower subset");
        ASSERT_EQ_DBL(4.0, a[0], 1.0e-12, "dlaqsy_ scales the first lower subset entry");
        ASSERT_EQ_DBL(42.0, a[1], 1.0e-12, "dlaqsy_ scales the lower off-diagonal subset entry");
        ASSERT_EQ_DBL(18.0, a[5], 1.0e-12, "dlaqsy_ scales the lower diagonal subset entry");
        ASSERT_EQ_DBL(-3.0, a[4], 0.0, "dlaqsy_ leaves upper lower-layout entries untouched");
        ASSERT_EQ_DBL(904.0, a[7], 0.0, "dlaqsy_ leaves padded lower rows untouched");
        ASSERT_EQ_DBL(200.0, a[8], 0.0, "dlaqsy_ leaves trailing lower subset columns untouched");
        ASSERT_EQ_DBL(203.0, a[11], 0.0, "dlaqsy_ leaves the final lower padded subset entry untouched");
    }
}

static void test_dlaqsy_detects_invalid_uplo_nonunit_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit stride layout and preserves upper subset entries");
    {
        char uplo = 'X';
        int n = 2;
        int lda = 4;
        double a[12] = {
            1.0, 7.0, 901.0, 902.0,
            99.0, 2.0, 903.0, 904.0,
            200.0, 201.0, 202.0, 203.0,
        };
        double s[2] = {2.0, 3.0};
        double scond = 0.05;
        double amax = 7.0;
        char equed = '?';

        dlaqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "dlaqsy_ detects invalid uplo by using lower-storage handling");
        ASSERT_EQ_DBL(4.0, a[0], 1.0e-12, "dlaqsy_ scales the lower fallback diagonal entry");
        ASSERT_EQ_DBL(42.0, a[1], 1.0e-12, "dlaqsy_ scales the lower fallback off-diagonal entry");
        ASSERT_EQ_DBL(18.0, a[5], 1.0e-12, "dlaqsy_ scales the lower fallback trailing diagonal entry");
        ASSERT_EQ_DBL(99.0, a[4], 0.0, "dlaqsy_ preserves invalid-uplo upper subset entries");
        ASSERT_EQ_DBL(200.0, a[8], 0.0, "dlaqsy_ leaves invalid-uplo trailing subset columns untouched");
    }
}

int main(void) {
    srand(42);
    test_dlaqsy_upper_subset_nonunit_layout();
    test_dlaqsy_lower_subset_nonunit_layout();
    test_dlaqsy_detects_invalid_uplo_nonunit_layout();
    print_test_summary("dlaqsy_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}