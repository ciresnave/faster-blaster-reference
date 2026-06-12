/* Additional deterministic tests for dlaqsp_. */
#include "../test_common.h"

extern void dlaqsp_(char *uplo, int *n, double *ap, double *s, double *scond, double *amax, char *equed);

static void test_dlaqsp_upper_subset_nonunit_layout(void) {
    TEST_SUITE("dlaqsp_ v2");
    TEST_CASE("Scales the upper active subset in a non-unit packed layout");
    {
        char uplo = 'U';
        int n = 3;
        double ap[8] = {1.0, 7.0, 2.0, 11.0, 13.0, 3.0, 200.0, 201.0};
        double s[3] = {2.0, 3.0, 5.0};
        double scond = 0.05;
        double amax = 13.0;
        char equed = '?';

        dlaqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "dlaqsp_ scales the upper subset");
        ASSERT_EQ_DBL(4.0, ap[0], 1.0e-12, "dlaqsp_ scales the first packed upper subset entry");
        ASSERT_EQ_DBL(42.0, ap[1], 1.0e-12, "dlaqsp_ scales the upper subset off-diagonal entry");
        ASSERT_EQ_DBL(18.0, ap[2], 1.0e-12, "dlaqsp_ scales the upper subset diagonal entry");
        ASSERT_EQ_DBL(110.0, ap[3], 1.0e-12, "dlaqsp_ scales the upper subset second column entry");
        ASSERT_EQ_DBL(195.0, ap[4], 1.0e-12, "dlaqsp_ scales the upper subset mixed entry");
        ASSERT_EQ_DBL(75.0, ap[5], 1.0e-12, "dlaqsp_ scales the upper subset final diagonal entry");
        ASSERT_EQ_DBL(200.0, ap[6], 0.0, "dlaqsp_ leaves trailing upper subset buffer entries untouched");
        ASSERT_EQ_DBL(201.0, ap[7], 0.0, "dlaqsp_ leaves the final upper subset buffer entry untouched");
    }
}

static void test_dlaqsp_lower_subset_nonunit_layout(void) {
    TEST_CASE("Scales the lower active subset in a non-unit packed layout");
    {
        char uplo = 'L';
        int n = 3;
        double ap[8] = {1.0, 7.0, 11.0, 2.0, 13.0, 3.0, 200.0, 201.0};
        double s[3] = {2.0, 3.0, 5.0};
        double scond = 0.05;
        double amax = 13.0;
        char equed = '?';

        dlaqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "dlaqsp_ scales the lower subset");
        ASSERT_EQ_DBL(4.0, ap[0], 1.0e-12, "dlaqsp_ scales the first packed lower subset entry");
        ASSERT_EQ_DBL(42.0, ap[1], 1.0e-12, "dlaqsp_ scales the lower subset off-diagonal entry");
        ASSERT_EQ_DBL(110.0, ap[2], 1.0e-12, "dlaqsp_ scales the lower subset tall entry");
        ASSERT_EQ_DBL(18.0, ap[3], 1.0e-12, "dlaqsp_ scales the lower subset diagonal entry");
        ASSERT_EQ_DBL(195.0, ap[4], 1.0e-12, "dlaqsp_ scales the lower subset mixed entry");
        ASSERT_EQ_DBL(75.0, ap[5], 1.0e-12, "dlaqsp_ scales the lower subset final diagonal entry");
        ASSERT_EQ_DBL(200.0, ap[6], 0.0, "dlaqsp_ leaves trailing lower subset buffer entries untouched");
        ASSERT_EQ_DBL(201.0, ap[7], 0.0, "dlaqsp_ leaves the final lower subset buffer entry untouched");
    }
}

static void test_dlaqsp_detects_invalid_uplo_nonunit_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit packed layout and uses lower subset storage");
    {
        char uplo = 'X';
        int n = 3;
        double ap[8] = {1.0, 7.0, 2.0, 11.0, 13.0, 3.0, 200.0, 201.0};
        double s[3] = {2.0, 3.0, 5.0};
        double scond = 0.05;
        double amax = 13.0;
        char equed = '?';

        dlaqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "dlaqsp_ detects invalid uplo by using lower-storage handling");
        ASSERT_EQ_DBL(4.0, ap[0], 1.0e-12, "dlaqsp_ scales the lower fallback first entry");
        ASSERT_EQ_DBL(42.0, ap[1], 1.0e-12, "dlaqsp_ scales the lower fallback second entry");
        ASSERT_EQ_DBL(20.0, ap[2], 1.0e-12, "dlaqsp_ scales the invalid-uplo lower subset tall entry");
        ASSERT_EQ_DBL(99.0, ap[3], 1.0e-12, "dlaqsp_ scales the invalid-uplo lower subset diagonal entry");
        ASSERT_EQ_DBL(200.0, ap[6], 0.0, "dlaqsp_ leaves invalid-uplo trailing subset buffer entries untouched");
        ASSERT_EQ_DBL(201.0, ap[7], 0.0, "dlaqsp_ leaves the final invalid-uplo subset buffer entry untouched");
    }
}

int main(void) {
    srand(42);
    test_dlaqsp_upper_subset_nonunit_layout();
    test_dlaqsp_lower_subset_nonunit_layout();
    test_dlaqsp_detects_invalid_uplo_nonunit_layout();
    print_test_summary("dlaqsp_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}