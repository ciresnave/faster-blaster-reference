/* Additional deterministic tests for slaqsp_. */
#include "../test_common.h"

extern void slaqsp_(char *uplo, int *n, float *ap, float *s, float *scond, float *amax, char *equed);

static void test_slaqsp_upper_subset_nonunit_layout(void) {
    TEST_SUITE("slaqsp_ v2");
    TEST_CASE("Scales the upper active subset in a non-unit packed layout");
    {
        char uplo = 'U';
        int n = 3;
        float ap[8] = {1.0F, 7.0F, 2.0F, 11.0F, 13.0F, 3.0F, 200.0F, 201.0F};
        float s[3] = {2.0F, 3.0F, 5.0F};
        float scond = 0.05F;
        float amax = 13.0F;
        char equed = '?';

        slaqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "slaqsp_ scales the upper subset");
        ASSERT_EQ_FLT(4.0F, ap[0], 1.0e-5F, "slaqsp_ scales the first packed upper subset entry");
        ASSERT_EQ_FLT(42.0F, ap[1], 1.0e-5F, "slaqsp_ scales the upper subset off-diagonal entry");
        ASSERT_EQ_FLT(18.0F, ap[2], 1.0e-5F, "slaqsp_ scales the upper subset diagonal entry");
        ASSERT_EQ_FLT(110.0F, ap[3], 1.0e-5F, "slaqsp_ scales the upper subset second column entry");
        ASSERT_EQ_FLT(195.0F, ap[4], 1.0e-5F, "slaqsp_ scales the upper subset mixed entry");
        ASSERT_EQ_FLT(75.0F, ap[5], 1.0e-5F, "slaqsp_ scales the upper subset final diagonal entry");
        ASSERT_EQ_FLT(200.0F, ap[6], 0.0F, "slaqsp_ leaves trailing upper subset buffer entries untouched");
        ASSERT_EQ_FLT(201.0F, ap[7], 0.0F, "slaqsp_ leaves the final upper subset buffer entry untouched");
    }
}

static void test_slaqsp_lower_subset_nonunit_layout(void) {
    TEST_CASE("Scales the lower active subset in a non-unit packed layout");
    {
        char uplo = 'L';
        int n = 3;
        float ap[8] = {1.0F, 7.0F, 11.0F, 2.0F, 13.0F, 3.0F, 200.0F, 201.0F};
        float s[3] = {2.0F, 3.0F, 5.0F};
        float scond = 0.05F;
        float amax = 13.0F;
        char equed = '?';

        slaqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "slaqsp_ scales the lower subset");
        ASSERT_EQ_FLT(4.0F, ap[0], 1.0e-5F, "slaqsp_ scales the first packed lower subset entry");
        ASSERT_EQ_FLT(42.0F, ap[1], 1.0e-5F, "slaqsp_ scales the lower subset off-diagonal entry");
        ASSERT_EQ_FLT(110.0F, ap[2], 1.0e-5F, "slaqsp_ scales the lower subset tall entry");
        ASSERT_EQ_FLT(18.0F, ap[3], 1.0e-5F, "slaqsp_ scales the lower subset diagonal entry");
        ASSERT_EQ_FLT(195.0F, ap[4], 1.0e-5F, "slaqsp_ scales the lower subset mixed entry");
        ASSERT_EQ_FLT(75.0F, ap[5], 1.0e-5F, "slaqsp_ scales the lower subset final diagonal entry");
        ASSERT_EQ_FLT(200.0F, ap[6], 0.0F, "slaqsp_ leaves trailing lower subset buffer entries untouched");
        ASSERT_EQ_FLT(201.0F, ap[7], 0.0F, "slaqsp_ leaves the final lower subset buffer entry untouched");
    }
}

static void test_slaqsp_detects_invalid_uplo_nonunit_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit packed layout and uses lower subset storage");
    {
        char uplo = 'X';
        int n = 3;
        float ap[8] = {1.0F, 7.0F, 2.0F, 11.0F, 13.0F, 3.0F, 200.0F, 201.0F};
        float s[3] = {2.0F, 3.0F, 5.0F};
        float scond = 0.05F;
        float amax = 13.0F;
        char equed = '?';

        slaqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "slaqsp_ detects invalid uplo by using lower-storage handling");
        ASSERT_EQ_FLT(4.0F, ap[0], 1.0e-5F, "slaqsp_ scales the lower fallback first entry");
        ASSERT_EQ_FLT(42.0F, ap[1], 1.0e-5F, "slaqsp_ scales the lower fallback second entry");
        ASSERT_EQ_FLT(20.0F, ap[2], 1.0e-5F, "slaqsp_ scales the invalid-uplo lower subset tall entry");
        ASSERT_EQ_FLT(99.0F, ap[3], 1.0e-5F, "slaqsp_ scales the invalid-uplo lower subset diagonal entry");
        ASSERT_EQ_FLT(200.0F, ap[6], 0.0F, "slaqsp_ leaves invalid-uplo trailing subset buffer entries untouched");
        ASSERT_EQ_FLT(201.0F, ap[7], 0.0F, "slaqsp_ leaves the final invalid-uplo subset buffer entry untouched");
    }
}

int main(void) {
    srand(42);
    test_slaqsp_upper_subset_nonunit_layout();
    test_slaqsp_lower_subset_nonunit_layout();
    test_slaqsp_detects_invalid_uplo_nonunit_layout();
    print_test_summary("slaqsp_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}