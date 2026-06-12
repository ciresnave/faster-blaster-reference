/* Additional deterministic tests for slaqsb_. */
#include "../test_common.h"

extern void slaqsb_(char *uplo, int *n, int *kd, float *ab, int *ldab, float *s, float *scond, float *amax,
                    char *equed);

static void test_slaqsb_upper_subset_nonunit_layout(void) {
    TEST_SUITE("slaqsb_ v2");
    TEST_CASE("Scales only the upper-band active subset in a non-unit stride layout");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int ldab = 4;
        float ab[12] = {
            900.0F, 1.0F, 901.0F, 902.0F,
            7.0F, 2.0F, 903.0F, 904.0F,
            200.0F, 201.0F, 202.0F, 203.0F,
        };
        float s[2] = {2.0F, 3.0F};
        float scond = 0.05F;
        float amax = 7.0F;
        char equed = '?';

        slaqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "slaqsb_ scales the upper subset");
        ASSERT_EQ_FLT(4.0F, ab[1], 1.0e-5F, "slaqsb_ scales the first upper subset entry");
        ASSERT_EQ_FLT(42.0F, ab[4], 1.0e-5F, "slaqsb_ scales the upper off-diagonal subset entry");
        ASSERT_EQ_FLT(18.0F, ab[5], 1.0e-5F, "slaqsb_ scales the upper diagonal subset entry");
        ASSERT_EQ_FLT(900.0F, ab[0], 0.0F, "slaqsb_ leaves padded upper rows untouched");
        ASSERT_EQ_FLT(904.0F, ab[7], 0.0F, "slaqsb_ leaves lower padded upper rows untouched");
        ASSERT_EQ_FLT(200.0F, ab[8], 0.0F, "slaqsb_ leaves trailing upper subset columns untouched");
        ASSERT_EQ_FLT(203.0F, ab[11], 0.0F, "slaqsb_ leaves the final padded subset entry untouched");
    }
}

static void test_slaqsb_lower_subset_nonunit_layout(void) {
    TEST_CASE("Scales only the lower-band active subset in a non-unit stride layout");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        int ldab = 4;
        float ab[12] = {
            1.0F, 7.0F, 901.0F, 902.0F,
            2.0F, 903.0F, 904.0F, 905.0F,
            200.0F, 201.0F, 202.0F, 203.0F,
        };
        float s[2] = {2.0F, 3.0F};
        float scond = 0.05F;
        float amax = 7.0F;
        char equed = '?';

        slaqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "slaqsb_ scales the lower subset");
        ASSERT_EQ_FLT(4.0F, ab[0], 1.0e-5F, "slaqsb_ scales the first lower subset entry");
        ASSERT_EQ_FLT(42.0F, ab[1], 1.0e-5F, "slaqsb_ scales the lower off-diagonal subset entry");
        ASSERT_EQ_FLT(18.0F, ab[4], 1.0e-5F, "slaqsb_ scales the lower diagonal subset entry");
        ASSERT_EQ_FLT(902.0F, ab[3], 0.0F, "slaqsb_ leaves padded lower rows untouched");
        ASSERT_EQ_FLT(905.0F, ab[7], 0.0F, "slaqsb_ leaves lower padded lower rows untouched");
        ASSERT_EQ_FLT(200.0F, ab[8], 0.0F, "slaqsb_ leaves trailing lower subset columns untouched");
        ASSERT_EQ_FLT(203.0F, ab[11], 0.0F, "slaqsb_ leaves the final lower padded subset entry untouched");
    }
}

static void test_slaqsb_detects_small_ldab_nonunit_layout(void) {
    TEST_CASE("Detects an invalid non-unit stride layout when ldab is smaller than kd plus one");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int ldab = 1;
        float ab[2] = {1.0F, 7.0F};
        float s[2] = {2.0F, 3.0F};
        float scond = 0.05F;
        float amax = 7.0F;
        char equed = '?';

        slaqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "slaqsb_ detects invalid ldab before scaling");
        ASSERT_EQ_FLT(1.0F, ab[0], 0.0F, "slaqsb_ leaves the first invalid-layout subset entry untouched");
        ASSERT_EQ_FLT(7.0F, ab[1], 0.0F, "slaqsb_ leaves the final invalid-layout subset entry untouched");
    }
}

int main(void) {
    srand(42);
    test_slaqsb_upper_subset_nonunit_layout();
    test_slaqsb_lower_subset_nonunit_layout();
    test_slaqsb_detects_small_ldab_nonunit_layout();
    print_test_summary("slaqsb_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}