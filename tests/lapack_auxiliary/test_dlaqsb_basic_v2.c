/* Additional deterministic tests for dlaqsb_. */
#include "../test_common.h"

extern void dlaqsb_(char *uplo, int *n, int *kd, double *ab, int *ldab, double *s, double *scond, double *amax,
                    char *equed);

static void test_dlaqsb_upper_subset_nonunit_layout(void) {
    TEST_SUITE("dlaqsb_ v2");
    TEST_CASE("Scales only the upper-band active subset in a non-unit stride layout");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int ldab = 4;
        double ab[12] = {
            900.0, 1.0, 901.0, 902.0,
            7.0, 2.0, 903.0, 904.0,
            200.0, 201.0, 202.0, 203.0,
        };
        double s[2] = {2.0, 3.0};
        double scond = 0.05;
        double amax = 7.0;
        char equed = '?';

        dlaqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "dlaqsb_ scales the upper subset");
        ASSERT_EQ_DBL(4.0, ab[1], 1.0e-12, "dlaqsb_ scales the first upper subset entry");
        ASSERT_EQ_DBL(42.0, ab[4], 1.0e-12, "dlaqsb_ scales the upper off-diagonal subset entry");
        ASSERT_EQ_DBL(18.0, ab[5], 1.0e-12, "dlaqsb_ scales the upper diagonal subset entry");
        ASSERT_EQ_DBL(900.0, ab[0], 0.0, "dlaqsb_ leaves padded upper rows untouched");
        ASSERT_EQ_DBL(904.0, ab[7], 0.0, "dlaqsb_ leaves lower padded upper rows untouched");
        ASSERT_EQ_DBL(200.0, ab[8], 0.0, "dlaqsb_ leaves trailing upper subset columns untouched");
        ASSERT_EQ_DBL(203.0, ab[11], 0.0, "dlaqsb_ leaves the final padded subset entry untouched");
    }
}

static void test_dlaqsb_lower_subset_nonunit_layout(void) {
    TEST_CASE("Scales only the lower-band active subset in a non-unit stride layout");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        int ldab = 4;
        double ab[12] = {
            1.0, 7.0, 901.0, 902.0,
            2.0, 903.0, 904.0, 905.0,
            200.0, 201.0, 202.0, 203.0,
        };
        double s[2] = {2.0, 3.0};
        double scond = 0.05;
        double amax = 7.0;
        char equed = '?';

        dlaqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "dlaqsb_ scales the lower subset");
        ASSERT_EQ_DBL(4.0, ab[0], 1.0e-12, "dlaqsb_ scales the first lower subset entry");
        ASSERT_EQ_DBL(42.0, ab[1], 1.0e-12, "dlaqsb_ scales the lower off-diagonal subset entry");
        ASSERT_EQ_DBL(18.0, ab[4], 1.0e-12, "dlaqsb_ scales the lower diagonal subset entry");
        ASSERT_EQ_DBL(902.0, ab[3], 0.0, "dlaqsb_ leaves padded lower rows untouched");
        ASSERT_EQ_DBL(905.0, ab[7], 0.0, "dlaqsb_ leaves lower padded lower rows untouched");
        ASSERT_EQ_DBL(200.0, ab[8], 0.0, "dlaqsb_ leaves trailing lower subset columns untouched");
        ASSERT_EQ_DBL(203.0, ab[11], 0.0, "dlaqsb_ leaves the final lower padded subset entry untouched");
    }
}

static void test_dlaqsb_detects_small_ldab_nonunit_layout(void) {
    TEST_CASE("Detects an invalid non-unit stride layout when ldab is smaller than kd plus one");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int ldab = 1;
        double ab[2] = {1.0, 7.0};
        double s[2] = {2.0, 3.0};
        double scond = 0.05;
        double amax = 7.0;
        char equed = '?';

        dlaqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "dlaqsb_ detects invalid ldab before scaling");
        ASSERT_EQ_DBL(1.0, ab[0], 0.0, "dlaqsb_ leaves the first invalid-layout subset entry untouched");
        ASSERT_EQ_DBL(7.0, ab[1], 0.0, "dlaqsb_ leaves the final invalid-layout subset entry untouched");
    }
}

int main(void) {
    srand(42);
    test_dlaqsb_upper_subset_nonunit_layout();
    test_dlaqsb_lower_subset_nonunit_layout();
    test_dlaqsb_detects_small_ldab_nonunit_layout();
    print_test_summary("dlaqsb_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}