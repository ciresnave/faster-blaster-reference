/* Additional deterministic tests for claqsy_. */
#include "../test_common.h"

extern void claqsy_(char *uplo, int *n, float _Complex *a, int *lda, float *s, float *scond, float *amax, char *equed);

static void test_claqsy_upper_subset_nonunit_layout(void) {
    TEST_SUITE("claqsy_ v2");
    TEST_CASE("Scales only the upper active subset in a non-unit stride layout");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 4;
        float _Complex a[12] = {
            (1.0F + (10.0F * _Complex_I)), (-9.0F + (90.0F * _Complex_I)), (-8.0F + (80.0F * _Complex_I)),
            (-7.0F + (70.0F * _Complex_I)), (7.0F + (70.0F * _Complex_I)), (2.0F + (20.0F * _Complex_I)),
            (-6.0F + (60.0F * _Complex_I)), (-5.0F + (50.0F * _Complex_I)), (200.0F + (200.0F * _Complex_I)),
            (201.0F + (201.0F * _Complex_I)), (202.0F + (202.0F * _Complex_I)), (203.0F + (203.0F * _Complex_I)),
        };
        float s[2] = {2.0F, 3.0F};
        float scond = 0.05F;
        float amax = 70.0F;
        char equed = '?';

        claqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqsy_ scales the upper subset");
        ASSERT_EQ_FLT(4.0F, crealf(a[0]), 1.0e-5F, "claqsy_ scales the first upper subset real entry");
        ASSERT_EQ_FLT(40.0F, cimagf(a[0]), 1.0e-5F, "claqsy_ scales the first upper subset imaginary entry");
        ASSERT_EQ_FLT(42.0F, crealf(a[4]), 1.0e-5F, "claqsy_ scales the upper off-diagonal subset real entry");
        ASSERT_EQ_FLT(420.0F, cimagf(a[4]), 1.0e-4F, "claqsy_ scales the upper off-diagonal subset imaginary entry");
        ASSERT_EQ_FLT(18.0F, crealf(a[5]), 1.0e-5F, "claqsy_ scales the upper diagonal subset real entry");
        ASSERT_EQ_FLT(180.0F, cimagf(a[5]), 1.0e-4F, "claqsy_ scales the upper diagonal subset imaginary entry");
        ASSERT_EQ_FLT(-9.0F, crealf(a[1]), 0.0F, "claqsy_ leaves lower upper-layout real entries untouched");
        ASSERT_EQ_FLT(90.0F, cimagf(a[1]), 0.0F, "claqsy_ leaves lower upper-layout imaginary entries untouched");
        ASSERT_EQ_FLT(200.0F, crealf(a[8]), 0.0F, "claqsy_ leaves trailing upper subset columns real parts untouched");
        ASSERT_EQ_FLT(200.0F, cimagf(a[8]), 0.0F, "claqsy_ leaves trailing upper subset columns imaginary parts untouched");
    }
}

static void test_claqsy_lower_subset_nonunit_layout(void) {
    TEST_CASE("Scales only the lower active subset in a non-unit stride layout");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 4;
        float _Complex a[12] = {
            (1.0F + (10.0F * _Complex_I)), (7.0F + (70.0F * _Complex_I)), (901.0F + (901.0F * _Complex_I)),
            (902.0F + (902.0F * _Complex_I)), (-3.0F + (30.0F * _Complex_I)), (2.0F + (20.0F * _Complex_I)),
            (903.0F + (903.0F * _Complex_I)), (904.0F + (904.0F * _Complex_I)), (200.0F + (200.0F * _Complex_I)),
            (201.0F + (201.0F * _Complex_I)), (202.0F + (202.0F * _Complex_I)), (203.0F + (203.0F * _Complex_I)),
        };
        float s[2] = {2.0F, 3.0F};
        float scond = 0.05F;
        float amax = 70.0F;
        char equed = '?';

        claqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqsy_ scales the lower subset");
        ASSERT_EQ_FLT(4.0F, crealf(a[0]), 1.0e-5F, "claqsy_ scales the first lower subset real entry");
        ASSERT_EQ_FLT(40.0F, cimagf(a[0]), 1.0e-5F, "claqsy_ scales the first lower subset imaginary entry");
        ASSERT_EQ_FLT(42.0F, crealf(a[1]), 1.0e-5F, "claqsy_ scales the lower off-diagonal subset real entry");
        ASSERT_EQ_FLT(420.0F, cimagf(a[1]), 1.0e-4F, "claqsy_ scales the lower off-diagonal subset imaginary entry");
        ASSERT_EQ_FLT(18.0F, crealf(a[5]), 1.0e-5F, "claqsy_ scales the lower diagonal subset real entry");
        ASSERT_EQ_FLT(180.0F, cimagf(a[5]), 1.0e-4F, "claqsy_ scales the lower diagonal subset imaginary entry");
        ASSERT_EQ_FLT(-3.0F, crealf(a[4]), 0.0F, "claqsy_ leaves upper lower-layout real entries untouched");
        ASSERT_EQ_FLT(30.0F, cimagf(a[4]), 0.0F, "claqsy_ leaves upper lower-layout imaginary entries untouched");
        ASSERT_EQ_FLT(200.0F, crealf(a[8]), 0.0F, "claqsy_ leaves trailing lower subset columns real parts untouched");
        ASSERT_EQ_FLT(200.0F, cimagf(a[8]), 0.0F, "claqsy_ leaves trailing lower subset columns imaginary parts untouched");
    }
}

static void test_claqsy_detects_invalid_uplo_nonunit_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit stride layout and preserves upper subset entries");
    {
        char uplo = 'X';
        int n = 2;
        int lda = 4;
        float _Complex a[12] = {
            (1.0F + (10.0F * _Complex_I)), (7.0F + (70.0F * _Complex_I)), (901.0F + (901.0F * _Complex_I)),
            (902.0F + (902.0F * _Complex_I)), (99.0F + (990.0F * _Complex_I)), (2.0F + (20.0F * _Complex_I)),
            (903.0F + (903.0F * _Complex_I)), (904.0F + (904.0F * _Complex_I)), (200.0F + (200.0F * _Complex_I)),
            (201.0F + (201.0F * _Complex_I)), (202.0F + (202.0F * _Complex_I)), (203.0F + (203.0F * _Complex_I)),
        };
        float s[2] = {2.0F, 3.0F};
        float scond = 0.05F;
        float amax = 70.0F;
        char equed = '?';

        claqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqsy_ detects invalid uplo by using lower-storage handling");
        ASSERT_EQ_FLT(4.0F, crealf(a[0]), 1.0e-5F, "claqsy_ scales the lower fallback diagonal real entry");
        ASSERT_EQ_FLT(40.0F, cimagf(a[0]), 1.0e-5F, "claqsy_ scales the lower fallback diagonal imaginary entry");
        ASSERT_EQ_FLT(42.0F, crealf(a[1]), 1.0e-5F, "claqsy_ scales the lower fallback off-diagonal real entry");
        ASSERT_EQ_FLT(420.0F, cimagf(a[1]), 1.0e-4F, "claqsy_ scales the lower fallback off-diagonal imaginary entry");
        ASSERT_EQ_FLT(18.0F, crealf(a[5]), 1.0e-5F, "claqsy_ scales the lower fallback trailing diagonal real entry");
        ASSERT_EQ_FLT(180.0F, cimagf(a[5]), 1.0e-4F, "claqsy_ scales the lower fallback trailing diagonal imaginary entry");
        ASSERT_EQ_FLT(99.0F, crealf(a[4]), 0.0F, "claqsy_ preserves invalid-uplo upper subset real entries");
        ASSERT_EQ_FLT(990.0F, cimagf(a[4]), 0.0F, "claqsy_ preserves invalid-uplo upper subset imaginary entries");
    }
}

int main(void) {
    srand(42);
    test_claqsy_upper_subset_nonunit_layout();
    test_claqsy_lower_subset_nonunit_layout();
    test_claqsy_detects_invalid_uplo_nonunit_layout();
    print_test_summary("claqsy_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}