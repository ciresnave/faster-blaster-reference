/* Additional deterministic tests for claqsb_. */
#include "../test_common.h"

extern void claqsb_(char *uplo, int *n, int *kd, float _Complex *ab, int *ldab, float *s, float *scond, float *amax,
                    char *equed);

static void test_claqsb_upper_subset_nonunit_layout(void) {
    TEST_SUITE("claqsb_ v2");
    TEST_CASE("Scales only the upper-band active subset in a non-unit stride layout");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int ldab = 4;
        float _Complex ab[12] = {
            (900.0F + (900.0F * _Complex_I)), (1.0F + (10.0F * _Complex_I)), (901.0F + (901.0F * _Complex_I)),
            (902.0F + (902.0F * _Complex_I)), (7.0F + (70.0F * _Complex_I)), (2.0F + (20.0F * _Complex_I)),
            (903.0F + (903.0F * _Complex_I)), (904.0F + (904.0F * _Complex_I)), (200.0F + (200.0F * _Complex_I)),
            (201.0F + (201.0F * _Complex_I)), (202.0F + (202.0F * _Complex_I)), (203.0F + (203.0F * _Complex_I)),
        };
        float s[2] = {2.0F, 3.0F};
        float scond = 0.05F;
        float amax = 70.0F;
        char equed = '?';

        claqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqsb_ scales the upper subset");
        ASSERT_EQ_FLT(4.0F, crealf(ab[1]), 1.0e-5F, "claqsb_ scales the first upper subset real entry");
        ASSERT_EQ_FLT(40.0F, cimagf(ab[1]), 1.0e-5F, "claqsb_ scales the first upper subset imaginary entry");
        ASSERT_EQ_FLT(42.0F, crealf(ab[4]), 1.0e-5F, "claqsb_ scales the upper off-diagonal subset real entry");
        ASSERT_EQ_FLT(420.0F, cimagf(ab[4]), 1.0e-4F, "claqsb_ scales the upper off-diagonal subset imaginary entry");
        ASSERT_EQ_FLT(18.0F, crealf(ab[5]), 1.0e-5F, "claqsb_ scales the upper diagonal subset real entry");
        ASSERT_EQ_FLT(180.0F, cimagf(ab[5]), 1.0e-4F, "claqsb_ scales the upper diagonal subset imaginary entry");
        ASSERT_EQ_FLT(900.0F, crealf(ab[0]), 0.0F, "claqsb_ leaves padded upper rows real parts untouched");
        ASSERT_EQ_FLT(900.0F, cimagf(ab[0]), 0.0F, "claqsb_ leaves padded upper rows imaginary parts untouched");
        ASSERT_EQ_FLT(200.0F, crealf(ab[8]), 0.0F, "claqsb_ leaves trailing upper subset columns real parts untouched");
        ASSERT_EQ_FLT(200.0F, cimagf(ab[8]), 0.0F, "claqsb_ leaves trailing upper subset columns imaginary parts untouched");
    }
}

static void test_claqsb_lower_subset_nonunit_layout(void) {
    TEST_CASE("Scales only the lower-band active subset in a non-unit stride layout");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        int ldab = 4;
        float _Complex ab[12] = {
            (1.0F + (10.0F * _Complex_I)), (7.0F + (70.0F * _Complex_I)), (901.0F + (901.0F * _Complex_I)),
            (902.0F + (902.0F * _Complex_I)), (2.0F + (20.0F * _Complex_I)), (903.0F + (903.0F * _Complex_I)),
            (904.0F + (904.0F * _Complex_I)), (905.0F + (905.0F * _Complex_I)), (200.0F + (200.0F * _Complex_I)),
            (201.0F + (201.0F * _Complex_I)), (202.0F + (202.0F * _Complex_I)), (203.0F + (203.0F * _Complex_I)),
        };
        float s[2] = {2.0F, 3.0F};
        float scond = 0.05F;
        float amax = 70.0F;
        char equed = '?';

        claqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqsb_ scales the lower subset");
        ASSERT_EQ_FLT(4.0F, crealf(ab[0]), 1.0e-5F, "claqsb_ scales the first lower subset real entry");
        ASSERT_EQ_FLT(40.0F, cimagf(ab[0]), 1.0e-5F, "claqsb_ scales the first lower subset imaginary entry");
        ASSERT_EQ_FLT(42.0F, crealf(ab[1]), 1.0e-5F, "claqsb_ scales the lower off-diagonal subset real entry");
        ASSERT_EQ_FLT(420.0F, cimagf(ab[1]), 1.0e-4F, "claqsb_ scales the lower off-diagonal subset imaginary entry");
        ASSERT_EQ_FLT(18.0F, crealf(ab[4]), 1.0e-5F, "claqsb_ scales the lower diagonal subset real entry");
        ASSERT_EQ_FLT(180.0F, cimagf(ab[4]), 1.0e-4F, "claqsb_ scales the lower diagonal subset imaginary entry");
        ASSERT_EQ_FLT(902.0F, crealf(ab[3]), 0.0F, "claqsb_ leaves padded lower rows real parts untouched");
        ASSERT_EQ_FLT(902.0F, cimagf(ab[3]), 0.0F, "claqsb_ leaves padded lower rows imaginary parts untouched");
        ASSERT_EQ_FLT(200.0F, crealf(ab[8]), 0.0F, "claqsb_ leaves trailing lower subset columns real parts untouched");
        ASSERT_EQ_FLT(200.0F, cimagf(ab[8]), 0.0F, "claqsb_ leaves trailing lower subset columns imaginary parts untouched");
    }
}

static void test_claqsb_detects_small_ldab_nonunit_layout(void) {
    TEST_CASE("Detects an invalid non-unit stride layout when ldab is smaller than kd plus one");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int ldab = 1;
        float _Complex ab[2] = {
            (1.0F + (10.0F * _Complex_I)),
            (7.0F + (70.0F * _Complex_I)),
        };
        float s[2] = {2.0F, 3.0F};
        float scond = 0.05F;
        float amax = 70.0F;
        char equed = '?';

        claqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "claqsb_ detects invalid ldab before scaling");
        ASSERT_EQ_FLT(1.0F, crealf(ab[0]), 0.0F, "claqsb_ leaves the first invalid-layout subset real entry untouched");
        ASSERT_EQ_FLT(10.0F, cimagf(ab[0]), 0.0F, "claqsb_ leaves the first invalid-layout subset imaginary entry untouched");
        ASSERT_EQ_FLT(7.0F, crealf(ab[1]), 0.0F, "claqsb_ leaves the final invalid-layout subset real entry untouched");
        ASSERT_EQ_FLT(70.0F, cimagf(ab[1]), 0.0F, "claqsb_ leaves the final invalid-layout subset imaginary entry untouched");
    }
}

int main(void) {
    srand(42);
    test_claqsb_upper_subset_nonunit_layout();
    test_claqsb_lower_subset_nonunit_layout();
    test_claqsb_detects_small_ldab_nonunit_layout();
    print_test_summary("claqsb_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}