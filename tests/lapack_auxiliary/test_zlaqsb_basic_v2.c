/* Additional deterministic tests for zlaqsb_. */
#include "../test_common.h"

extern void zlaqsb_(char *uplo, int *n, int *kd, double _Complex *ab, int *ldab, double *s, double *scond,
                    double *amax, char *equed);

static void test_zlaqsb_upper_subset_nonunit_layout(void) {
    TEST_SUITE("zlaqsb_ v2");
    TEST_CASE("Scales only the upper-band active subset in a non-unit stride layout");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int ldab = 4;
        double _Complex ab[12] = {
            (900.0 + (900.0 * _Complex_I)), (1.0 + (10.0 * _Complex_I)), (901.0 + (901.0 * _Complex_I)),
            (902.0 + (902.0 * _Complex_I)), (7.0 + (70.0 * _Complex_I)), (2.0 + (20.0 * _Complex_I)),
            (903.0 + (903.0 * _Complex_I)), (904.0 + (904.0 * _Complex_I)), (200.0 + (200.0 * _Complex_I)),
            (201.0 + (201.0 * _Complex_I)), (202.0 + (202.0 * _Complex_I)), (203.0 + (203.0 * _Complex_I)),
        };
        double s[2] = {2.0, 3.0};
        double scond = 0.05;
        double amax = 70.0;
        char equed = '?';

        zlaqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqsb_ scales the upper subset");
        ASSERT_EQ_DBL(4.0, creal(ab[1]), 1.0e-12, "zlaqsb_ scales the first upper subset real entry");
        ASSERT_EQ_DBL(40.0, cimag(ab[1]), 1.0e-12, "zlaqsb_ scales the first upper subset imaginary entry");
        ASSERT_EQ_DBL(42.0, creal(ab[4]), 1.0e-12, "zlaqsb_ scales the upper off-diagonal subset real entry");
        ASSERT_EQ_DBL(420.0, cimag(ab[4]), 1.0e-12, "zlaqsb_ scales the upper off-diagonal subset imaginary entry");
        ASSERT_EQ_DBL(18.0, creal(ab[5]), 1.0e-12, "zlaqsb_ scales the upper diagonal subset real entry");
        ASSERT_EQ_DBL(180.0, cimag(ab[5]), 1.0e-12, "zlaqsb_ scales the upper diagonal subset imaginary entry");
        ASSERT_EQ_DBL(900.0, creal(ab[0]), 0.0, "zlaqsb_ leaves padded upper rows real parts untouched");
        ASSERT_EQ_DBL(900.0, cimag(ab[0]), 0.0, "zlaqsb_ leaves padded upper rows imaginary parts untouched");
        ASSERT_EQ_DBL(200.0, creal(ab[8]), 0.0, "zlaqsb_ leaves trailing upper subset columns real parts untouched");
        ASSERT_EQ_DBL(200.0, cimag(ab[8]), 0.0, "zlaqsb_ leaves trailing upper subset columns imaginary parts untouched");
    }
}

static void test_zlaqsb_lower_subset_nonunit_layout(void) {
    TEST_CASE("Scales only the lower-band active subset in a non-unit stride layout");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        int ldab = 4;
        double _Complex ab[12] = {
            (1.0 + (10.0 * _Complex_I)), (7.0 + (70.0 * _Complex_I)), (901.0 + (901.0 * _Complex_I)),
            (902.0 + (902.0 * _Complex_I)), (2.0 + (20.0 * _Complex_I)), (903.0 + (903.0 * _Complex_I)),
            (904.0 + (904.0 * _Complex_I)), (905.0 + (905.0 * _Complex_I)), (200.0 + (200.0 * _Complex_I)),
            (201.0 + (201.0 * _Complex_I)), (202.0 + (202.0 * _Complex_I)), (203.0 + (203.0 * _Complex_I)),
        };
        double s[2] = {2.0, 3.0};
        double scond = 0.05;
        double amax = 70.0;
        char equed = '?';

        zlaqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqsb_ scales the lower subset");
        ASSERT_EQ_DBL(4.0, creal(ab[0]), 1.0e-12, "zlaqsb_ scales the first lower subset real entry");
        ASSERT_EQ_DBL(40.0, cimag(ab[0]), 1.0e-12, "zlaqsb_ scales the first lower subset imaginary entry");
        ASSERT_EQ_DBL(42.0, creal(ab[1]), 1.0e-12, "zlaqsb_ scales the lower off-diagonal subset real entry");
        ASSERT_EQ_DBL(420.0, cimag(ab[1]), 1.0e-12, "zlaqsb_ scales the lower off-diagonal subset imaginary entry");
        ASSERT_EQ_DBL(18.0, creal(ab[4]), 1.0e-12, "zlaqsb_ scales the lower diagonal subset real entry");
        ASSERT_EQ_DBL(180.0, cimag(ab[4]), 1.0e-12, "zlaqsb_ scales the lower diagonal subset imaginary entry");
        ASSERT_EQ_DBL(902.0, creal(ab[3]), 0.0, "zlaqsb_ leaves padded lower rows real parts untouched");
        ASSERT_EQ_DBL(902.0, cimag(ab[3]), 0.0, "zlaqsb_ leaves padded lower rows imaginary parts untouched");
        ASSERT_EQ_DBL(200.0, creal(ab[8]), 0.0, "zlaqsb_ leaves trailing lower subset columns real parts untouched");
        ASSERT_EQ_DBL(200.0, cimag(ab[8]), 0.0, "zlaqsb_ leaves trailing lower subset columns imaginary parts untouched");
    }
}

static void test_zlaqsb_detects_small_ldab_nonunit_layout(void) {
    TEST_CASE("Detects an invalid non-unit stride layout when ldab is smaller than kd plus one");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int ldab = 1;
        double _Complex ab[2] = {
            (1.0 + (10.0 * _Complex_I)),
            (7.0 + (70.0 * _Complex_I)),
        };
        double s[2] = {2.0, 3.0};
        double scond = 0.05;
        double amax = 70.0;
        char equed = '?';

        zlaqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "zlaqsb_ detects invalid ldab before scaling");
        ASSERT_EQ_DBL(1.0, creal(ab[0]), 0.0, "zlaqsb_ leaves the first invalid-layout subset real entry untouched");
        ASSERT_EQ_DBL(10.0, cimag(ab[0]), 0.0, "zlaqsb_ leaves the first invalid-layout subset imaginary entry untouched");
        ASSERT_EQ_DBL(7.0, creal(ab[1]), 0.0, "zlaqsb_ leaves the final invalid-layout subset real entry untouched");
        ASSERT_EQ_DBL(70.0, cimag(ab[1]), 0.0, "zlaqsb_ leaves the final invalid-layout subset imaginary entry untouched");
    }
}

int main(void) {
    srand(42);
    test_zlaqsb_upper_subset_nonunit_layout();
    test_zlaqsb_lower_subset_nonunit_layout();
    test_zlaqsb_detects_small_ldab_nonunit_layout();
    print_test_summary("zlaqsb_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}