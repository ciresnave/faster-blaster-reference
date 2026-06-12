/* Additional deterministic tests for zlaqsy_. */
#include "../test_common.h"

extern void zlaqsy_(char *uplo, int *n, double _Complex *a, int *lda, double *s, double *scond, double *amax,
                    char *equed);

static void test_zlaqsy_upper_subset_nonunit_layout(void) {
    TEST_SUITE("zlaqsy_ v2");
    TEST_CASE("Scales only the upper active subset in a non-unit stride layout");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 4;
        double _Complex a[12] = {
            (1.0 + (10.0 * _Complex_I)), (-9.0 + (90.0 * _Complex_I)), (-8.0 + (80.0 * _Complex_I)),
            (-7.0 + (70.0 * _Complex_I)), (7.0 + (70.0 * _Complex_I)), (2.0 + (20.0 * _Complex_I)),
            (-6.0 + (60.0 * _Complex_I)), (-5.0 + (50.0 * _Complex_I)), (200.0 + (200.0 * _Complex_I)),
            (201.0 + (201.0 * _Complex_I)), (202.0 + (202.0 * _Complex_I)), (203.0 + (203.0 * _Complex_I)),
        };
        double s[2] = {2.0, 3.0};
        double scond = 0.05;
        double amax = 70.0;
        char equed = '?';

        zlaqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqsy_ scales the upper subset");
        ASSERT_EQ_DBL(4.0, creal(a[0]), 1.0e-12, "zlaqsy_ scales the first upper subset real entry");
        ASSERT_EQ_DBL(40.0, cimag(a[0]), 1.0e-12, "zlaqsy_ scales the first upper subset imaginary entry");
        ASSERT_EQ_DBL(42.0, creal(a[4]), 1.0e-12, "zlaqsy_ scales the upper off-diagonal subset real entry");
        ASSERT_EQ_DBL(420.0, cimag(a[4]), 1.0e-12, "zlaqsy_ scales the upper off-diagonal subset imaginary entry");
        ASSERT_EQ_DBL(18.0, creal(a[5]), 1.0e-12, "zlaqsy_ scales the upper diagonal subset real entry");
        ASSERT_EQ_DBL(180.0, cimag(a[5]), 1.0e-12, "zlaqsy_ scales the upper diagonal subset imaginary entry");
        ASSERT_EQ_DBL(-9.0, creal(a[1]), 0.0, "zlaqsy_ leaves lower upper-layout real entries untouched");
        ASSERT_EQ_DBL(90.0, cimag(a[1]), 0.0, "zlaqsy_ leaves lower upper-layout imaginary entries untouched");
        ASSERT_EQ_DBL(200.0, creal(a[8]), 0.0, "zlaqsy_ leaves trailing upper subset columns real parts untouched");
        ASSERT_EQ_DBL(200.0, cimag(a[8]), 0.0, "zlaqsy_ leaves trailing upper subset columns imaginary parts untouched");
    }
}

static void test_zlaqsy_lower_subset_nonunit_layout(void) {
    TEST_CASE("Scales only the lower active subset in a non-unit stride layout");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 4;
        double _Complex a[12] = {
            (1.0 + (10.0 * _Complex_I)), (7.0 + (70.0 * _Complex_I)), (901.0 + (901.0 * _Complex_I)),
            (902.0 + (902.0 * _Complex_I)), (-3.0 + (30.0 * _Complex_I)), (2.0 + (20.0 * _Complex_I)),
            (903.0 + (903.0 * _Complex_I)), (904.0 + (904.0 * _Complex_I)), (200.0 + (200.0 * _Complex_I)),
            (201.0 + (201.0 * _Complex_I)), (202.0 + (202.0 * _Complex_I)), (203.0 + (203.0 * _Complex_I)),
        };
        double s[2] = {2.0, 3.0};
        double scond = 0.05;
        double amax = 70.0;
        char equed = '?';

        zlaqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqsy_ scales the lower subset");
        ASSERT_EQ_DBL(4.0, creal(a[0]), 1.0e-12, "zlaqsy_ scales the first lower subset real entry");
        ASSERT_EQ_DBL(40.0, cimag(a[0]), 1.0e-12, "zlaqsy_ scales the first lower subset imaginary entry");
        ASSERT_EQ_DBL(42.0, creal(a[1]), 1.0e-12, "zlaqsy_ scales the lower off-diagonal subset real entry");
        ASSERT_EQ_DBL(420.0, cimag(a[1]), 1.0e-12, "zlaqsy_ scales the lower off-diagonal subset imaginary entry");
        ASSERT_EQ_DBL(18.0, creal(a[5]), 1.0e-12, "zlaqsy_ scales the lower diagonal subset real entry");
        ASSERT_EQ_DBL(180.0, cimag(a[5]), 1.0e-12, "zlaqsy_ scales the lower diagonal subset imaginary entry");
        ASSERT_EQ_DBL(-3.0, creal(a[4]), 0.0, "zlaqsy_ leaves upper lower-layout real entries untouched");
        ASSERT_EQ_DBL(30.0, cimag(a[4]), 0.0, "zlaqsy_ leaves upper lower-layout imaginary entries untouched");
        ASSERT_EQ_DBL(200.0, creal(a[8]), 0.0, "zlaqsy_ leaves trailing lower subset columns real parts untouched");
        ASSERT_EQ_DBL(200.0, cimag(a[8]), 0.0, "zlaqsy_ leaves trailing lower subset columns imaginary parts untouched");
    }
}

static void test_zlaqsy_detects_invalid_uplo_nonunit_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit stride layout and preserves upper subset entries");
    {
        char uplo = 'X';
        int n = 2;
        int lda = 4;
        double _Complex a[12] = {
            (1.0 + (10.0 * _Complex_I)), (7.0 + (70.0 * _Complex_I)), (901.0 + (901.0 * _Complex_I)),
            (902.0 + (902.0 * _Complex_I)), (99.0 + (990.0 * _Complex_I)), (2.0 + (20.0 * _Complex_I)),
            (903.0 + (903.0 * _Complex_I)), (904.0 + (904.0 * _Complex_I)), (200.0 + (200.0 * _Complex_I)),
            (201.0 + (201.0 * _Complex_I)), (202.0 + (202.0 * _Complex_I)), (203.0 + (203.0 * _Complex_I)),
        };
        double s[2] = {2.0, 3.0};
        double scond = 0.05;
        double amax = 70.0;
        char equed = '?';

        zlaqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqsy_ detects invalid uplo by using lower-storage handling");
        ASSERT_EQ_DBL(4.0, creal(a[0]), 1.0e-12, "zlaqsy_ scales the lower fallback diagonal real entry");
        ASSERT_EQ_DBL(40.0, cimag(a[0]), 1.0e-12, "zlaqsy_ scales the lower fallback diagonal imaginary entry");
        ASSERT_EQ_DBL(42.0, creal(a[1]), 1.0e-12, "zlaqsy_ scales the lower fallback off-diagonal real entry");
        ASSERT_EQ_DBL(420.0, cimag(a[1]), 1.0e-12, "zlaqsy_ scales the lower fallback off-diagonal imaginary entry");
        ASSERT_EQ_DBL(18.0, creal(a[5]), 1.0e-12, "zlaqsy_ scales the lower fallback trailing diagonal real entry");
        ASSERT_EQ_DBL(180.0, cimag(a[5]), 1.0e-12, "zlaqsy_ scales the lower fallback trailing diagonal imaginary entry");
        ASSERT_EQ_DBL(99.0, creal(a[4]), 0.0, "zlaqsy_ preserves invalid-uplo upper subset real entries");
        ASSERT_EQ_DBL(990.0, cimag(a[4]), 0.0, "zlaqsy_ preserves invalid-uplo upper subset imaginary entries");
    }
}

int main(void) {
    srand(42);
    test_zlaqsy_upper_subset_nonunit_layout();
    test_zlaqsy_lower_subset_nonunit_layout();
    test_zlaqsy_detects_invalid_uplo_nonunit_layout();
    print_test_summary("zlaqsy_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}