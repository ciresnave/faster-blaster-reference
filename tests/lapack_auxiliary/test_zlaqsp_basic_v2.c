/* Additional deterministic tests for zlaqsp_. */
#include "../test_common.h"

extern void zlaqsp_(char *uplo, int *n, double _Complex *ap, double *s, double *scond, double *amax, char *equed);

static void test_zlaqsp_upper_subset_nonunit_layout(void) {
    TEST_SUITE("zlaqsp_ v2");
    TEST_CASE("Scales the upper active subset in a non-unit packed layout");
    {
        char uplo = 'U';
        int n = 3;
        double _Complex ap[8] = {
            (1.0 + (10.0 * _Complex_I)), (7.0 + (70.0 * _Complex_I)), (2.0 + (20.0 * _Complex_I)),
            (11.0 + (110.0 * _Complex_I)), (13.0 + (130.0 * _Complex_I)), (3.0 + (30.0 * _Complex_I)),
            (200.0 + (200.0 * _Complex_I)), (201.0 + (201.0 * _Complex_I)),
        };
        double s[3] = {2.0, 3.0, 5.0};
        double scond = 0.05;
        double amax = 130.0;
        char equed = '?';

        zlaqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqsp_ scales the upper subset");
        ASSERT_EQ_DBL(4.0, creal(ap[0]), 1.0e-12, "zlaqsp_ scales the first upper subset real entry");
        ASSERT_EQ_DBL(40.0, cimag(ap[0]), 1.0e-12, "zlaqsp_ scales the first upper subset imaginary entry");
        ASSERT_EQ_DBL(42.0, creal(ap[1]), 1.0e-12, "zlaqsp_ scales the upper subset off-diagonal real entry");
        ASSERT_EQ_DBL(420.0, cimag(ap[1]), 1.0e-12, "zlaqsp_ scales the upper subset off-diagonal imaginary entry");
        ASSERT_EQ_DBL(18.0, creal(ap[2]), 1.0e-12, "zlaqsp_ scales the upper subset diagonal real entry");
        ASSERT_EQ_DBL(180.0, cimag(ap[2]), 1.0e-12, "zlaqsp_ scales the upper subset diagonal imaginary entry");
        ASSERT_EQ_DBL(110.0, creal(ap[3]), 1.0e-12, "zlaqsp_ scales the upper subset second-column real entry");
        ASSERT_EQ_DBL(1100.0, cimag(ap[3]), 1.0e-12, "zlaqsp_ scales the upper subset second-column imaginary entry");
        ASSERT_EQ_DBL(200.0, creal(ap[6]), 0.0, "zlaqsp_ leaves trailing upper subset buffer real entries untouched");
        ASSERT_EQ_DBL(200.0, cimag(ap[6]), 0.0, "zlaqsp_ leaves trailing upper subset buffer imaginary entries untouched");
    }
}

static void test_zlaqsp_lower_subset_nonunit_layout(void) {
    TEST_CASE("Scales the lower active subset in a non-unit packed layout");
    {
        char uplo = 'L';
        int n = 3;
        double _Complex ap[8] = {
            (1.0 + (10.0 * _Complex_I)), (7.0 + (70.0 * _Complex_I)), (11.0 + (110.0 * _Complex_I)),
            (2.0 + (20.0 * _Complex_I)), (13.0 + (130.0 * _Complex_I)), (3.0 + (30.0 * _Complex_I)),
            (200.0 + (200.0 * _Complex_I)), (201.0 + (201.0 * _Complex_I)),
        };
        double s[3] = {2.0, 3.0, 5.0};
        double scond = 0.05;
        double amax = 130.0;
        char equed = '?';

        zlaqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqsp_ scales the lower subset");
        ASSERT_EQ_DBL(4.0, creal(ap[0]), 1.0e-12, "zlaqsp_ scales the first lower subset real entry");
        ASSERT_EQ_DBL(40.0, cimag(ap[0]), 1.0e-12, "zlaqsp_ scales the first lower subset imaginary entry");
        ASSERT_EQ_DBL(42.0, creal(ap[1]), 1.0e-12, "zlaqsp_ scales the lower subset off-diagonal real entry");
        ASSERT_EQ_DBL(420.0, cimag(ap[1]), 1.0e-12, "zlaqsp_ scales the lower subset off-diagonal imaginary entry");
        ASSERT_EQ_DBL(110.0, creal(ap[2]), 1.0e-12, "zlaqsp_ scales the lower subset tall real entry");
        ASSERT_EQ_DBL(1100.0, cimag(ap[2]), 1.0e-12, "zlaqsp_ scales the lower subset tall imaginary entry");
        ASSERT_EQ_DBL(18.0, creal(ap[3]), 1.0e-12, "zlaqsp_ scales the lower subset diagonal real entry");
        ASSERT_EQ_DBL(180.0, cimag(ap[3]), 1.0e-12, "zlaqsp_ scales the lower subset diagonal imaginary entry");
        ASSERT_EQ_DBL(200.0, creal(ap[6]), 0.0, "zlaqsp_ leaves trailing lower subset buffer real entries untouched");
        ASSERT_EQ_DBL(200.0, cimag(ap[6]), 0.0, "zlaqsp_ leaves trailing lower subset buffer imaginary entries untouched");
    }
}

static void test_zlaqsp_detects_invalid_uplo_nonunit_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit packed layout and uses lower subset storage");
    {
        char uplo = 'X';
        int n = 3;
        double _Complex ap[8] = {
            (1.0 + (10.0 * _Complex_I)), (7.0 + (70.0 * _Complex_I)), (2.0 + (20.0 * _Complex_I)),
            (11.0 + (110.0 * _Complex_I)), (13.0 + (130.0 * _Complex_I)), (3.0 + (30.0 * _Complex_I)),
            (200.0 + (200.0 * _Complex_I)), (201.0 + (201.0 * _Complex_I)),
        };
        double s[3] = {2.0, 3.0, 5.0};
        double scond = 0.05;
        double amax = 130.0;
        char equed = '?';

        zlaqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqsp_ detects invalid uplo by using lower-storage handling");
        ASSERT_EQ_DBL(4.0, creal(ap[0]), 1.0e-12, "zlaqsp_ scales the lower fallback first real entry");
        ASSERT_EQ_DBL(40.0, cimag(ap[0]), 1.0e-12, "zlaqsp_ scales the lower fallback first imaginary entry");
        ASSERT_EQ_DBL(42.0, creal(ap[1]), 1.0e-12, "zlaqsp_ scales the lower fallback second real entry");
        ASSERT_EQ_DBL(420.0, cimag(ap[1]), 1.0e-12, "zlaqsp_ scales the lower fallback second imaginary entry");
        ASSERT_EQ_DBL(20.0, creal(ap[2]), 1.0e-12, "zlaqsp_ scales the invalid-uplo lower subset tall real entry");
        ASSERT_EQ_DBL(200.0, cimag(ap[2]), 1.0e-12, "zlaqsp_ scales the invalid-uplo lower subset tall imaginary entry");
        ASSERT_EQ_DBL(99.0, creal(ap[3]), 1.0e-12, "zlaqsp_ scales the invalid-uplo lower subset diagonal real entry");
        ASSERT_EQ_DBL(990.0, cimag(ap[3]), 1.0e-12, "zlaqsp_ scales the invalid-uplo lower subset diagonal imaginary entry");
        ASSERT_EQ_DBL(200.0, creal(ap[6]), 0.0, "zlaqsp_ leaves invalid-uplo trailing subset buffer real entries untouched");
        ASSERT_EQ_DBL(200.0, cimag(ap[6]), 0.0, "zlaqsp_ leaves invalid-uplo trailing subset buffer imaginary entries untouched");
    }
}

int main(void) {
    srand(42);
    test_zlaqsp_upper_subset_nonunit_layout();
    test_zlaqsp_lower_subset_nonunit_layout();
    test_zlaqsp_detects_invalid_uplo_nonunit_layout();
    print_test_summary("zlaqsp_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}