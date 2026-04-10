/* Focused tests for zlaqsp_ */
#include "../test_common.h"

extern void zlaqsp_(char *uplo, int *n, double _Complex *ap, double *s, double *scond, double *amax, char *equed);

static void test_zlaqsp_basic(void) {
    TEST_SUITE("zlaqsp_ basic");

    TEST_CASE("Upper packed storage scales complex entries");
    {
        char uplo = 'U';
        int n = 2;
        double _Complex ap[3] = {1.0 + (10.0 * _Complex_I), 7.0 + (70.0 * _Complex_I), 2.0 + (20.0 * _Complex_I)};
        double s[2] = {2.0, 3.0};
        double scond = 0.05;
        double amax = 70.0;
        char equed = '?';

        zlaqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqsp upper equed");
        ASSERT_EQ_DBL(creal(ap[0]), 4.0, 1.0e-12, "zlaqsp upper a00 real");
        ASSERT_EQ_DBL(cimag(ap[0]), 40.0, 1.0e-12, "zlaqsp upper a00 imag");
        ASSERT_EQ_DBL(creal(ap[1]), 42.0, 1.0e-12, "zlaqsp upper a01 real");
        ASSERT_EQ_DBL(cimag(ap[1]), 420.0, 1.0e-12, "zlaqsp upper a01 imag");
        ASSERT_EQ_DBL(creal(ap[2]), 18.0, 1.0e-12, "zlaqsp upper a11 real");
        ASSERT_EQ_DBL(cimag(ap[2]), 180.0, 1.0e-12, "zlaqsp upper a11 imag");
    }

    TEST_CASE("Lower packed storage scales complex entries");
    {
        char uplo = 'L';
        int n = 2;
        double _Complex ap[3] = {1.0 + (10.0 * _Complex_I), 7.0 + (70.0 * _Complex_I), 2.0 + (20.0 * _Complex_I)};
        double s[2] = {2.0, 3.0};
        double scond = 0.05;
        double amax = 70.0;
        char equed = '?';

        zlaqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqsp lower equed");
        ASSERT_EQ_DBL(creal(ap[0]), 4.0, 1.0e-12, "zlaqsp lower a00 real");
        ASSERT_EQ_DBL(cimag(ap[0]), 40.0, 1.0e-12, "zlaqsp lower a00 imag");
        ASSERT_EQ_DBL(creal(ap[1]), 42.0, 1.0e-12, "zlaqsp lower a10 real");
        ASSERT_EQ_DBL(cimag(ap[1]), 420.0, 1.0e-12, "zlaqsp lower a10 imag");
        ASSERT_EQ_DBL(creal(ap[2]), 18.0, 1.0e-12, "zlaqsp lower a11 real");
        ASSERT_EQ_DBL(cimag(ap[2]), 180.0, 1.0e-12, "zlaqsp lower a11 imag");
    }

    TEST_CASE("No equilibration when scond and amax are in range");
    {
        char uplo = 'U';
        int n = 2;
        double _Complex ap[3] = {1.0 + (10.0 * _Complex_I), 7.0 + (70.0 * _Complex_I), 2.0 + (20.0 * _Complex_I)};
        double s[2] = {2.0, 3.0};
        double scond = 0.5;
        double amax = 70.0;
        char equed = '?';

        zlaqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "zlaqsp no-op equed");
        ASSERT_EQ_DBL(creal(ap[1]), 7.0, 1.0e-12, "zlaqsp no-op a01 real");
        ASSERT_EQ_DBL(cimag(ap[1]), 70.0, 1.0e-12, "zlaqsp no-op a01 imag");
    }

    TEST_CASE("Amax outside safe range still equilibrates");
    {
        char uplo = 'U';
        int n = 2;
        double _Complex ap[3] = {1.0 + (10.0 * _Complex_I), 7.0 + (70.0 * _Complex_I), 2.0 + (20.0 * _Complex_I)};
        double s[2] = {2.0, 3.0};
        double scond = 1.0;
        double amax = 0.0;
        char equed = '?';

        zlaqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqsp amax equed");
        ASSERT_EQ_DBL(creal(ap[1]), 42.0, 1.0e-12, "zlaqsp amax a01 real");
        ASSERT_EQ_DBL(cimag(ap[1]), 420.0, 1.0e-12, "zlaqsp amax a01 imag");
    }

    TEST_CASE("Quick return leaves storage unchanged");
    {
        char uplo = 'U';
        int n = 0;
        double _Complex ap[1] = {9.0 + (3.0 * _Complex_I)};
        double s[1] = {2.0};
        double scond = 0.01;
        double amax = 9.0;
        char equed = '?';

        zlaqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "zlaqsp quick return equed");
        ASSERT_EQ_DBL(creal(ap[0]), 9.0, 1.0e-12, "zlaqsp quick return real");
        ASSERT_EQ_DBL(cimag(ap[0]), 3.0, 1.0e-12, "zlaqsp quick return imag");
    }
}

int main(void) {
    srand(42);
    test_zlaqsp_basic();
    print_test_summary("zlaqsp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
