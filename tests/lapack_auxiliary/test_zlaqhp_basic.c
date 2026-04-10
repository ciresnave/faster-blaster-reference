/* Focused tests for zlaqhp_ */
#include "../test_common.h"

extern void zlaqhp_(char *uplo, int *n, double _Complex *ap, double *s, double *scond, double *amax, char *equed);

static void test_zlaqhp_basic(void) {
    TEST_SUITE("zlaqhp_ basic");

    TEST_CASE("Upper packed Hermitian scaling forces a real diagonal");
    {
        char uplo = 'U';
        int n = 2;
        double _Complex ap[3] = {1.0 + (10.0 * _Complex_I), 7.0 + (70.0 * _Complex_I), 2.0 + (20.0 * _Complex_I)};
        double s[2] = {2.0, 3.0};
        double scond = 0.05;
        double amax = 70.0;
        char equed = '?';

        zlaqhp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqhp upper equed");
        ASSERT_EQ_DBL(creal(ap[0]), 4.0, 1.0e-12, "zlaqhp upper d0 real");
        ASSERT_EQ_DBL(cimag(ap[0]), 0.0, 1.0e-12, "zlaqhp upper d0 imag");
        ASSERT_EQ_DBL(creal(ap[1]), 42.0, 1.0e-12, "zlaqhp upper offdiag real");
        ASSERT_EQ_DBL(cimag(ap[1]), 420.0, 1.0e-12, "zlaqhp upper offdiag imag");
        ASSERT_EQ_DBL(creal(ap[2]), 18.0, 1.0e-12, "zlaqhp upper d1 real");
        ASSERT_EQ_DBL(cimag(ap[2]), 0.0, 1.0e-12, "zlaqhp upper d1 imag");
    }

    TEST_CASE("Lower packed Hermitian scaling forces a real diagonal");
    {
        char uplo = 'L';
        int n = 2;
        double _Complex ap[3] = {1.0 + (10.0 * _Complex_I), 7.0 + (70.0 * _Complex_I), 2.0 + (20.0 * _Complex_I)};
        double s[2] = {2.0, 3.0};
        double scond = 0.05;
        double amax = 70.0;
        char equed = '?';

        zlaqhp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqhp lower equed");
        ASSERT_EQ_DBL(creal(ap[0]), 4.0, 1.0e-12, "zlaqhp lower d0 real");
        ASSERT_EQ_DBL(cimag(ap[0]), 0.0, 1.0e-12, "zlaqhp lower d0 imag");
        ASSERT_EQ_DBL(creal(ap[1]), 42.0, 1.0e-12, "zlaqhp lower offdiag real");
        ASSERT_EQ_DBL(cimag(ap[1]), 420.0, 1.0e-12, "zlaqhp lower offdiag imag");
        ASSERT_EQ_DBL(creal(ap[2]), 18.0, 1.0e-12, "zlaqhp lower d1 real");
        ASSERT_EQ_DBL(cimag(ap[2]), 0.0, 1.0e-12, "zlaqhp lower d1 imag");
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

        zlaqhp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "zlaqhp no-op equed");
        ASSERT_EQ_DBL(cimag(ap[0]), 10.0, 1.0e-12, "zlaqhp no-op diagonal imag");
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

        zlaqhp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqhp amax equed");
        ASSERT_EQ_DBL(creal(ap[1]), 42.0, 1.0e-12, "zlaqhp amax offdiag real");
    }

    TEST_CASE("Quick return leaves packed storage unchanged");
    {
        char uplo = 'U';
        int n = 0;
        double _Complex ap[1] = {9.0 + (3.0 * _Complex_I)};
        double s[1] = {2.0};
        double scond = 0.01;
        double amax = 9.0;
        char equed = '?';

        zlaqhp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "zlaqhp quick return equed");
        ASSERT_EQ_DBL(creal(ap[0]), 9.0, 1.0e-12, "zlaqhp quick return real");
        ASSERT_EQ_DBL(cimag(ap[0]), 3.0, 1.0e-12, "zlaqhp quick return imag");
    }
}

int main(void) {
    srand(42);
    test_zlaqhp_basic();
    print_test_summary("zlaqhp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
