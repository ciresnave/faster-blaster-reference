/* Focused tests for zlaqsb_ */
#include "../test_common.h"

extern void zlaqsb_(char *uplo, int *n, int *kd, double _Complex *ab, int *ldab, double *s, double *scond, double *amax,
                    char *equed);

static void test_zlaqsb_basic(void) {
    TEST_SUITE("zlaqsb_ basic");

    TEST_CASE("Upper-band storage scales complex entries");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        double _Complex ab[4] = {0.0 + (0.0 * _Complex_I), 1.0 + (10.0 * _Complex_I), 7.0 + (70.0 * _Complex_I),
                                 2.0 + (20.0 * _Complex_I)};
        double s[2] = {2.0, 3.0};
        double scond = 0.05;
        double amax = 70.0;
        char equed = '?';

        zlaqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqsb upper equed");
        ASSERT_EQ_DBL(creal(ab[1]), 4.0, 1.0e-12, "zlaqsb upper diag0 real");
        ASSERT_EQ_DBL(cimag(ab[1]), 40.0, 1.0e-12, "zlaqsb upper diag0 imag");
        ASSERT_EQ_DBL(creal(ab[2]), 42.0, 1.0e-12, "zlaqsb upper offdiag real");
        ASSERT_EQ_DBL(cimag(ab[2]), 420.0, 1.0e-12, "zlaqsb upper offdiag imag");
        ASSERT_EQ_DBL(creal(ab[3]), 18.0, 1.0e-12, "zlaqsb upper diag1 real");
        ASSERT_EQ_DBL(cimag(ab[3]), 180.0, 1.0e-12, "zlaqsb upper diag1 imag");
    }

    TEST_CASE("Lower-band storage scales complex entries");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        double _Complex ab[4] = {1.0 + (10.0 * _Complex_I), 7.0 + (70.0 * _Complex_I), 2.0 + (20.0 * _Complex_I),
                                 0.0 + (0.0 * _Complex_I)};
        double s[2] = {2.0, 3.0};
        double scond = 0.05;
        double amax = 70.0;
        char equed = '?';

        zlaqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqsb lower equed");
        ASSERT_EQ_DBL(creal(ab[0]), 4.0, 1.0e-12, "zlaqsb lower diag0 real");
        ASSERT_EQ_DBL(cimag(ab[0]), 40.0, 1.0e-12, "zlaqsb lower diag0 imag");
        ASSERT_EQ_DBL(creal(ab[1]), 42.0, 1.0e-12, "zlaqsb lower offdiag real");
        ASSERT_EQ_DBL(cimag(ab[1]), 420.0, 1.0e-12, "zlaqsb lower offdiag imag");
        ASSERT_EQ_DBL(creal(ab[2]), 18.0, 1.0e-12, "zlaqsb lower diag1 real");
        ASSERT_EQ_DBL(cimag(ab[2]), 180.0, 1.0e-12, "zlaqsb lower diag1 imag");
    }

    TEST_CASE("No equilibration when scond and amax are in range");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        double _Complex ab[4] = {0.0 + (0.0 * _Complex_I), 1.0 + (10.0 * _Complex_I), 7.0 + (70.0 * _Complex_I),
                                 2.0 + (20.0 * _Complex_I)};
        double s[2] = {2.0, 3.0};
        double scond = 0.5;
        double amax = 70.0;
        char equed = '?';

        zlaqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "zlaqsb no-op equed");
        ASSERT_EQ_DBL(creal(ab[2]), 7.0, 1.0e-12, "zlaqsb no-op offdiag real");
        ASSERT_EQ_DBL(cimag(ab[2]), 70.0, 1.0e-12, "zlaqsb no-op offdiag imag");
    }

    TEST_CASE("Amax outside safe range still equilibrates");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        double _Complex ab[4] = {0.0 + (0.0 * _Complex_I), 1.0 + (10.0 * _Complex_I), 7.0 + (70.0 * _Complex_I),
                                 2.0 + (20.0 * _Complex_I)};
        double s[2] = {2.0, 3.0};
        double scond = 1.0;
        double amax = 0.0;
        char equed = '?';

        zlaqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqsb amax equed");
        ASSERT_EQ_DBL(creal(ab[2]), 42.0, 1.0e-12, "zlaqsb amax offdiag real");
        ASSERT_EQ_DBL(cimag(ab[2]), 420.0, 1.0e-12, "zlaqsb amax offdiag imag");
    }

    TEST_CASE("Quick return leaves storage unchanged");
    {
        char uplo = 'U';
        int n = 0;
        int kd = 1;
        int ldab = 2;
        double _Complex ab[1] = {9.0 + (3.0 * _Complex_I)};
        double s[1] = {2.0};
        double scond = 0.01;
        double amax = 9.0;
        char equed = '?';

        zlaqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "zlaqsb quick return equed");
        ASSERT_EQ_DBL(creal(ab[0]), 9.0, 1.0e-12, "zlaqsb quick return real");
        ASSERT_EQ_DBL(cimag(ab[0]), 3.0, 1.0e-12, "zlaqsb quick return imag");
    }
}

int main(void) {
    srand(42);
    test_zlaqsb_basic();
    print_test_summary("zlaqsb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
