/* Focused tests for zlaqhe_ */
#include "../test_common.h"

extern void zlaqhe_(char *uplo, int *n, double _Complex *a, int *lda, double *s, double *scond, double *amax, char *equed);

static void test_zlaqhe_basic(void) {
    TEST_SUITE("zlaqhe_ basic");

    TEST_CASE("Upper Hermitian scaling forces diagonal real");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        double _Complex a[4] = {1.0 + (10.0 * _Complex_I), -3.0 + (1.0 * _Complex_I), 7.0 + (70.0 * _Complex_I),
                                2.0 + (20.0 * _Complex_I)};
        double s[2] = {2.0, 3.0};
        double scond = 0.05;
        double amax = 70.0;
        char equed = '?';

        zlaqhe_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqhe upper equed");
        ASSERT_EQ_DBL(creal(a[0]), 4.0, 1.0e-12, "zlaqhe upper d0 real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "zlaqhe upper d0 imag");
        ASSERT_EQ_DBL(creal(a[2]), 42.0, 1.0e-12, "zlaqhe upper offdiag real");
        ASSERT_EQ_DBL(cimag(a[2]), 420.0, 1.0e-12, "zlaqhe upper offdiag imag");
        ASSERT_EQ_DBL(creal(a[3]), 18.0, 1.0e-12, "zlaqhe upper d1 real");
        ASSERT_EQ_DBL(cimag(a[3]), 0.0, 1.0e-12, "zlaqhe upper d1 imag");
        ASSERT_EQ_DBL(creal(a[1]), -3.0, 1.0e-12, "zlaqhe upper leaves lower entry");
    }

    TEST_CASE("Lower Hermitian scaling forces diagonal real");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        double _Complex a[4] = {1.0 + (10.0 * _Complex_I), 7.0 + (70.0 * _Complex_I), -3.0 + (1.0 * _Complex_I),
                                2.0 + (20.0 * _Complex_I)};
        double s[2] = {2.0, 3.0};
        double scond = 0.05;
        double amax = 70.0;
        char equed = '?';

        zlaqhe_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqhe lower equed");
        ASSERT_EQ_DBL(creal(a[0]), 4.0, 1.0e-12, "zlaqhe lower d0 real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "zlaqhe lower d0 imag");
        ASSERT_EQ_DBL(creal(a[1]), 42.0, 1.0e-12, "zlaqhe lower offdiag real");
        ASSERT_EQ_DBL(cimag(a[1]), 420.0, 1.0e-12, "zlaqhe lower offdiag imag");
        ASSERT_EQ_DBL(creal(a[3]), 18.0, 1.0e-12, "zlaqhe lower d1 real");
        ASSERT_EQ_DBL(cimag(a[3]), 0.0, 1.0e-12, "zlaqhe lower d1 imag");
        ASSERT_EQ_DBL(creal(a[2]), -3.0, 1.0e-12, "zlaqhe lower leaves upper entry");
    }

    TEST_CASE("No equilibration when scond and amax are in range");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        double _Complex a[4] = {1.0 + (10.0 * _Complex_I), -3.0 + (1.0 * _Complex_I), 7.0 + (70.0 * _Complex_I),
                                2.0 + (20.0 * _Complex_I)};
        double s[2] = {2.0, 3.0};
        double scond = 0.5;
        double amax = 70.0;
        char equed = '?';

        zlaqhe_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "zlaqhe no-op equed");
        ASSERT_EQ_DBL(cimag(a[0]), 10.0, 1.0e-12, "zlaqhe no-op diagonal imag");
    }

    TEST_CASE("Amax outside safe range still equilibrates");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        double _Complex a[4] = {1.0 + (10.0 * _Complex_I), -3.0 + (1.0 * _Complex_I), 7.0 + (70.0 * _Complex_I),
                                2.0 + (20.0 * _Complex_I)};
        double s[2] = {2.0, 3.0};
        double scond = 1.0;
        double amax = 0.0;
        char equed = '?';

        zlaqhe_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqhe amax equed");
        ASSERT_EQ_DBL(creal(a[2]), 42.0, 1.0e-12, "zlaqhe amax offdiag real");
    }

    TEST_CASE("Quick return leaves matrix unchanged");
    {
        char uplo = 'U';
        int n = 0;
        int lda = 1;
        double _Complex a[1] = {9.0 + (3.0 * _Complex_I)};
        double s[1] = {2.0};
        double scond = 0.01;
        double amax = 9.0;
        char equed = '?';

        zlaqhe_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "zlaqhe quick return equed");
        ASSERT_EQ_DBL(creal(a[0]), 9.0, 1.0e-12, "zlaqhe quick return real");
        ASSERT_EQ_DBL(cimag(a[0]), 3.0, 1.0e-12, "zlaqhe quick return imag");
    }
}

int main(void) {
    srand(42);
    test_zlaqhe_basic();
    print_test_summary("zlaqhe_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
