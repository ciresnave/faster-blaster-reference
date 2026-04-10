/* Focused tests for zlaqsy_ */
#include "../test_common.h"

extern void zlaqsy_(char *uplo, int *n, double _Complex *a, int *lda, double *s, double *scond, double *amax,
                    char *equed);

static void test_zlaqsy_basic(void) {
    TEST_SUITE("zlaqsy_ basic");

    TEST_CASE("Upper storage scales complex entries with real factors");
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

        zlaqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqsy upper equed");
        ASSERT_EQ_DBL(creal(a[0]), 4.0, 1.0e-12, "zlaqsy upper a00 real");
        ASSERT_EQ_DBL(cimag(a[0]), 40.0, 1.0e-12, "zlaqsy upper a00 imag");
        ASSERT_EQ_DBL(creal(a[2]), 42.0, 1.0e-12, "zlaqsy upper a01 real");
        ASSERT_EQ_DBL(cimag(a[2]), 420.0, 1.0e-12, "zlaqsy upper a01 imag");
        ASSERT_EQ_DBL(creal(a[3]), 18.0, 1.0e-12, "zlaqsy upper a11 real");
        ASSERT_EQ_DBL(cimag(a[3]), 180.0, 1.0e-12, "zlaqsy upper a11 imag");
        ASSERT_EQ_DBL(creal(a[1]), -3.0, 1.0e-12, "zlaqsy upper leaves lower real");
    }

    TEST_CASE("Lower storage scales complex entries with real factors");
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

        zlaqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqsy lower equed");
        ASSERT_EQ_DBL(creal(a[0]), 4.0, 1.0e-12, "zlaqsy lower a00 real");
        ASSERT_EQ_DBL(cimag(a[0]), 40.0, 1.0e-12, "zlaqsy lower a00 imag");
        ASSERT_EQ_DBL(creal(a[1]), 42.0, 1.0e-12, "zlaqsy lower a10 real");
        ASSERT_EQ_DBL(cimag(a[1]), 420.0, 1.0e-12, "zlaqsy lower a10 imag");
        ASSERT_EQ_DBL(creal(a[3]), 18.0, 1.0e-12, "zlaqsy lower a11 real");
        ASSERT_EQ_DBL(cimag(a[3]), 180.0, 1.0e-12, "zlaqsy lower a11 imag");
        ASSERT_EQ_DBL(creal(a[2]), -3.0, 1.0e-12, "zlaqsy lower leaves upper real");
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

        zlaqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "zlaqsy no-op equed");
        ASSERT_EQ_DBL(creal(a[2]), 7.0, 1.0e-12, "zlaqsy no-op real");
        ASSERT_EQ_DBL(cimag(a[2]), 70.0, 1.0e-12, "zlaqsy no-op imag");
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

        zlaqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqsy amax equed");
        ASSERT_EQ_DBL(creal(a[2]), 42.0, 1.0e-12, "zlaqsy amax real");
        ASSERT_EQ_DBL(cimag(a[2]), 420.0, 1.0e-12, "zlaqsy amax imag");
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

        zlaqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "zlaqsy quick return equed");
        ASSERT_EQ_DBL(creal(a[0]), 9.0, 1.0e-12, "zlaqsy quick return real");
        ASSERT_EQ_DBL(cimag(a[0]), 3.0, 1.0e-12, "zlaqsy quick return imag");
    }
}

int main(void) {
    srand(42);
    test_zlaqsy_basic();
    print_test_summary("zlaqsy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
