/* Focused tests for zlaqge_ */
#include "../test_common.h"
#include <stdio.h>

extern void zlaqge_(int *m, int *n, double _Complex *a, int *lda, double *r, double *c, double *rowcnd, double *colcnd, double *amax, char *equed);

static void test_zlaqge_basic(void) {
    TEST_SUITE("zlaqge_ basic");

    TEST_CASE("No equilibration when conditioning and amax are in range");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        double _Complex a[4] = {1.0 + 10.0 * _Complex_I, 2.0 + 20.0 * _Complex_I, 3.0 + 30.0 * _Complex_I,
                                4.0 + 40.0 * _Complex_I};
        double r[2] = {7.0, 11.0};
        double c[2] = {13.0, 17.0};
        double rowcnd = 0.5;
        double colcnd = 0.25;
        double amax = 40.0;
        char equed = '?';

        zlaqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "zlaqge equed no-op");
        ASSERT_EQ_DBL(creal(a[0]), 1.0, 1.0e-12, "zlaqge no-op a00 real");
        ASSERT_EQ_DBL(cimag(a[0]), 10.0, 1.0e-12, "zlaqge no-op a00 imag");
        ASSERT_EQ_DBL(creal(a[3]), 4.0, 1.0e-12, "zlaqge no-op a11 real");
        ASSERT_EQ_DBL(cimag(a[3]), 40.0, 1.0e-12, "zlaqge no-op a11 imag");
    }

    TEST_CASE("Row equilibration only");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        double _Complex a[4] = {1.0 + 1.0 * _Complex_I, 2.0 + 2.0 * _Complex_I, 3.0 + 3.0 * _Complex_I,
                                4.0 + 4.0 * _Complex_I};
        double r[2] = {2.0, 3.0};
        double c[2] = {5.0, 7.0};
        double rowcnd = 0.05;
        double colcnd = 1.0;
        double amax = 4.0;
        char equed = '?';

        zlaqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('R', equed, "zlaqge row equed");
        ASSERT_EQ_DBL(creal(a[1]), 6.0, 1.0e-12, "zlaqge row a10 real");
        ASSERT_EQ_DBL(cimag(a[1]), 6.0, 1.0e-12, "zlaqge row a10 imag");
        ASSERT_EQ_DBL(creal(a[3]), 12.0, 1.0e-12, "zlaqge row a11 real");
        ASSERT_EQ_DBL(cimag(a[3]), 12.0, 1.0e-12, "zlaqge row a11 imag");
    }

    TEST_CASE("Column equilibration only");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        double _Complex a[4] = {1.0 + 1.0 * _Complex_I, 2.0 + 2.0 * _Complex_I, 3.0 + 3.0 * _Complex_I,
                                4.0 + 4.0 * _Complex_I};
        double r[2] = {2.0, 3.0};
        double c[2] = {5.0, 7.0};
        double rowcnd = 1.0;
        double colcnd = 0.05;
        double amax = 4.0;
        char equed = '?';

        zlaqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('C', equed, "zlaqge col equed");
        ASSERT_EQ_DBL(creal(a[2]), 21.0, 1.0e-12, "zlaqge col a01 real");
        ASSERT_EQ_DBL(cimag(a[2]), 21.0, 1.0e-12, "zlaqge col a01 imag");
        ASSERT_EQ_DBL(creal(a[3]), 28.0, 1.0e-12, "zlaqge col a11 real");
        ASSERT_EQ_DBL(cimag(a[3]), 28.0, 1.0e-12, "zlaqge col a11 imag");
    }

    TEST_CASE("Row and column equilibration");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        double _Complex a[4] = {1.0 + 1.0 * _Complex_I, 2.0 + 2.0 * _Complex_I, 3.0 + 3.0 * _Complex_I,
                                4.0 + 4.0 * _Complex_I};
        double r[2] = {2.0, 3.0};
        double c[2] = {5.0, 7.0};
        double rowcnd = 0.05;
        double colcnd = 0.05;
        double amax = 4.0;
        char equed = '?';

        zlaqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('B', equed, "zlaqge both equed");
        ASSERT_EQ_DBL(creal(a[0]), 10.0, 1.0e-12, "zlaqge both a00 real");
        ASSERT_EQ_DBL(cimag(a[0]), 10.0, 1.0e-12, "zlaqge both a00 imag");
        ASSERT_EQ_DBL(creal(a[3]), 84.0, 1.0e-12, "zlaqge both a11 real");
        ASSERT_EQ_DBL(cimag(a[3]), 84.0, 1.0e-12, "zlaqge both a11 imag");
    }

    TEST_CASE("Amax outside safe range forces row equilibration");
    {
        int m = 2;
        int n = 1;
        int lda = 2;
        double _Complex a[2] = {4.0 + 5.0 * _Complex_I, 6.0 + 7.0 * _Complex_I};
        double r[2] = {2.0, 4.0};
        double c[1] = {3.0};
        double rowcnd = 1.0;
        double colcnd = 1.0;
        double amax = 0.0;
        char equed = '?';

        zlaqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('R', equed, "zlaqge amax equed");
        ASSERT_EQ_DBL(creal(a[0]), 8.0, 1.0e-12, "zlaqge amax a0 real");
        ASSERT_EQ_DBL(cimag(a[0]), 10.0, 1.0e-12, "zlaqge amax a0 imag");
        ASSERT_EQ_DBL(creal(a[1]), 24.0, 1.0e-12, "zlaqge amax a1 real");
        ASSERT_EQ_DBL(cimag(a[1]), 28.0, 1.0e-12, "zlaqge amax a1 imag");
    }

    TEST_CASE("Quick return leaves output unchanged");
    {
        int m = 0;
        int n = 0;
        double _Complex a[1] = {9.0 + 3.0 * _Complex_I};
        int lda = 1;
        double r[1] = {2.0};
        double c[1] = {3.0};
        double rowcnd = 0.01;
        double colcnd = 0.01;
        double amax = 9.0;
        char equed = '?';

        zlaqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "zlaqge quick return equed");
        ASSERT_EQ_DBL(creal(a[0]), 9.0, 1.0e-12, "zlaqge quick return real");
        ASSERT_EQ_DBL(cimag(a[0]), 3.0, 1.0e-12, "zlaqge quick return imag");
    }
}

int main(void) {
    srand(42);
    test_zlaqge_basic();
    print_test_summary("zlaqge_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
