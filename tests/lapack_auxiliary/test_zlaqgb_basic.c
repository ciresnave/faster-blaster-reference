/* Focused tests for zlaqgb_ */
#include "../test_common.h"
#include <stdio.h>

extern void zlaqgb_(int *m, int *n, int *kl, int *ku, double _Complex *ab, int *ldab, double *r, double *c, double *rowcnd, double *colcnd, double *amax, char *equed);

static void init_zlaqgb_band(double _Complex *ab) {
    ab[0] = 99.0 + (1.0 * _Complex_I);
    ab[1] = 1.0 + (1.0 * _Complex_I);
    ab[2] = 4.0 + (4.0 * _Complex_I);
    ab[3] = 2.0 + (2.0 * _Complex_I);
    ab[4] = 5.0 + (5.0 * _Complex_I);
    ab[5] = 7.0 + (7.0 * _Complex_I);
    ab[6] = 3.0 + (3.0 * _Complex_I);
    ab[7] = 6.0 + (6.0 * _Complex_I);
    ab[8] = 88.0 + (2.0 * _Complex_I);
}

static void test_zlaqgb_basic(void) {
    TEST_SUITE("zlaqgb_ basic");
    TEST_CASE("No equilibration leaves band storage unchanged");
    {
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        double _Complex ab[9];
        double r[3] = {2.0, 3.0, 4.0};
        double c[3] = {5.0, 6.0, 7.0};
        double rowcnd = 0.5;
        double colcnd = 0.5;
        double amax = 7.0;
        char equed = '?';

        init_zlaqgb_band(ab);
        zlaqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "zlaqgb equed no-op");
        ASSERT_EQ_DBL(creal(ab[1]), 1.0, 1.0e-12, "zlaqgb no-op a00 real");
        ASSERT_EQ_DBL(cimag(ab[7]), 6.0, 1.0e-12, "zlaqgb no-op a22 imag");
    }
    TEST_CASE("Row equilibration scales each stored band entry by its row factor");
    {
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        double _Complex ab[9];
        double r[3] = {2.0, 3.0, 4.0};
        double c[3] = {5.0, 6.0, 7.0};
        double rowcnd = 0.05;
        double colcnd = 1.0;
        double amax = 7.0;
        char equed = '?';

        init_zlaqgb_band(ab);
        zlaqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('R', equed, "zlaqgb row equed");
        ASSERT_EQ_DBL(creal(ab[2]), 12.0, 1.0e-12, "zlaqgb row a10 real");
        ASSERT_EQ_DBL(cimag(ab[2]), 12.0, 1.0e-12, "zlaqgb row a10 imag");
        ASSERT_EQ_DBL(creal(ab[7]), 24.0, 1.0e-12, "zlaqgb row a22 real");
        ASSERT_EQ_DBL(cimag(ab[7]), 24.0, 1.0e-12, "zlaqgb row a22 imag");
    }
    TEST_CASE("Column equilibration scales each stored band entry by its column factor");
    {
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        double _Complex ab[9];
        double r[3] = {2.0, 3.0, 4.0};
        double c[3] = {5.0, 6.0, 7.0};
        double rowcnd = 1.0;
        double colcnd = 0.05;
        double amax = 7.0;
        char equed = '?';

        init_zlaqgb_band(ab);
        zlaqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('C', equed, "zlaqgb col equed");
        ASSERT_EQ_DBL(creal(ab[3]), 12.0, 1.0e-12, "zlaqgb col a01 real");
        ASSERT_EQ_DBL(cimag(ab[3]), 12.0, 1.0e-12, "zlaqgb col a01 imag");
        ASSERT_EQ_DBL(creal(ab[7]), 42.0, 1.0e-12, "zlaqgb col a22 real");
        ASSERT_EQ_DBL(cimag(ab[7]), 42.0, 1.0e-12, "zlaqgb col a22 imag");
    }
    TEST_CASE("Row and column equilibration scales each stored band entry by both factors");
    {
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        double _Complex ab[9];
        double r[3] = {2.0, 3.0, 4.0};
        double c[3] = {5.0, 6.0, 7.0};
        double rowcnd = 0.05;
        double colcnd = 0.05;
        double amax = 7.0;
        char equed = '?';

        init_zlaqgb_band(ab);
        zlaqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('B', equed, "zlaqgb both equed");
        ASSERT_EQ_DBL(creal(ab[1]), 10.0, 1.0e-12, "zlaqgb both a00 real");
        ASSERT_EQ_DBL(cimag(ab[1]), 10.0, 1.0e-12, "zlaqgb both a00 imag");
        ASSERT_EQ_DBL(creal(ab[7]), 168.0, 1.0e-12, "zlaqgb both a22 real");
        ASSERT_EQ_DBL(cimag(ab[7]), 168.0, 1.0e-12, "zlaqgb both a22 imag");
    }
    TEST_CASE("Amax outside safe range forces row equilibration");
    {
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        double _Complex ab[9];
        double r[3] = {2.0, 3.0, 4.0};
        double c[3] = {5.0, 6.0, 7.0};
        double rowcnd = 1.0;
        double colcnd = 1.0;
        double amax = 0.0;
        char equed = '?';

        init_zlaqgb_band(ab);
        zlaqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('R', equed, "zlaqgb amax equed");
        ASSERT_EQ_DBL(creal(ab[7]), 24.0, 1.0e-12, "zlaqgb amax a22 real");
        ASSERT_EQ_DBL(cimag(ab[7]), 24.0, 1.0e-12, "zlaqgb amax a22 imag");
    }
    TEST_CASE("Quick return leaves output unchanged");
    {
        int m = 0;
        int n = 0;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        double _Complex ab[1] = {9.0 + (3.0 * _Complex_I)};
        double r[1] = {2.0};
        double c[1] = {3.0};
        double rowcnd = 0.01;
        double colcnd = 0.01;
        double amax = 9.0;
        char equed = '?';

        zlaqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "zlaqgb quick return equed");
        ASSERT_EQ_DBL(creal(ab[0]), 9.0, 1.0e-12, "zlaqgb quick return real");
        ASSERT_EQ_DBL(cimag(ab[0]), 3.0, 1.0e-12, "zlaqgb quick return imag");
    }
}

int main(void) {
    srand(42);
    test_zlaqgb_basic();
    print_test_summary("zlaqgb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
