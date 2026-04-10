/* Focused tests for dlaqgb_ */
#include "../test_common.h"
#include <stdio.h>

extern void dlaqgb_(int *m, int *n, int *kl, int *ku, double *ab, int *ldab, double *r, double *c, double *rowcnd, double *colcnd, double *amax, char *equed);

static void init_dlaqgb_band(double *ab) {
    ab[0] = 99.0;
    ab[1] = 1.0;
    ab[2] = 4.0;
    ab[3] = 2.0;
    ab[4] = 5.0;
    ab[5] = 7.0;
    ab[6] = 3.0;
    ab[7] = 6.0;
    ab[8] = 88.0;
}

static void test_dlaqgb_basic(void) {
    TEST_SUITE("dlaqgb_ basic");
    TEST_CASE("No equilibration leaves band storage unchanged");
    {
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        double ab[9];
        double r[3] = {2.0, 3.0, 4.0};
        double c[3] = {5.0, 6.0, 7.0};
        double rowcnd = 0.5;
        double colcnd = 0.5;
        double amax = 7.0;
        char equed = '?';

        init_dlaqgb_band(ab);
        dlaqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "dlaqgb equed no-op");
        ASSERT_EQ_DBL(ab[0], 99.0, 1.0e-12, "dlaqgb no-op sentinel 0");
        ASSERT_EQ_DBL(ab[4], 5.0, 1.0e-12, "dlaqgb no-op center");
        ASSERT_EQ_DBL(ab[8], 88.0, 1.0e-12, "dlaqgb no-op sentinel 8");
    }
    TEST_CASE("Row equilibration scales each stored band entry by its row factor");
    {
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        double ab[9];
        double r[3] = {2.0, 3.0, 4.0};
        double c[3] = {5.0, 6.0, 7.0};
        double rowcnd = 0.05;
        double colcnd = 1.0;
        double amax = 7.0;
        char equed = '?';

        init_dlaqgb_band(ab);
        dlaqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('R', equed, "dlaqgb row equed");
        ASSERT_EQ_DBL(ab[1], 2.0, 1.0e-12, "dlaqgb row a00");
        ASSERT_EQ_DBL(ab[2], 12.0, 1.0e-12, "dlaqgb row a10");
        ASSERT_EQ_DBL(ab[3], 4.0, 1.0e-12, "dlaqgb row a01");
        ASSERT_EQ_DBL(ab[4], 15.0, 1.0e-12, "dlaqgb row a11");
        ASSERT_EQ_DBL(ab[5], 28.0, 1.0e-12, "dlaqgb row a21");
        ASSERT_EQ_DBL(ab[6], 9.0, 1.0e-12, "dlaqgb row a12");
        ASSERT_EQ_DBL(ab[7], 24.0, 1.0e-12, "dlaqgb row a22");
    }
    TEST_CASE("Column equilibration scales each stored band entry by its column factor");
    {
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        double ab[9];
        double r[3] = {2.0, 3.0, 4.0};
        double c[3] = {5.0, 6.0, 7.0};
        double rowcnd = 1.0;
        double colcnd = 0.05;
        double amax = 7.0;
        char equed = '?';

        init_dlaqgb_band(ab);
        dlaqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('C', equed, "dlaqgb col equed");
        ASSERT_EQ_DBL(ab[1], 5.0, 1.0e-12, "dlaqgb col a00");
        ASSERT_EQ_DBL(ab[2], 20.0, 1.0e-12, "dlaqgb col a10");
        ASSERT_EQ_DBL(ab[3], 12.0, 1.0e-12, "dlaqgb col a01");
        ASSERT_EQ_DBL(ab[4], 30.0, 1.0e-12, "dlaqgb col a11");
        ASSERT_EQ_DBL(ab[5], 42.0, 1.0e-12, "dlaqgb col a21");
        ASSERT_EQ_DBL(ab[6], 21.0, 1.0e-12, "dlaqgb col a12");
        ASSERT_EQ_DBL(ab[7], 42.0, 1.0e-12, "dlaqgb col a22");
    }
    TEST_CASE("Row and column equilibration scales each stored band entry by both factors");
    {
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        double ab[9];
        double r[3] = {2.0, 3.0, 4.0};
        double c[3] = {5.0, 6.0, 7.0};
        double rowcnd = 0.05;
        double colcnd = 0.05;
        double amax = 7.0;
        char equed = '?';

        init_dlaqgb_band(ab);
        dlaqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('B', equed, "dlaqgb both equed");
        ASSERT_EQ_DBL(ab[1], 10.0, 1.0e-12, "dlaqgb both a00");
        ASSERT_EQ_DBL(ab[2], 60.0, 1.0e-12, "dlaqgb both a10");
        ASSERT_EQ_DBL(ab[3], 24.0, 1.0e-12, "dlaqgb both a01");
        ASSERT_EQ_DBL(ab[4], 90.0, 1.0e-12, "dlaqgb both a11");
        ASSERT_EQ_DBL(ab[5], 168.0, 1.0e-12, "dlaqgb both a21");
        ASSERT_EQ_DBL(ab[6], 63.0, 1.0e-12, "dlaqgb both a12");
        ASSERT_EQ_DBL(ab[7], 168.0, 1.0e-12, "dlaqgb both a22");
    }
    TEST_CASE("Amax outside safe range forces row equilibration");
    {
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        double ab[9];
        double r[3] = {2.0, 3.0, 4.0};
        double c[3] = {5.0, 6.0, 7.0};
        double rowcnd = 1.0;
        double colcnd = 1.0;
        double amax = 0.0;
        char equed = '?';

        init_dlaqgb_band(ab);
        dlaqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('R', equed, "dlaqgb amax equed");
        ASSERT_EQ_DBL(ab[1], 2.0, 1.0e-12, "dlaqgb amax a00");
        ASSERT_EQ_DBL(ab[7], 24.0, 1.0e-12, "dlaqgb amax a22");
    }
    TEST_CASE("Quick return leaves output unchanged");
    {
        int m = 0;
        int n = 0;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        double ab[1] = {9.0};
        double r[1] = {2.0};
        double c[1] = {3.0};
        double rowcnd = 0.01;
        double colcnd = 0.01;
        double amax = 9.0;
        char equed = '?';

        dlaqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "dlaqgb quick return equed");
        ASSERT_EQ_DBL(ab[0], 9.0, 1.0e-12, "dlaqgb quick return value");
    }
}

int main(void) {
    srand(42);
    test_dlaqgb_basic();
    print_test_summary("dlaqgb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
