/* Focused tests for dlaqge_ */
#include "../test_common.h"
#include <stdio.h>

extern void dlaqge_(int *m, int *n, double *a, int *lda, double *r, double *c, double *rowcnd, double *colcnd, double *amax, char *equed);

static void test_dlaqge_basic(void) {
    TEST_SUITE("dlaqge_ basic");

    TEST_CASE("No equilibration when conditioning and amax are in range");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        double a[4] = {1.0, 2.0, 3.0, 4.0};
        double r[2] = {7.0, 11.0};
        double c[2] = {13.0, 17.0};
        double rowcnd = 0.5;
        double colcnd = 0.25;
        double amax = 4.0;
        char equed = '?';

        dlaqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "dlaqge equed no-op");
        ASSERT_EQ_DBL(a[0], 1.0, 1.0e-12, "dlaqge no-op a00");
        ASSERT_EQ_DBL(a[1], 2.0, 1.0e-12, "dlaqge no-op a10");
        ASSERT_EQ_DBL(a[2], 3.0, 1.0e-12, "dlaqge no-op a01");
        ASSERT_EQ_DBL(a[3], 4.0, 1.0e-12, "dlaqge no-op a11");
    }

    TEST_CASE("Row equilibration only");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        double a[4] = {1.0, 2.0, 3.0, 4.0};
        double r[2] = {2.0, 3.0};
        double c[2] = {5.0, 7.0};
        double rowcnd = 0.05;
        double colcnd = 1.0;
        double amax = 4.0;
        char equed = '?';

        dlaqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('R', equed, "dlaqge row equed");
        ASSERT_EQ_DBL(a[0], 2.0, 1.0e-12, "dlaqge row a00");
        ASSERT_EQ_DBL(a[1], 6.0, 1.0e-12, "dlaqge row a10");
        ASSERT_EQ_DBL(a[2], 6.0, 1.0e-12, "dlaqge row a01");
        ASSERT_EQ_DBL(a[3], 12.0, 1.0e-12, "dlaqge row a11");
    }

    TEST_CASE("Column equilibration only");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        double a[4] = {1.0, 2.0, 3.0, 4.0};
        double r[2] = {2.0, 3.0};
        double c[2] = {5.0, 7.0};
        double rowcnd = 1.0;
        double colcnd = 0.05;
        double amax = 4.0;
        char equed = '?';

        dlaqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('C', equed, "dlaqge col equed");
        ASSERT_EQ_DBL(a[0], 5.0, 1.0e-12, "dlaqge col a00");
        ASSERT_EQ_DBL(a[1], 10.0, 1.0e-12, "dlaqge col a10");
        ASSERT_EQ_DBL(a[2], 21.0, 1.0e-12, "dlaqge col a01");
        ASSERT_EQ_DBL(a[3], 28.0, 1.0e-12, "dlaqge col a11");
    }

    TEST_CASE("Row and column equilibration");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        double a[4] = {1.0, 2.0, 3.0, 4.0};
        double r[2] = {2.0, 3.0};
        double c[2] = {5.0, 7.0};
        double rowcnd = 0.05;
        double colcnd = 0.05;
        double amax = 4.0;
        char equed = '?';

        dlaqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('B', equed, "dlaqge both equed");
        ASSERT_EQ_DBL(a[0], 10.0, 1.0e-12, "dlaqge both a00");
        ASSERT_EQ_DBL(a[1], 30.0, 1.0e-12, "dlaqge both a10");
        ASSERT_EQ_DBL(a[2], 42.0, 1.0e-12, "dlaqge both a01");
        ASSERT_EQ_DBL(a[3], 84.0, 1.0e-12, "dlaqge both a11");
    }

    TEST_CASE("Amax outside safe range forces row equilibration");
    {
        int m = 2;
        int n = 1;
        int lda = 2;
        double a[2] = {4.0, 5.0};
        double r[2] = {2.0, 4.0};
        double c[1] = {3.0};
        double rowcnd = 1.0;
        double colcnd = 1.0;
        double amax = 0.0;
        char equed = '?';

        dlaqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('R', equed, "dlaqge amax equed");
        ASSERT_EQ_DBL(a[0], 8.0, 1.0e-12, "dlaqge amax a0");
        ASSERT_EQ_DBL(a[1], 20.0, 1.0e-12, "dlaqge amax a1");
    }

    TEST_CASE("Quick return leaves output unchanged");
    {
        int m = 0;
        int n = 0;
        double a[1] = {9.0};
        int lda = 1;
        double r[1] = {2.0};
        double c[1] = {3.0};
        double rowcnd = 0.01;
        double colcnd = 0.01;
        double amax = 9.0;
        char equed = '?';

        dlaqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "dlaqge quick return equed");
        ASSERT_EQ_DBL(a[0], 9.0, 1.0e-12, "dlaqge quick return value");
    }
}

int main(void) {
    srand(42);
    test_dlaqge_basic();
    print_test_summary("dlaqge_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
