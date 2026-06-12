/* Focused tests for dlaqge2_ */
#include "../test_common.h"

extern void dlaqge2_(int *m, int *n, double *a, int *lda, double *r, double *c, double *rowcnd, double *colcnd, double *amax, char *equed);

static void test_dlaqge2_basic(void) {
    TEST_SUITE("dlaqge2_ basic");

    TEST_CASE("Row and column equilibration scales the active matrix");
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

        dlaqge2_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('B', equed, "dlaqge2 both equed");
        ASSERT_EQ_DBL(a[0], 10.0, 1.0e-12, "dlaqge2 both a00");
        ASSERT_EQ_DBL(a[1], 30.0, 1.0e-12, "dlaqge2 both a10");
        ASSERT_EQ_DBL(a[2], 42.0, 1.0e-12, "dlaqge2 both a01");
        ASSERT_EQ_DBL(a[3], 84.0, 1.0e-12, "dlaqge2 both a11");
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

        dlaqge2_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('C', equed, "dlaqge2 col equed");
        ASSERT_EQ_DBL(a[0], 5.0, 1.0e-12, "dlaqge2 col a00");
        ASSERT_EQ_DBL(a[1], 10.0, 1.0e-12, "dlaqge2 col a10");
        ASSERT_EQ_DBL(a[2], 21.0, 1.0e-12, "dlaqge2 col a01");
        ASSERT_EQ_DBL(a[3], 28.0, 1.0e-12, "dlaqge2 col a11");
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

        dlaqge2_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "dlaqge2 quick return equed");
        ASSERT_EQ_DBL(a[0], 9.0, 1.0e-12, "dlaqge2 quick return value");
    }
}

int main(void) {
    srand(42);
    test_dlaqge2_basic();
    print_test_summary("dlaqge2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
