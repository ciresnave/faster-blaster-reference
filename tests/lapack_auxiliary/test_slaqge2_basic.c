/* Focused tests for slaqge2_ */
#include "../test_common.h"

extern void slaqge2_(int *m, int *n, float *a, int *lda, float *r, float *c, float *rowcnd, float *colcnd, float *amax, char *equed);

static void test_slaqge2_basic(void) {
    TEST_SUITE("slaqge2_ basic");

    TEST_CASE("Row and column equilibration scales the active matrix");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        float a[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float r[2] = {2.0F, 3.0F};
        float c[2] = {5.0F, 7.0F};
        float rowcnd = 0.05F;
        float colcnd = 0.05F;
        float amax = 4.0F;
        char equed = '?';

        slaqge2_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('B', equed, "slaqge2 both equed");
        ASSERT_EQ_FLT(a[0], 10.0F, 1.0e-5F, "slaqge2 both a00");
        ASSERT_EQ_FLT(a[1], 30.0F, 1.0e-5F, "slaqge2 both a10");
        ASSERT_EQ_FLT(a[2], 42.0F, 1.0e-5F, "slaqge2 both a01");
        ASSERT_EQ_FLT(a[3], 84.0F, 1.0e-5F, "slaqge2 both a11");
    }

    TEST_CASE("Column equilibration only");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        float a[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float r[2] = {2.0F, 3.0F};
        float c[2] = {5.0F, 7.0F};
        float rowcnd = 1.0F;
        float colcnd = 0.05F;
        float amax = 4.0F;
        char equed = '?';

        slaqge2_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('C', equed, "slaqge2 col equed");
        ASSERT_EQ_FLT(a[0], 5.0F, 1.0e-5F, "slaqge2 col a00");
        ASSERT_EQ_FLT(a[1], 10.0F, 1.0e-5F, "slaqge2 col a10");
        ASSERT_EQ_FLT(a[2], 21.0F, 1.0e-5F, "slaqge2 col a01");
        ASSERT_EQ_FLT(a[3], 28.0F, 1.0e-5F, "slaqge2 col a11");
    }

    TEST_CASE("Quick return leaves output unchanged");
    {
        int m = 0;
        int n = 0;
        float a[1] = {9.0F};
        int lda = 1;
        float r[1] = {2.0F};
        float c[1] = {3.0F};
        float rowcnd = 0.01F;
        float colcnd = 0.01F;
        float amax = 9.0F;
        char equed = '?';

        slaqge2_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "slaqge2 quick return equed");
        ASSERT_EQ_FLT(a[0], 9.0F, 1.0e-5F, "slaqge2 quick return value");
    }
}

int main(void) {
    srand(42);
    test_slaqge2_basic();
    print_test_summary("slaqge2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
