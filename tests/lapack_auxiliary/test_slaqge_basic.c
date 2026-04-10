/* Focused tests for slaqge_ */
#include "../test_common.h"
#include <stdio.h>

extern void slaqge_(int *m, int *n, float *a, int *lda, float *r, float *c, float *rowcnd, float *colcnd, float *amax, char *equed);

static void test_slaqge_basic(void) {
    TEST_SUITE("slaqge_ basic");

    TEST_CASE("No equilibration when conditioning and amax are in range");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        float a[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        float r[2] = {7.0f, 11.0f};
        float c[2] = {13.0f, 17.0f};
        float rowcnd = 0.5f;
        float colcnd = 0.25f;
        float amax = 4.0f;
        char equed = '?';

        slaqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "slaqge equed no-op");
        ASSERT_EQ_FLT(a[0], 1.0f, 1.0e-5f, "slaqge no-op a00");
        ASSERT_EQ_FLT(a[1], 2.0f, 1.0e-5f, "slaqge no-op a10");
        ASSERT_EQ_FLT(a[2], 3.0f, 1.0e-5f, "slaqge no-op a01");
        ASSERT_EQ_FLT(a[3], 4.0f, 1.0e-5f, "slaqge no-op a11");
    }

    TEST_CASE("Row equilibration only");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        float a[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        float r[2] = {2.0f, 3.0f};
        float c[2] = {5.0f, 7.0f};
        float rowcnd = 0.05f;
        float colcnd = 1.0f;
        float amax = 4.0f;
        char equed = '?';

        slaqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('R', equed, "slaqge row equed");
        ASSERT_EQ_FLT(a[0], 2.0f, 1.0e-5f, "slaqge row a00");
        ASSERT_EQ_FLT(a[1], 6.0f, 1.0e-5f, "slaqge row a10");
        ASSERT_EQ_FLT(a[2], 6.0f, 1.0e-5f, "slaqge row a01");
        ASSERT_EQ_FLT(a[3], 12.0f, 1.0e-5f, "slaqge row a11");
    }

    TEST_CASE("Column equilibration only");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        float a[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        float r[2] = {2.0f, 3.0f};
        float c[2] = {5.0f, 7.0f};
        float rowcnd = 1.0f;
        float colcnd = 0.05f;
        float amax = 4.0f;
        char equed = '?';

        slaqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('C', equed, "slaqge col equed");
        ASSERT_EQ_FLT(a[0], 5.0f, 1.0e-5f, "slaqge col a00");
        ASSERT_EQ_FLT(a[1], 10.0f, 1.0e-5f, "slaqge col a10");
        ASSERT_EQ_FLT(a[2], 21.0f, 1.0e-5f, "slaqge col a01");
        ASSERT_EQ_FLT(a[3], 28.0f, 1.0e-5f, "slaqge col a11");
    }

    TEST_CASE("Row and column equilibration");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        float a[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        float r[2] = {2.0f, 3.0f};
        float c[2] = {5.0f, 7.0f};
        float rowcnd = 0.05f;
        float colcnd = 0.05f;
        float amax = 4.0f;
        char equed = '?';

        slaqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('B', equed, "slaqge both equed");
        ASSERT_EQ_FLT(a[0], 10.0f, 1.0e-5f, "slaqge both a00");
        ASSERT_EQ_FLT(a[1], 30.0f, 1.0e-5f, "slaqge both a10");
        ASSERT_EQ_FLT(a[2], 42.0f, 1.0e-5f, "slaqge both a01");
        ASSERT_EQ_FLT(a[3], 84.0f, 1.0e-5f, "slaqge both a11");
    }

    TEST_CASE("Amax outside safe range forces row equilibration");
    {
        int m = 2;
        int n = 1;
        int lda = 2;
        float a[2] = {4.0f, 5.0f};
        float r[2] = {2.0f, 4.0f};
        float c[1] = {3.0f};
        float rowcnd = 1.0f;
        float colcnd = 1.0f;
        float amax = 0.0f;
        char equed = '?';

        slaqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('R', equed, "slaqge amax equed");
        ASSERT_EQ_FLT(a[0], 8.0f, 1.0e-5f, "slaqge amax a0");
        ASSERT_EQ_FLT(a[1], 20.0f, 1.0e-5f, "slaqge amax a1");
    }

    TEST_CASE("Quick return leaves output unchanged");
    {
        int m = 0;
        int n = 0;
        float a[1] = {9.0f};
        int lda = 1;
        float r[1] = {2.0f};
        float c[1] = {3.0f};
        float rowcnd = 0.01f;
        float colcnd = 0.01f;
        float amax = 9.0f;
        char equed = '?';

        slaqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "slaqge quick return equed");
        ASSERT_EQ_FLT(a[0], 9.0f, 1.0e-5f, "slaqge quick return value");
    }
}

int main(void) {
    srand(42);
    test_slaqge_basic();
    print_test_summary("slaqge_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
