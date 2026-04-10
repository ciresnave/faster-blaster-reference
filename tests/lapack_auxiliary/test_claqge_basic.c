/* Focused tests for claqge_ */
#include "../test_common.h"
#include <stdio.h>

extern void claqge_(int *m, int *n, float _Complex *a, int *lda, float *r, float *c, float *rowcnd, float *colcnd, float *amax, char *equed);

static void test_claqge_basic(void) {
    TEST_SUITE("claqge_ basic");

    TEST_CASE("No equilibration when conditioning and amax are in range");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        float _Complex a[4] = {1.0f + 10.0f * _Complex_I, 2.0f + 20.0f * _Complex_I, 3.0f + 30.0f * _Complex_I,
                               4.0f + 40.0f * _Complex_I};
        float r[2] = {7.0f, 11.0f};
        float c[2] = {13.0f, 17.0f};
        float rowcnd = 0.5f;
        float colcnd = 0.25f;
        float amax = 40.0f;
        char equed = '?';

        claqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "claqge equed no-op");
        ASSERT_EQ_FLT(crealf(a[0]), 1.0f, 1.0e-5f, "claqge no-op a00 real");
        ASSERT_EQ_FLT(cimagf(a[0]), 10.0f, 1.0e-5f, "claqge no-op a00 imag");
        ASSERT_EQ_FLT(crealf(a[3]), 4.0f, 1.0e-5f, "claqge no-op a11 real");
        ASSERT_EQ_FLT(cimagf(a[3]), 40.0f, 1.0e-5f, "claqge no-op a11 imag");
    }

    TEST_CASE("Row equilibration only");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        float _Complex a[4] = {1.0f + 1.0f * _Complex_I, 2.0f + 2.0f * _Complex_I, 3.0f + 3.0f * _Complex_I,
                               4.0f + 4.0f * _Complex_I};
        float r[2] = {2.0f, 3.0f};
        float c[2] = {5.0f, 7.0f};
        float rowcnd = 0.05f;
        float colcnd = 1.0f;
        float amax = 4.0f;
        char equed = '?';

        claqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('R', equed, "claqge row equed");
        ASSERT_EQ_FLT(crealf(a[1]), 6.0f, 1.0e-5f, "claqge row a10 real");
        ASSERT_EQ_FLT(cimagf(a[1]), 6.0f, 1.0e-5f, "claqge row a10 imag");
        ASSERT_EQ_FLT(crealf(a[3]), 12.0f, 1.0e-5f, "claqge row a11 real");
        ASSERT_EQ_FLT(cimagf(a[3]), 12.0f, 1.0e-5f, "claqge row a11 imag");
    }

    TEST_CASE("Column equilibration only");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        float _Complex a[4] = {1.0f + 1.0f * _Complex_I, 2.0f + 2.0f * _Complex_I, 3.0f + 3.0f * _Complex_I,
                               4.0f + 4.0f * _Complex_I};
        float r[2] = {2.0f, 3.0f};
        float c[2] = {5.0f, 7.0f};
        float rowcnd = 1.0f;
        float colcnd = 0.05f;
        float amax = 4.0f;
        char equed = '?';

        claqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('C', equed, "claqge col equed");
        ASSERT_EQ_FLT(crealf(a[2]), 21.0f, 1.0e-5f, "claqge col a01 real");
        ASSERT_EQ_FLT(cimagf(a[2]), 21.0f, 1.0e-5f, "claqge col a01 imag");
        ASSERT_EQ_FLT(crealf(a[3]), 28.0f, 1.0e-5f, "claqge col a11 real");
        ASSERT_EQ_FLT(cimagf(a[3]), 28.0f, 1.0e-5f, "claqge col a11 imag");
    }

    TEST_CASE("Row and column equilibration");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        float _Complex a[4] = {1.0f + 1.0f * _Complex_I, 2.0f + 2.0f * _Complex_I, 3.0f + 3.0f * _Complex_I,
                               4.0f + 4.0f * _Complex_I};
        float r[2] = {2.0f, 3.0f};
        float c[2] = {5.0f, 7.0f};
        float rowcnd = 0.05f;
        float colcnd = 0.05f;
        float amax = 4.0f;
        char equed = '?';

        claqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('B', equed, "claqge both equed");
        ASSERT_EQ_FLT(crealf(a[0]), 10.0f, 1.0e-5f, "claqge both a00 real");
        ASSERT_EQ_FLT(cimagf(a[0]), 10.0f, 1.0e-5f, "claqge both a00 imag");
        ASSERT_EQ_FLT(crealf(a[3]), 84.0f, 1.0e-5f, "claqge both a11 real");
        ASSERT_EQ_FLT(cimagf(a[3]), 84.0f, 1.0e-5f, "claqge both a11 imag");
    }

    TEST_CASE("Amax outside safe range forces row equilibration");
    {
        int m = 2;
        int n = 1;
        int lda = 2;
        float _Complex a[2] = {4.0f + 5.0f * _Complex_I, 6.0f + 7.0f * _Complex_I};
        float r[2] = {2.0f, 4.0f};
        float c[1] = {3.0f};
        float rowcnd = 1.0f;
        float colcnd = 1.0f;
        float amax = 0.0f;
        char equed = '?';

        claqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('R', equed, "claqge amax equed");
        ASSERT_EQ_FLT(crealf(a[0]), 8.0f, 1.0e-5f, "claqge amax a0 real");
        ASSERT_EQ_FLT(cimagf(a[0]), 10.0f, 1.0e-5f, "claqge amax a0 imag");
        ASSERT_EQ_FLT(crealf(a[1]), 24.0f, 1.0e-5f, "claqge amax a1 real");
        ASSERT_EQ_FLT(cimagf(a[1]), 28.0f, 1.0e-5f, "claqge amax a1 imag");
    }

    TEST_CASE("Quick return leaves output unchanged");
    {
        int m = 0;
        int n = 0;
        float _Complex a[1] = {9.0f + 3.0f * _Complex_I};
        int lda = 1;
        float r[1] = {2.0f};
        float c[1] = {3.0f};
        float rowcnd = 0.01f;
        float colcnd = 0.01f;
        float amax = 9.0f;
        char equed = '?';

        claqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "claqge quick return equed");
        ASSERT_EQ_FLT(crealf(a[0]), 9.0f, 1.0e-5f, "claqge quick return real");
        ASSERT_EQ_FLT(cimagf(a[0]), 3.0f, 1.0e-5f, "claqge quick return imag");
    }
}

int main(void) {
    srand(42);
    test_claqge_basic();
    print_test_summary("claqge_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
