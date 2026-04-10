/* Focused tests for slaqgb_ */
#include "../test_common.h"
#include <stdio.h>

extern void slaqgb_(int *m, int *n, int *kl, int *ku, float *ab, int *ldab, float *r, float *c, float *rowcnd, float *colcnd, float *amax, char *equed);

static void init_slaqgb_band(float *ab) {
    ab[0] = 99.0F;
    ab[1] = 1.0F;
    ab[2] = 4.0F;
    ab[3] = 2.0F;
    ab[4] = 5.0F;
    ab[5] = 7.0F;
    ab[6] = 3.0F;
    ab[7] = 6.0F;
    ab[8] = 88.0F;
}

static void test_slaqgb_basic(void) {
    TEST_SUITE("slaqgb_ basic");
    TEST_CASE("No equilibration leaves band storage unchanged");
    {
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        float ab[9];
        float r[3] = {2.0F, 3.0F, 4.0F};
        float c[3] = {5.0F, 6.0F, 7.0F};
        float rowcnd = 0.5F;
        float colcnd = 0.5F;
        float amax = 7.0F;
        char equed = '?';

        init_slaqgb_band(ab);
        slaqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "slaqgb equed no-op");
        ASSERT_EQ_FLT(ab[0], 99.0F, 1.0e-5F, "slaqgb no-op sentinel 0");
        ASSERT_EQ_FLT(ab[4], 5.0F, 1.0e-5F, "slaqgb no-op center");
        ASSERT_EQ_FLT(ab[8], 88.0F, 1.0e-5F, "slaqgb no-op sentinel 8");
    }
    TEST_CASE("Row equilibration scales each stored band entry by its row factor");
    {
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        float ab[9];
        float r[3] = {2.0F, 3.0F, 4.0F};
        float c[3] = {5.0F, 6.0F, 7.0F};
        float rowcnd = 0.05F;
        float colcnd = 1.0F;
        float amax = 7.0F;
        char equed = '?';

        init_slaqgb_band(ab);
        slaqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('R', equed, "slaqgb row equed");
        ASSERT_EQ_FLT(ab[1], 2.0F, 1.0e-5F, "slaqgb row a00");
        ASSERT_EQ_FLT(ab[2], 12.0F, 1.0e-5F, "slaqgb row a10");
        ASSERT_EQ_FLT(ab[3], 4.0F, 1.0e-5F, "slaqgb row a01");
        ASSERT_EQ_FLT(ab[4], 15.0F, 1.0e-5F, "slaqgb row a11");
        ASSERT_EQ_FLT(ab[5], 28.0F, 1.0e-5F, "slaqgb row a21");
        ASSERT_EQ_FLT(ab[6], 9.0F, 1.0e-5F, "slaqgb row a12");
        ASSERT_EQ_FLT(ab[7], 24.0F, 1.0e-5F, "slaqgb row a22");
    }
    TEST_CASE("Column equilibration scales each stored band entry by its column factor");
    {
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        float ab[9];
        float r[3] = {2.0F, 3.0F, 4.0F};
        float c[3] = {5.0F, 6.0F, 7.0F};
        float rowcnd = 1.0F;
        float colcnd = 0.05F;
        float amax = 7.0F;
        char equed = '?';

        init_slaqgb_band(ab);
        slaqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('C', equed, "slaqgb col equed");
        ASSERT_EQ_FLT(ab[1], 5.0F, 1.0e-5F, "slaqgb col a00");
        ASSERT_EQ_FLT(ab[2], 20.0F, 1.0e-5F, "slaqgb col a10");
        ASSERT_EQ_FLT(ab[3], 12.0F, 1.0e-5F, "slaqgb col a01");
        ASSERT_EQ_FLT(ab[4], 30.0F, 1.0e-5F, "slaqgb col a11");
        ASSERT_EQ_FLT(ab[5], 42.0F, 1.0e-5F, "slaqgb col a21");
        ASSERT_EQ_FLT(ab[6], 21.0F, 1.0e-5F, "slaqgb col a12");
        ASSERT_EQ_FLT(ab[7], 42.0F, 1.0e-5F, "slaqgb col a22");
    }
    TEST_CASE("Row and column equilibration scales each stored band entry by both factors");
    {
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        float ab[9];
        float r[3] = {2.0F, 3.0F, 4.0F};
        float c[3] = {5.0F, 6.0F, 7.0F};
        float rowcnd = 0.05F;
        float colcnd = 0.05F;
        float amax = 7.0F;
        char equed = '?';

        init_slaqgb_band(ab);
        slaqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('B', equed, "slaqgb both equed");
        ASSERT_EQ_FLT(ab[1], 10.0F, 1.0e-5F, "slaqgb both a00");
        ASSERT_EQ_FLT(ab[2], 60.0F, 1.0e-5F, "slaqgb both a10");
        ASSERT_EQ_FLT(ab[3], 24.0F, 1.0e-5F, "slaqgb both a01");
        ASSERT_EQ_FLT(ab[4], 90.0F, 1.0e-5F, "slaqgb both a11");
        ASSERT_EQ_FLT(ab[5], 168.0F, 1.0e-5F, "slaqgb both a21");
        ASSERT_EQ_FLT(ab[6], 63.0F, 1.0e-5F, "slaqgb both a12");
        ASSERT_EQ_FLT(ab[7], 168.0F, 1.0e-5F, "slaqgb both a22");
    }
    TEST_CASE("Amax outside safe range forces row equilibration");
    {
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        float ab[9];
        float r[3] = {2.0F, 3.0F, 4.0F};
        float c[3] = {5.0F, 6.0F, 7.0F};
        float rowcnd = 1.0F;
        float colcnd = 1.0F;
        float amax = 0.0F;
        char equed = '?';

        init_slaqgb_band(ab);
        slaqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('R', equed, "slaqgb amax equed");
        ASSERT_EQ_FLT(ab[1], 2.0F, 1.0e-5F, "slaqgb amax a00");
        ASSERT_EQ_FLT(ab[7], 24.0F, 1.0e-5F, "slaqgb amax a22");
    }
    TEST_CASE("Quick return leaves output unchanged");
    {
        int m = 0;
        int n = 0;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        float ab[1] = {9.0F};
        float r[1] = {2.0F};
        float c[1] = {3.0F};
        float rowcnd = 0.01F;
        float colcnd = 0.01F;
        float amax = 9.0F;
        char equed = '?';

        slaqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "slaqgb quick return equed");
        ASSERT_EQ_FLT(ab[0], 9.0F, 1.0e-5F, "slaqgb quick return value");
    }
}

int main(void) {
    srand(42);
    test_slaqgb_basic();
    print_test_summary("slaqgb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
