/* Focused tests for claqgb_ */
#include "../test_common.h"
#include <stdio.h>

extern void claqgb_(int *m, int *n, int *kl, int *ku, float _Complex *ab, int *ldab, float *r, float *c, float *rowcnd, float *colcnd, float *amax, char *equed);

static void init_claqgb_band(float _Complex *ab) {
    ab[0] = 99.0F + (1.0F * _Complex_I);
    ab[1] = 1.0F + (1.0F * _Complex_I);
    ab[2] = 4.0F + (4.0F * _Complex_I);
    ab[3] = 2.0F + (2.0F * _Complex_I);
    ab[4] = 5.0F + (5.0F * _Complex_I);
    ab[5] = 7.0F + (7.0F * _Complex_I);
    ab[6] = 3.0F + (3.0F * _Complex_I);
    ab[7] = 6.0F + (6.0F * _Complex_I);
    ab[8] = 88.0F + (2.0F * _Complex_I);
}

static void test_claqgb_basic(void) {
    TEST_SUITE("claqgb_ basic");
    TEST_CASE("No equilibration leaves band storage unchanged");
    {
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        float _Complex ab[9];
        float r[3] = {2.0F, 3.0F, 4.0F};
        float c[3] = {5.0F, 6.0F, 7.0F};
        float rowcnd = 0.5F;
        float colcnd = 0.5F;
        float amax = 7.0F;
        char equed = '?';

        init_claqgb_band(ab);
        claqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "claqgb equed no-op");
        ASSERT_EQ_FLT(crealf(ab[1]), 1.0F, 1.0e-5F, "claqgb no-op a00 real");
        ASSERT_EQ_FLT(cimagf(ab[7]), 6.0F, 1.0e-5F, "claqgb no-op a22 imag");
    }
    TEST_CASE("Row equilibration scales each stored band entry by its row factor");
    {
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        float _Complex ab[9];
        float r[3] = {2.0F, 3.0F, 4.0F};
        float c[3] = {5.0F, 6.0F, 7.0F};
        float rowcnd = 0.05F;
        float colcnd = 1.0F;
        float amax = 7.0F;
        char equed = '?';

        init_claqgb_band(ab);
        claqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('R', equed, "claqgb row equed");
        ASSERT_EQ_FLT(crealf(ab[2]), 12.0F, 1.0e-5F, "claqgb row a10 real");
        ASSERT_EQ_FLT(cimagf(ab[2]), 12.0F, 1.0e-5F, "claqgb row a10 imag");
        ASSERT_EQ_FLT(crealf(ab[7]), 24.0F, 1.0e-5F, "claqgb row a22 real");
        ASSERT_EQ_FLT(cimagf(ab[7]), 24.0F, 1.0e-5F, "claqgb row a22 imag");
    }
    TEST_CASE("Column equilibration scales each stored band entry by its column factor");
    {
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        float _Complex ab[9];
        float r[3] = {2.0F, 3.0F, 4.0F};
        float c[3] = {5.0F, 6.0F, 7.0F};
        float rowcnd = 1.0F;
        float colcnd = 0.05F;
        float amax = 7.0F;
        char equed = '?';

        init_claqgb_band(ab);
        claqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('C', equed, "claqgb col equed");
        ASSERT_EQ_FLT(crealf(ab[3]), 12.0F, 1.0e-5F, "claqgb col a01 real");
        ASSERT_EQ_FLT(cimagf(ab[3]), 12.0F, 1.0e-5F, "claqgb col a01 imag");
        ASSERT_EQ_FLT(crealf(ab[7]), 42.0F, 1.0e-5F, "claqgb col a22 real");
        ASSERT_EQ_FLT(cimagf(ab[7]), 42.0F, 1.0e-5F, "claqgb col a22 imag");
    }
    TEST_CASE("Row and column equilibration scales each stored band entry by both factors");
    {
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        float _Complex ab[9];
        float r[3] = {2.0F, 3.0F, 4.0F};
        float c[3] = {5.0F, 6.0F, 7.0F};
        float rowcnd = 0.05F;
        float colcnd = 0.05F;
        float amax = 7.0F;
        char equed = '?';

        init_claqgb_band(ab);
        claqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('B', equed, "claqgb both equed");
        ASSERT_EQ_FLT(crealf(ab[1]), 10.0F, 1.0e-5F, "claqgb both a00 real");
        ASSERT_EQ_FLT(cimagf(ab[1]), 10.0F, 1.0e-5F, "claqgb both a00 imag");
        ASSERT_EQ_FLT(crealf(ab[7]), 168.0F, 1.0e-5F, "claqgb both a22 real");
        ASSERT_EQ_FLT(cimagf(ab[7]), 168.0F, 1.0e-5F, "claqgb both a22 imag");
    }
    TEST_CASE("Amax outside safe range forces row equilibration");
    {
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        float _Complex ab[9];
        float r[3] = {2.0F, 3.0F, 4.0F};
        float c[3] = {5.0F, 6.0F, 7.0F};
        float rowcnd = 1.0F;
        float colcnd = 1.0F;
        float amax = 0.0F;
        char equed = '?';

        init_claqgb_band(ab);
        claqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('R', equed, "claqgb amax equed");
        ASSERT_EQ_FLT(crealf(ab[7]), 24.0F, 1.0e-5F, "claqgb amax a22 real");
        ASSERT_EQ_FLT(cimagf(ab[7]), 24.0F, 1.0e-5F, "claqgb amax a22 imag");
    }
    TEST_CASE("Quick return leaves output unchanged");
    {
        int m = 0;
        int n = 0;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        float _Complex ab[1] = {9.0F + (3.0F * _Complex_I)};
        float r[1] = {2.0F};
        float c[1] = {3.0F};
        float rowcnd = 0.01F;
        float colcnd = 0.01F;
        float amax = 9.0F;
        char equed = '?';

        claqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "claqgb quick return equed");
        ASSERT_EQ_FLT(crealf(ab[0]), 9.0F, 1.0e-5F, "claqgb quick return real");
        ASSERT_EQ_FLT(cimagf(ab[0]), 3.0F, 1.0e-5F, "claqgb quick return imag");
    }
}

int main(void) {
    srand(42);
    test_claqgb_basic();
    print_test_summary("claqgb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
