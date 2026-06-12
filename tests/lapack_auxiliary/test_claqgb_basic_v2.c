/* Additional deterministic tests for claqgb_. */
#include "../test_common.h"

extern void claqgb_(int *m, int *n, int *kl, int *ku, float _Complex *ab, int *ldab, float *r, float *c,
                    float *rowcnd, float *colcnd, float *amax, char *equed);

static void test_claqgb_active_subset_nonunit_layout(void) {
    TEST_SUITE("claqgb_ v2");
    TEST_CASE("Scales only the active subset in a non-unit stride layout");
    {
        int m = 3;
        int n = 2;
        int kl = 1;
        int ku = 1;
        int ldab = 5;
        float _Complex ab[15] = {
            (900.0F + (900.0F * _Complex_I)), (1.0F + (1.0F * _Complex_I)), (4.0F + (4.0F * _Complex_I)),
            (901.0F + (901.0F * _Complex_I)), (902.0F + (902.0F * _Complex_I)), (2.0F + (2.0F * _Complex_I)),
            (5.0F + (5.0F * _Complex_I)), (7.0F + (7.0F * _Complex_I)), (903.0F + (903.0F * _Complex_I)),
            (904.0F + (904.0F * _Complex_I)), (200.0F + (200.0F * _Complex_I)), (201.0F + (201.0F * _Complex_I)),
            (202.0F + (202.0F * _Complex_I)), (203.0F + (203.0F * _Complex_I)), (204.0F + (204.0F * _Complex_I)),
        };
        float r[3] = {2.0F, 3.0F, 4.0F};
        float c[2] = {5.0F, 7.0F};
        float rowcnd = 0.05F;
        float colcnd = 0.05F;
        float amax = 7.0F;
        char equed = '?';

        claqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('B', equed, "claqgb_ scales the active band subset");
        ASSERT_EQ_FLT(10.0F, crealf(ab[1]), 1.0e-5F, "claqgb_ scales the first active real entry");
        ASSERT_EQ_FLT(10.0F, cimagf(ab[1]), 1.0e-5F, "claqgb_ scales the first active imaginary entry");
        ASSERT_EQ_FLT(60.0F, crealf(ab[2]), 1.0e-5F, "claqgb_ scales the lower real entry in the subset");
        ASSERT_EQ_FLT(60.0F, cimagf(ab[2]), 1.0e-5F, "claqgb_ scales the lower imaginary entry in the subset");
        ASSERT_EQ_FLT(28.0F, crealf(ab[5]), 1.0e-5F, "claqgb_ scales the upper real entry in the second active column");
        ASSERT_EQ_FLT(28.0F, cimagf(ab[5]), 1.0e-5F, "claqgb_ scales the upper imaginary entry in the second active column");
        ASSERT_EQ_FLT(196.0F, crealf(ab[7]), 1.0e-5F, "claqgb_ scales the final active real entry");
        ASSERT_EQ_FLT(196.0F, cimagf(ab[7]), 1.0e-5F, "claqgb_ scales the final active imaginary entry");
        ASSERT_EQ_FLT(900.0F, crealf(ab[0]), 0.0F, "claqgb_ leaves padded band rows real parts untouched");
        ASSERT_EQ_FLT(900.0F, cimagf(ab[0]), 0.0F, "claqgb_ leaves padded band rows imaginary parts untouched");
        ASSERT_EQ_FLT(200.0F, crealf(ab[10]), 0.0F, "claqgb_ leaves trailing subset columns real parts untouched");
        ASSERT_EQ_FLT(200.0F, cimagf(ab[10]), 0.0F, "claqgb_ leaves trailing subset columns imaginary parts untouched");
    }
}

static void test_claqgb_detects_small_ldab_nonunit_layout(void) {
    TEST_CASE("Detects a non-unit stride layout with ldab smaller than kl + ku + 1 and leaves the band storage unchanged");
    {
        int m = 3;
        int n = 2;
        int kl = 1;
        int ku = 1;
        int ldab = 2;
        float _Complex ab[6] = {
            (1.0F + (1.0F * _Complex_I)),
            (4.0F + (4.0F * _Complex_I)),
            (2.0F + (2.0F * _Complex_I)),
            (5.0F + (5.0F * _Complex_I)),
            (7.0F + (7.0F * _Complex_I)),
            (6.0F + (6.0F * _Complex_I)),
        };
        float r[3] = {2.0F, 3.0F, 4.0F};
        float c[2] = {5.0F, 7.0F};
        float rowcnd = 0.05F;
        float colcnd = 0.05F;
        float amax = 7.0F;
        char equed = '?';

        claqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "claqgb_ detects invalid ldab before scaling");
        ASSERT_EQ_FLT(1.0F, crealf(ab[0]), 0.0F, "claqgb_ leaves the first invalid-layout real part untouched");
        ASSERT_EQ_FLT(1.0F, cimagf(ab[0]), 0.0F, "claqgb_ leaves the first invalid-layout imaginary part untouched");
        ASSERT_EQ_FLT(6.0F, crealf(ab[5]), 0.0F, "claqgb_ leaves the last invalid-layout real part untouched");
        ASSERT_EQ_FLT(6.0F, cimagf(ab[5]), 0.0F, "claqgb_ leaves the last invalid-layout imaginary part untouched");
    }
}

int main(void) {
    srand(42);
    test_claqgb_active_subset_nonunit_layout();
    test_claqgb_detects_small_ldab_nonunit_layout();
    print_test_summary("claqgb_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}