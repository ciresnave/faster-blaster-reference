/* Additional deterministic tests for zlaqgb_. */
#include "../test_common.h"

extern void zlaqgb_(int *m, int *n, int *kl, int *ku, double _Complex *ab, int *ldab, double *r, double *c,
                    double *rowcnd, double *colcnd, double *amax, char *equed);

static void test_zlaqgb_active_subset_nonunit_layout(void) {
    TEST_SUITE("zlaqgb_ v2");
    TEST_CASE("Scales only the active subset in a non-unit stride layout");
    {
        int m = 3;
        int n = 2;
        int kl = 1;
        int ku = 1;
        int ldab = 5;
        double _Complex ab[15] = {
            (900.0 + (900.0 * _Complex_I)), (1.0 + (1.0 * _Complex_I)), (4.0 + (4.0 * _Complex_I)),
            (901.0 + (901.0 * _Complex_I)), (902.0 + (902.0 * _Complex_I)), (2.0 + (2.0 * _Complex_I)),
            (5.0 + (5.0 * _Complex_I)), (7.0 + (7.0 * _Complex_I)), (903.0 + (903.0 * _Complex_I)),
            (904.0 + (904.0 * _Complex_I)), (200.0 + (200.0 * _Complex_I)), (201.0 + (201.0 * _Complex_I)),
            (202.0 + (202.0 * _Complex_I)), (203.0 + (203.0 * _Complex_I)), (204.0 + (204.0 * _Complex_I)),
        };
        double r[3] = {2.0, 3.0, 4.0};
        double c[2] = {5.0, 7.0};
        double rowcnd = 0.05;
        double colcnd = 0.05;
        double amax = 7.0;
        char equed = '?';

        zlaqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('B', equed, "zlaqgb_ scales the active band subset");
        ASSERT_EQ_DBL(10.0, creal(ab[1]), 1.0e-12, "zlaqgb_ scales the first active real entry");
        ASSERT_EQ_DBL(10.0, cimag(ab[1]), 1.0e-12, "zlaqgb_ scales the first active imaginary entry");
        ASSERT_EQ_DBL(60.0, creal(ab[2]), 1.0e-12, "zlaqgb_ scales the lower real entry in the subset");
        ASSERT_EQ_DBL(60.0, cimag(ab[2]), 1.0e-12, "zlaqgb_ scales the lower imaginary entry in the subset");
        ASSERT_EQ_DBL(28.0, creal(ab[5]), 1.0e-12, "zlaqgb_ scales the upper real entry in the second active column");
        ASSERT_EQ_DBL(28.0, cimag(ab[5]), 1.0e-12, "zlaqgb_ scales the upper imaginary entry in the second active column");
        ASSERT_EQ_DBL(196.0, creal(ab[7]), 1.0e-12, "zlaqgb_ scales the final active real entry");
        ASSERT_EQ_DBL(196.0, cimag(ab[7]), 1.0e-12, "zlaqgb_ scales the final active imaginary entry");
        ASSERT_EQ_DBL(900.0, creal(ab[0]), 0.0, "zlaqgb_ leaves padded band rows real parts untouched");
        ASSERT_EQ_DBL(900.0, cimag(ab[0]), 0.0, "zlaqgb_ leaves padded band rows imaginary parts untouched");
        ASSERT_EQ_DBL(200.0, creal(ab[10]), 0.0, "zlaqgb_ leaves trailing subset columns real parts untouched");
        ASSERT_EQ_DBL(200.0, cimag(ab[10]), 0.0, "zlaqgb_ leaves trailing subset columns imaginary parts untouched");
    }
}

static void test_zlaqgb_detects_small_ldab_nonunit_layout(void) {
    TEST_CASE("Detects a non-unit stride layout with ldab smaller than kl + ku + 1 and leaves the band storage unchanged");
    {
        int m = 3;
        int n = 2;
        int kl = 1;
        int ku = 1;
        int ldab = 2;
        double _Complex ab[6] = {
            (1.0 + (1.0 * _Complex_I)),
            (4.0 + (4.0 * _Complex_I)),
            (2.0 + (2.0 * _Complex_I)),
            (5.0 + (5.0 * _Complex_I)),
            (7.0 + (7.0 * _Complex_I)),
            (6.0 + (6.0 * _Complex_I)),
        };
        double r[3] = {2.0, 3.0, 4.0};
        double c[2] = {5.0, 7.0};
        double rowcnd = 0.05;
        double colcnd = 0.05;
        double amax = 7.0;
        char equed = '?';

        zlaqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "zlaqgb_ detects invalid ldab before scaling");
        ASSERT_EQ_DBL(1.0, creal(ab[0]), 0.0, "zlaqgb_ leaves the first invalid-layout real part untouched");
        ASSERT_EQ_DBL(1.0, cimag(ab[0]), 0.0, "zlaqgb_ leaves the first invalid-layout imaginary part untouched");
        ASSERT_EQ_DBL(6.0, creal(ab[5]), 0.0, "zlaqgb_ leaves the last invalid-layout real part untouched");
        ASSERT_EQ_DBL(6.0, cimag(ab[5]), 0.0, "zlaqgb_ leaves the last invalid-layout imaginary part untouched");
    }
}

int main(void) {
    srand(42);
    test_zlaqgb_active_subset_nonunit_layout();
    test_zlaqgb_detects_small_ldab_nonunit_layout();
    print_test_summary("zlaqgb_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}