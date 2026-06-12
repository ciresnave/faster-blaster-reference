/* Additional deterministic tests for zlaqge_. */
#include "../test_common.h"

extern void zlaqge_(int *m, int *n, double _Complex *a, int *lda, double *r, double *c, double *rowcnd,
                    double *colcnd, double *amax, char *equed);

static void test_zlaqge_active_subset_nonunit_layout(void) {
    TEST_SUITE("zlaqge_ v2");
    TEST_CASE("Scales only the active subset in a non-unit stride layout");
    {
        int m = 2;
        int n = 2;
        int lda = 4;
        double _Complex a[12] = {
            (1.0 + (1.0 * _Complex_I)), (2.0 + (2.0 * _Complex_I)), (101.0 + (101.0 * _Complex_I)),
            (102.0 + (102.0 * _Complex_I)), (3.0 + (3.0 * _Complex_I)), (4.0 + (4.0 * _Complex_I)),
            (103.0 + (103.0 * _Complex_I)), (104.0 + (104.0 * _Complex_I)), (201.0 + (201.0 * _Complex_I)),
            (202.0 + (202.0 * _Complex_I)), (203.0 + (203.0 * _Complex_I)), (204.0 + (204.0 * _Complex_I)),
        };
        double r[2] = {2.0, 3.0};
        double c[2] = {5.0, 7.0};
        double rowcnd = 0.05;
        double colcnd = 0.05;
        double amax = 4.0;
        char equed = '?';

        zlaqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('B', equed, "zlaqge_ scales the active subset");
        ASSERT_EQ_DBL(10.0, creal(a[0]), 1.0e-12, "zlaqge_ scales the first active real entry");
        ASSERT_EQ_DBL(10.0, cimag(a[0]), 1.0e-12, "zlaqge_ scales the first active imaginary entry");
        ASSERT_EQ_DBL(30.0, creal(a[1]), 1.0e-12, "zlaqge_ scales the second active row real entry");
        ASSERT_EQ_DBL(30.0, cimag(a[1]), 1.0e-12, "zlaqge_ scales the second active row imaginary entry");
        ASSERT_EQ_DBL(42.0, creal(a[4]), 1.0e-12, "zlaqge_ scales the second active column real entry");
        ASSERT_EQ_DBL(42.0, cimag(a[4]), 1.0e-12, "zlaqge_ scales the second active column imaginary entry");
        ASSERT_EQ_DBL(84.0, creal(a[5]), 1.0e-12, "zlaqge_ scales the final active real entry");
        ASSERT_EQ_DBL(84.0, cimag(a[5]), 1.0e-12, "zlaqge_ scales the final active imaginary entry");
        ASSERT_EQ_DBL(101.0, creal(a[2]), 0.0, "zlaqge_ leaves padded subset rows real parts untouched");
        ASSERT_EQ_DBL(101.0, cimag(a[2]), 0.0, "zlaqge_ leaves padded subset rows imaginary parts untouched");
        ASSERT_EQ_DBL(201.0, creal(a[8]), 0.0, "zlaqge_ leaves trailing subset columns real parts untouched");
        ASSERT_EQ_DBL(201.0, cimag(a[8]), 0.0, "zlaqge_ leaves trailing subset columns imaginary parts untouched");
    }
}

static void test_zlaqge_detects_small_lda_nonunit_layout(void) {
    TEST_CASE("Detects a non-unit stride layout with lda smaller than m and leaves data unchanged");
    {
        int m = 2;
        int n = 2;
        int lda = 1;
        double _Complex a[4] = {
            (1.0 + (1.0 * _Complex_I)),
            (2.0 + (2.0 * _Complex_I)),
            (3.0 + (3.0 * _Complex_I)),
            (4.0 + (4.0 * _Complex_I)),
        };
        double r[2] = {2.0, 3.0};
        double c[2] = {5.0, 7.0};
        double rowcnd = 0.05;
        double colcnd = 0.05;
        double amax = 4.0;
        char equed = '?';

        zlaqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "zlaqge_ detects invalid lda before scaling");
        ASSERT_EQ_DBL(1.0, creal(a[0]), 0.0, "zlaqge_ leaves the first invalid-layout real part untouched");
        ASSERT_EQ_DBL(1.0, cimag(a[0]), 0.0, "zlaqge_ leaves the first invalid-layout imaginary part untouched");
        ASSERT_EQ_DBL(4.0, creal(a[3]), 0.0, "zlaqge_ leaves the last invalid-layout real part untouched");
        ASSERT_EQ_DBL(4.0, cimag(a[3]), 0.0, "zlaqge_ leaves the last invalid-layout imaginary part untouched");
    }
}

int main(void) {
    srand(42);
    test_zlaqge_active_subset_nonunit_layout();
    test_zlaqge_detects_small_lda_nonunit_layout();
    print_test_summary("zlaqge_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}