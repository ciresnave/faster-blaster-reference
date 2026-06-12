/* Test for dtorhr_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dtorhr_(int *m, int *n, double *a, int *lda, double *tau, double *d, double *s, double *c, double *work, int *info);

static void test_dtorhr_basic(void) {
    TEST_SUITE("dtorhr_ basic");

    TEST_CASE("invalid parameters report the documented argument index");
    {
        int m = -1;
        int n = 0;
        double a[1] = {1.0};
        int lda = 1;
        double tau[1] = {2.0};
        double d[1] = {3.0};
        double s[1] = {4.0};
        double c[1] = {5.0};
        double work[1] = {6.0};
        int info = 0;

        dtorhr_(&m, &n, a, &lda, tau, d, s, c, work, &info);
        ASSERT_EQ_INT(-1, info, "dtorhr_ negative m info");

        m = 2;
        n = 3;
        info = 0;
        dtorhr_(&m, &n, a, &lda, tau, d, s, c, work, &info);
        ASSERT_EQ_INT(-2, info, "dtorhr_ n greater than m info");

        n = 2;
        lda = 1;
        info = 0;
        dtorhr_(&m, &n, a, &lda, tau, d, s, c, work, &info);
        ASSERT_EQ_INT(-4, info, "dtorhr_ short lda info");
    }

    TEST_CASE("zero-size input succeeds without touching outputs");
    {
        int m = 0;
        int n = 0;
        double a[1] = {1.0};
        int lda = 0;
        double tau[2] = {7.0, 8.0};
        double d[1] = {3.0};
        double s[1] = {4.0};
        double c[1] = {5.0};
        double work[1] = {6.0};
        int info = -1;

        dtorhr_(&m, &n, a, &lda, tau, d, s, c, work, &info);
        ASSERT_EQ_INT(0, info, "dtorhr_ zero-size info");
        ASSERT_EQ_DBL(7.0, tau[0], 0.0, "dtorhr_ zero-size preserves tau[0]");
        ASSERT_EQ_DBL(8.0, tau[1], 0.0, "dtorhr_ zero-size preserves tau[1]");
    }

    TEST_CASE("valid input zeroes only the active tau prefix");
    {
        int m = 4;
        int n = 2;
        double a[16] = {0.0};
        int lda = 4;
        double tau[4] = {1.0, 2.0, 3.0, 4.0};
        double d[2] = {5.0, 6.0};
        double s[2] = {7.0, 8.0};
        double c[2] = {9.0, 10.0};
        double work[2] = {11.0, 12.0};
        int info = -1;

        dtorhr_(&m, &n, a, &lda, tau, d, s, c, work, &info);

        ASSERT_EQ_INT(0, info, "dtorhr_ valid info");
        ASSERT_EQ_DBL(0.0, tau[0], 0.0, "dtorhr_ valid tau[0]");
        ASSERT_EQ_DBL(0.0, tau[1], 0.0, "dtorhr_ valid tau[1]");
        ASSERT_EQ_DBL(3.0, tau[2], 0.0, "dtorhr_ valid preserves tau[2]");
        ASSERT_EQ_DBL(4.0, tau[3], 0.0, "dtorhr_ valid preserves tau[3]");
        ASSERT_EQ_DBL(5.0, d[0], 0.0, "dtorhr_ valid preserves d");
        ASSERT_EQ_DBL(7.0, s[0], 0.0, "dtorhr_ valid preserves s");
        ASSERT_EQ_DBL(9.0, c[0], 0.0, "dtorhr_ valid preserves c");
        ASSERT_EQ_DBL(11.0, work[0], 0.0, "dtorhr_ valid preserves work");
    }
}

int main(void) {
    srand(42);
    test_dtorhr_basic();
    print_test_summary("dtorhr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
