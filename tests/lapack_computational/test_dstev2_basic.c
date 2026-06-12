/* Test for dstev2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dstev2_(const double *a, const double *b, const double *c, double *w1, double *w2, double *cs1, double *sn1, int *info);

static void test_dstev2_basic(void) {
    TEST_SUITE("dstev2_ basic");

    TEST_CASE("zero matrix returns repeated zero eigenvalues and unit axis vector");
    {
        double a = 0.0;
        double b = 0.0;
        double c = 0.0;
        double w1 = -1.0;
        double w2 = -1.0;
        double cs1 = -1.0;
        double sn1 = -1.0;
        int info = -1;

        dstev2_(&a, &b, &c, &w1, &w2, &cs1, &sn1, &info);

        ASSERT_EQ_INT(0, info, "dstev2_ zero info");
        ASSERT_EQ_DBL(0.0, w1, 0.0, "dstev2_ zero w1");
        ASSERT_EQ_DBL(0.0, w2, 0.0, "dstev2_ zero w2");
        ASSERT_EQ_DBL(1.0, cs1, 0.0, "dstev2_ zero cs1");
        ASSERT_EQ_DBL(0.0, sn1, 0.0, "dstev2_ zero sn1");
    }

    TEST_CASE("diagonal matrix orders eigenvalues descending and uses direct denominator branch");
    {
        double a = 1.0;
        double b = 0.0;
        double c = 4.0;
        double w1 = -1.0;
        double w2 = -1.0;
        double cs1 = 0.0;
        double sn1 = 1.0;
        int info = -1;

        dstev2_(&a, &b, &c, &w1, &w2, &cs1, &sn1, &info);

        ASSERT_EQ_INT(0, info, "dstev2_ diagonal info");
        ASSERT_EQ_DBL(4.0, w1, 1.0e-12, "dstev2_ diagonal w1");
        ASSERT_EQ_DBL(1.0, w2, 1.0e-12, "dstev2_ diagonal w2");
        ASSERT_EQ_DBL(-1.0, cs1, 1.0e-12, "dstev2_ diagonal cs1");
        ASSERT_EQ_DBL(0.0, sn1, 1.0e-12, "dstev2_ diagonal sn1");
    }

    TEST_CASE("off-diagonal matrix computes tridiagonal eigenpair rotation");
    {
        double a = 2.0;
        double b = 1.0;
        double c = 2.0;
        double w1 = -1.0;
        double w2 = -1.0;
        double cs1 = 0.0;
        double sn1 = 0.0;
        int info = -1;

        dstev2_(&a, &b, &c, &w1, &w2, &cs1, &sn1, &info);

        ASSERT_EQ_INT(0, info, "dstev2_ offdiag info");
        ASSERT_EQ_DBL(3.0, w1, 1.0e-12, "dstev2_ offdiag w1");
        ASSERT_EQ_DBL(1.0, w2, 1.0e-12, "dstev2_ offdiag w2");
        ASSERT_EQ_DBL(-0.7071067811865475, cs1, 1.0e-12, "dstev2_ offdiag cs1");
        ASSERT_EQ_DBL(0.7071067811865475, sn1, 1.0e-12, "dstev2_ offdiag sn1");
    }
}

int main(void) {
    srand(42);
    test_dstev2_basic();
    print_test_summary("dstev2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
