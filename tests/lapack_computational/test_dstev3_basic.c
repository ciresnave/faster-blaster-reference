/* Test for dstev3_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dstev3_(const int *n, double *d, double *e, double *w, double *z, const int *ldz, int *info);

static void test_dstev3_basic(void) {
    TEST_SUITE("dstev3_ basic");

    TEST_CASE("invalid parameters report the documented argument index");
    {
        int n = -1;
        double d[1] = {3.0};
        double e[1] = {4.0};
        double w[1] = {5.0};
        double z[1] = {6.0};
        int ldz = 0;
        int info = 0;

        dstev3_(&n, d, e, w, z, &ldz, &info);
        ASSERT_EQ_INT(-1, info, "dstev3_ negative n info");

        n = 2;
        ldz = 1;
        info = 0;
        dstev3_(&n, d, e, w, z, &ldz, &info);
        ASSERT_EQ_INT(-5, info, "dstev3_ short ldz info");
    }

    TEST_CASE("zero-size input succeeds without touching outputs");
    {
        int n = 0;
        double d[1] = {3.0};
        double e[1] = {4.0};
        double w[1] = {5.0};
        double z[1] = {6.0};
        int ldz = 0;
        int info = -1;

        dstev3_(&n, d, e, w, z, &ldz, &info);
        ASSERT_EQ_INT(0, info, "dstev3_ zero-size info");
        ASSERT_EQ_DBL(5.0, w[0], 0.0, "dstev3_ zero-size preserves w");
        ASSERT_EQ_DBL(6.0, z[0], 0.0, "dstev3_ zero-size preserves z");
    }

    TEST_CASE("valid input sorts diagonal entries and initializes identity eigenvectors");
    {
        int n = 3;
        double d[3] = {3.0, 1.0, 2.0};
        double e[2] = {99.0, -99.0};
        double w[3] = {-1.0, -1.0, -1.0};
        double z[9] = {-1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0};
        int ldz = 3;
        int info = -1;

        dstev3_(&n, d, e, w, z, &ldz, &info);

        ASSERT_EQ_INT(0, info, "dstev3_ valid info");
        ASSERT_EQ_DBL(1.0, w[0], 0.0, "dstev3_ valid w[0]");
        ASSERT_EQ_DBL(2.0, w[1], 0.0, "dstev3_ valid w[1]");
        ASSERT_EQ_DBL(3.0, w[2], 0.0, "dstev3_ valid w[2]");
        ASSERT_EQ_DBL(1.0, z[0], 0.0, "dstev3_ valid z(0,0)");
        ASSERT_EQ_DBL(0.0, z[1], 0.0, "dstev3_ valid z(1,0)");
        ASSERT_EQ_DBL(0.0, z[2], 0.0, "dstev3_ valid z(2,0)");
        ASSERT_EQ_DBL(0.0, z[3], 0.0, "dstev3_ valid z(0,1)");
        ASSERT_EQ_DBL(1.0, z[4], 0.0, "dstev3_ valid z(1,1)");
        ASSERT_EQ_DBL(0.0, z[5], 0.0, "dstev3_ valid z(2,1)");
        ASSERT_EQ_DBL(0.0, z[6], 0.0, "dstev3_ valid z(0,2)");
        ASSERT_EQ_DBL(0.0, z[7], 0.0, "dstev3_ valid z(1,2)");
        ASSERT_EQ_DBL(1.0, z[8], 0.0, "dstev3_ valid z(2,2)");
        ASSERT_EQ_DBL(99.0, e[0], 0.0, "dstev3_ valid preserves e[0]");
        ASSERT_EQ_DBL(-99.0, e[1], 0.0, "dstev3_ valid preserves e[1]");
    }
}

int main(void) {
    srand(42);
    test_dstev3_basic();
    print_test_summary("dstev3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
