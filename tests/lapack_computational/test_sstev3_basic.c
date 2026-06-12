/* Test for sstev3_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sstev3_(const int *n, float *d, float *e, float *w, float *z, const int *ldz, int *info);

static void test_sstev3_basic(void) {
    TEST_SUITE("sstev3_ basic");

    TEST_CASE("invalid parameters report the documented argument index");
    {
        int n = -1;
        float d[1] = {3.0F};
        float e[1] = {4.0F};
        float w[1] = {5.0F};
        float z[1] = {6.0F};
        int ldz = 0;
        int info = 0;

        sstev3_(&n, d, e, w, z, &ldz, &info);
        ASSERT_EQ_INT(-1, info, "sstev3_ negative n info");

        n = 2;
        ldz = 1;
        info = 0;
        sstev3_(&n, d, e, w, z, &ldz, &info);
        ASSERT_EQ_INT(-5, info, "sstev3_ short ldz info");
    }

    TEST_CASE("zero-size input succeeds without touching outputs");
    {
        int n = 0;
        float d[1] = {3.0F};
        float e[1] = {4.0F};
        float w[1] = {5.0F};
        float z[1] = {6.0F};
        int ldz = 0;
        int info = -1;

        sstev3_(&n, d, e, w, z, &ldz, &info);
        ASSERT_EQ_INT(0, info, "sstev3_ zero-size info");
        ASSERT_EQ_FLT(5.0F, w[0], 0.0F, "sstev3_ zero-size preserves w");
        ASSERT_EQ_FLT(6.0F, z[0], 0.0F, "sstev3_ zero-size preserves z");
    }

    TEST_CASE("valid input sorts diagonal entries and initializes identity eigenvectors");
    {
        int n = 3;
        float d[3] = {3.0F, 1.0F, 2.0F};
        float e[2] = {99.0F, -99.0F};
        float w[3] = {-1.0F, -1.0F, -1.0F};
        float z[9] = {-1.0F, -1.0F, -1.0F, -1.0F, -1.0F, -1.0F, -1.0F, -1.0F, -1.0F};
        int ldz = 3;
        int info = -1;

        sstev3_(&n, d, e, w, z, &ldz, &info);

        ASSERT_EQ_INT(0, info, "sstev3_ valid info");
        ASSERT_EQ_FLT(1.0F, w[0], 0.0F, "sstev3_ valid w[0]");
        ASSERT_EQ_FLT(2.0F, w[1], 0.0F, "sstev3_ valid w[1]");
        ASSERT_EQ_FLT(3.0F, w[2], 0.0F, "sstev3_ valid w[2]");
        ASSERT_EQ_FLT(1.0F, z[0], 0.0F, "sstev3_ valid z(0,0)");
        ASSERT_EQ_FLT(0.0F, z[1], 0.0F, "sstev3_ valid z(1,0)");
        ASSERT_EQ_FLT(0.0F, z[2], 0.0F, "sstev3_ valid z(2,0)");
        ASSERT_EQ_FLT(0.0F, z[3], 0.0F, "sstev3_ valid z(0,1)");
        ASSERT_EQ_FLT(1.0F, z[4], 0.0F, "sstev3_ valid z(1,1)");
        ASSERT_EQ_FLT(0.0F, z[5], 0.0F, "sstev3_ valid z(2,1)");
        ASSERT_EQ_FLT(0.0F, z[6], 0.0F, "sstev3_ valid z(0,2)");
        ASSERT_EQ_FLT(0.0F, z[7], 0.0F, "sstev3_ valid z(1,2)");
        ASSERT_EQ_FLT(1.0F, z[8], 0.0F, "sstev3_ valid z(2,2)");
        ASSERT_EQ_FLT(99.0F, e[0], 0.0F, "sstev3_ valid preserves e[0]");
        ASSERT_EQ_FLT(-99.0F, e[1], 0.0F, "sstev3_ valid preserves e[1]");
    }
}

int main(void) {
    srand(42);
    test_sstev3_basic();
    print_test_summary("sstev3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
