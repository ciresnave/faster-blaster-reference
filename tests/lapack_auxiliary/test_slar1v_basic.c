/* Test for slar1v_ */
#include "../test_common.h"

extern void slar1v_(const int *n, const int *b1, const int *bn, const float *lamb, const float *d, const float *l,
                    const float *ld, const float *lld, const float *pivmin, const float *gaptol, float *z,
                    const int *wantnc, int *negcnt, float *ztz, float *mingma, int *r, int *isuppz, float *work);

static void test_slar1v_basic(void) {
    TEST_SUITE("slar1v_ basic");
    TEST_CASE("Invalid interval returns default outputs");
    {
        int n = 0;
        int b1 = 1;
        int bn = 0;
        float lambda = 0.0F;
        float dummy[1] = {0.0F};
        int wantnc = 0;
        int negcnt = -1;
        float ztz = -1.0F;
        float mingma = -1.0F;
        int r = -1;
        int isuppz[2] = {-1, -1};

        slar1v_(&n, &b1, &bn, &lambda, dummy, dummy, dummy, dummy, dummy, dummy, dummy, &wantnc, &negcnt, &ztz, &mingma,
                &r, isuppz, dummy);

        ASSERT_EQ_INT(0, negcnt, "slar1v invalid negcnt");
        ASSERT_EQ_FLT(0.0F, ztz, 0.0F, "slar1v invalid ztz");
        ASSERT_EQ_FLT(0.0F, mingma, 0.0F, "slar1v invalid mingma");
        ASSERT_EQ_INT(0, r, "slar1v invalid r");
        ASSERT_EQ_INT(0, isuppz[0], "slar1v invalid isuppz[0]");
        ASSERT_EQ_INT(0, isuppz[1], "slar1v invalid isuppz[1]");
    }
    TEST_CASE("Builds inverse vector over active interval");
    {
        int n = 4;
        int b1 = 2;
        int bn = 4;
        float lambda = 3.0F;
        float d[4] = {5.0F, 2.0F, 4.0F, 8.0F};
        float l[4] = {0.0F, 1.0F, 1.0F, 0.0F};
        float ld[4] = {0.5F, 0.25F, 1.0F, 0.0F};
        float lld[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float pivmin = 0.5F;
        float gaptol = 0.3F;
        float z[4] = {-9.0F, -9.0F, -9.0F, -9.0F};
        int wantnc = 1;
        int negcnt = -1;
        float ztz = 0.0F;
        float mingma = 0.0F;
        int r = 0;
        int isuppz[2] = {0, 0};
        float work[4] = {-1.0F, -1.0F, -1.0F, -1.0F};

        slar1v_(&n, &b1, &bn, &lambda, d, l, ld, lld, &pivmin, &gaptol, z, &wantnc, &negcnt, &ztz, &mingma, &r, isuppz,
                work);

        ASSERT_EQ_INT(2, negcnt, "slar1v negcnt");
        ASSERT_EQ_FLT(0.0F, z[0], 0.0F, "slar1v inactive z[0]");
        ASSERT_EQ_FLT(-0.5714286F, z[1], 1.0e-5F, "slar1v z[1]");
        ASSERT_EQ_FLT(-2.0F, z[2], 1.0e-5F, "slar1v z[2]");
        ASSERT_EQ_FLT(0.25F, z[3], 1.0e-5F, "slar1v z[3]");
        ASSERT_EQ_FLT(0.5714286F, work[1], 1.0e-5F, "slar1v work[1]");
        ASSERT_EQ_FLT(2.0F, work[2], 1.0e-5F, "slar1v work[2]");
        ASSERT_EQ_FLT(0.25F, work[3], 1.0e-5F, "slar1v work[3]");
        ASSERT_EQ_FLT(4.3890305F, ztz, 1.0e-5F, "slar1v ztz");
        ASSERT_EQ_FLT(0.5F, mingma, 1.0e-6F, "slar1v mingma");
        ASSERT_EQ_INT(3, r, "slar1v r");
        ASSERT_EQ_INT(2, isuppz[0], "slar1v isuppz[0]");
        ASSERT_EQ_INT(3, isuppz[1], "slar1v isuppz[1]");
    }
}

int main(void) {
    srand(42);
    test_slar1v_basic();
    print_test_summary("slar1v_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
