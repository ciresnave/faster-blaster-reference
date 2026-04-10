/* Test for dlar1v_ */
#include "../test_common.h"

extern void dlar1v_(const int *n, const int *b1, const int *bn, const double *lamb, const double *d, const double *l,
                    const double *ld, const double *lld, const double *pivmin, const double *gaptol, double *z,
                    const int *wantnc, int *negcnt, double *ztz, double *mingma, int *r, int *isuppz, double *work);

static void test_dlar1v_basic(void) {
    TEST_SUITE("dlar1v_ basic");
    TEST_CASE("Invalid interval returns default outputs");
    {
        int n = 0;
        int b1 = 1;
        int bn = 0;
        double lambda = 0.0;
        double dummy[1] = {0.0};
        int wantnc = 0;
        int negcnt = -1;
        double ztz = -1.0;
        double mingma = -1.0;
        int r = -1;
        int isuppz[2] = {-1, -1};

        dlar1v_(&n, &b1, &bn, &lambda, dummy, dummy, dummy, dummy, dummy, dummy, dummy, &wantnc, &negcnt, &ztz, &mingma,
                &r, isuppz, dummy);

        ASSERT_EQ_INT(0, negcnt, "dlar1v invalid negcnt");
        ASSERT_EQ_DBL(0.0, ztz, 0.0, "dlar1v invalid ztz");
        ASSERT_EQ_DBL(0.0, mingma, 0.0, "dlar1v invalid mingma");
        ASSERT_EQ_INT(0, r, "dlar1v invalid r");
        ASSERT_EQ_INT(0, isuppz[0], "dlar1v invalid isuppz[0]");
        ASSERT_EQ_INT(0, isuppz[1], "dlar1v invalid isuppz[1]");
    }
    TEST_CASE("Builds inverse vector over active interval");
    {
        int n = 4;
        int b1 = 2;
        int bn = 4;
        double lambda = 3.0;
        double d[4] = {5.0, 2.0, 4.0, 8.0};
        double l[4] = {0.0, 1.0, 1.0, 0.0};
        double ld[4] = {0.5, 0.25, 1.0, 0.0};
        double lld[4] = {0.0, 0.0, 0.0, 0.0};
        double pivmin = 0.5;
        double gaptol = 0.3;
        double z[4] = {-9.0, -9.0, -9.0, -9.0};
        int wantnc = 1;
        int negcnt = -1;
        double ztz = 0.0;
        double mingma = 0.0;
        int r = 0;
        int isuppz[2] = {0, 0};
        double work[4] = {-1.0, -1.0, -1.0, -1.0};

        dlar1v_(&n, &b1, &bn, &lambda, d, l, ld, lld, &pivmin, &gaptol, z, &wantnc, &negcnt, &ztz, &mingma, &r, isuppz,
                work);

        ASSERT_EQ_INT(2, negcnt, "dlar1v negcnt");
        ASSERT_EQ_DBL(0.0, z[0], 0.0, "dlar1v inactive z[0]");
        ASSERT_EQ_DBL(-0.5714285714, z[1], 1.0e-10, "dlar1v z[1]");
        ASSERT_EQ_DBL(-2.0, z[2], 1.0e-12, "dlar1v z[2]");
        ASSERT_EQ_DBL(0.25, z[3], 1.0e-12, "dlar1v z[3]");
        ASSERT_EQ_DBL(0.5714285714, work[1], 1.0e-10, "dlar1v work[1]");
        ASSERT_EQ_DBL(2.0, work[2], 1.0e-12, "dlar1v work[2]");
        ASSERT_EQ_DBL(0.25, work[3], 1.0e-12, "dlar1v work[3]");
        ASSERT_EQ_DBL(4.3890306122, ztz, 1.0e-10, "dlar1v ztz");
        ASSERT_EQ_DBL(0.5, mingma, 1.0e-12, "dlar1v mingma");
        ASSERT_EQ_INT(3, r, "dlar1v r");
        ASSERT_EQ_INT(2, isuppz[0], "dlar1v isuppz[0]");
        ASSERT_EQ_INT(3, isuppz[1], "dlar1v isuppz[1]");
    }
}

int main(void) {
    srand(42);
    test_dlar1v_basic();
    print_test_summary("dlar1v_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
