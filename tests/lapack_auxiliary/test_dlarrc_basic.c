/* Test for dlarrc_ */
#include "../test_common.h"

extern void dlarrc_(const char *jobt, const int *n, const double *vl, const double *vu, const double *d,
                    const double *e, const double *pivmin, int *isplit, int *m, int *tlmax, double *lam, int *iwork,
                    int *info);

static void test_dlarrc_basic(void) {
    TEST_SUITE("dlarrc_ basic");
    TEST_CASE("Rejects invalid interval bounds");
    {
        char jobt = 'N';
        int n = 3;
        double vl = 3.0;
        double vu = 1.0;
        double d[3] = {1.0, 2.0, 3.0};
        double e[3] = {0.0, 0.0, 0.0};
        double pivmin = 1.0e-12;
        int isplit = -1;
        int m = -1;
        int tlmax = -1;
        double lam[3] = {0.0, 0.0, 0.0};
        int iwork[3] = {0, 0, 0};
        int info = 0;

        dlarrc_(&jobt, &n, &vl, &vu, d, e, &pivmin, &isplit, &m, &tlmax, lam, iwork, &info);

        ASSERT_EQ_INT(-4, info, "dlarrc invalid bounds info");
    }
    TEST_CASE("Counts values in half-open interval");
    {
        char jobt = 'T';
        int n = 4;
        double vl = 1.5;
        double vu = 4.5;
        double d[4] = {1.0, 2.0, 4.0, 5.0};
        double e[4] = {0.3, 0.2, 0.1, 0.0};
        double pivmin = 1.0e-12;
        int isplit = 0;
        int m = 0;
        int tlmax = 0;
        double lam[4] = {0.0, 0.0, 0.0, 0.0};
        int iwork[4] = {0, 0, 0, 0};
        int info = -1;

        dlarrc_(&jobt, &n, &vl, &vu, d, e, &pivmin, &isplit, &m, &tlmax, lam, iwork, &info);

        ASSERT_EQ_INT(0, info, "dlarrc count info");
        ASSERT_EQ_INT(2, m, "dlarrc count m");
        ASSERT_EQ_INT(2, tlmax, "dlarrc tlmax");
        ASSERT_EQ_INT(2, isplit, "dlarrc first included index");
        ASSERT_EQ_DBL(2.0, lam[0], 0.0, "dlarrc lam[0]");
        ASSERT_EQ_DBL(4.0, lam[1], 0.0, "dlarrc lam[1]");
        ASSERT_EQ_INT(2, iwork[0], "dlarrc iwork[0]");
        ASSERT_EQ_INT(3, iwork[1], "dlarrc iwork[1]");
    }
    TEST_CASE("Reports empty interval cleanly");
    {
        char jobt = 'N';
        int n = 3;
        double vl = 5.0;
        double vu = 6.0;
        double d[3] = {1.0, 2.0, 4.0};
        double e[3] = {0.0, 0.0, 0.0};
        double pivmin = 1.0e-12;
        int isplit = 0;
        int m = 0;
        int tlmax = 0;
        double lam[3] = {0.0, 0.0, 0.0};
        int iwork[3] = {0, 0, 0};
        int info = -1;

        dlarrc_(&jobt, &n, &vl, &vu, d, e, &pivmin, &isplit, &m, &tlmax, lam, iwork, &info);

        ASSERT_EQ_INT(0, info, "dlarrc empty info");
        ASSERT_EQ_INT(0, m, "dlarrc empty m");
        ASSERT_EQ_INT(0, tlmax, "dlarrc empty tlmax");
        ASSERT_EQ_INT(3, isplit, "dlarrc empty isplit");
        ASSERT_EQ_DBL(5.5, lam[0], 1.0e-12, "dlarrc empty midpoint");
        ASSERT_EQ_INT(0, iwork[0], "dlarrc empty iwork[0]");
    }
}

int main(void) {
    srand(42);
    test_dlarrc_basic();
    print_test_summary("dlarrc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
