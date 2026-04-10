/* Test for dlarrr_ */
#include "../test_common.h"

extern void dlarrr_(int *n, double *d, double *e, int *m, int *wa, int *wb, double *wl, double *wu, int *nab,
                    double *abstol, double *reltol, double *work, int *iwork, int *info);

static void test_dlarrr_basic(void) {
    TEST_SUITE("dlarrr_ basic");
    TEST_CASE("Quick returns for empty input");
    {
    int n = 0;
    double d[1] = {0.0};
    double e[1] = {0.0};
    int m = -1;
    int wa = -1;
    int wb = -1;
    double wl[1] = {0.0};
    double wu[1] = {0.0};
    int nab = -1;
    double abstol[1] = {0.0};
    double reltol[1] = {0.0};
    double work[2] = {0.0, 0.0};
    int iwork[1] = {0};
    int info = 0;

    dlarrr_(&n, d, e, &m, &wa, &wb, wl, wu, &nab, abstol, reltol, work, iwork, &info);

    ASSERT_EQ_INT(0, info, "dlarrr empty info");
    ASSERT_EQ_INT(0, m, "dlarrr empty count");
    ASSERT_EQ_INT(0, wa, "dlarrr empty first index");
    ASSERT_EQ_INT(0, wb, "dlarrr empty last index");
    ASSERT_EQ_INT(0, nab, "dlarrr empty nab");
    }
    TEST_CASE("Rejects descending interval bounds");
    {
        int n = 2;
        double d[2] = {1.0, 2.0};
        double e[2] = {0.0, 0.0};
        int m = 0;
        int wa = 0;
        int wb = 0;
        double wl[1] = {3.0};
        double wu[1] = {2.0};
        int nab = 0;
        double abstol[1] = {0.0};
        double reltol[1] = {0.0};
        double work[2] = {0.0, 0.0};
        int iwork[1] = {0};
        int info = 0;

        dlarrr_(&n, d, e, &m, &wa, &wb, wl, wu, &nab, abstol, reltol, work, iwork, &info);

        ASSERT_EQ_INT(-8, info, "dlarrr invalid interval info");
    }
    TEST_CASE("Counts Gershgorin intervals overlapping a value range");
    {
        int n = 3;
        double d[3] = {1.0, 3.0, 6.0};
        double e[3] = {0.5, 0.25, 0.0};
        int m = 0;
        int wa = 0;
        int wb = 0;
        double wl[1] = {1.0};
        double wu[1] = {4.0};
        int nab = 0;
        double abstol[1] = {0.0};
        double reltol[1] = {0.0};
        double work[2] = {0.0, 0.0};
        int iwork[1] = {0};
        int info = -1;

        dlarrr_(&n, d, e, &m, &wa, &wb, wl, wu, &nab, abstol, reltol, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dlarrr overlap info");
        ASSERT_EQ_INT(2, m, "dlarrr overlap count");
        ASSERT_EQ_INT(1, wa, "dlarrr first overlap");
        ASSERT_EQ_INT(2, wb, "dlarrr last overlap");
        ASSERT_EQ_INT(2, nab, "dlarrr overlap nab");
    }
}

int main(void) {
    srand(42);
    test_dlarrr_basic();
    print_test_summary("dlarrr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
