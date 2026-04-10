/* Test for dlarrj_ */
#include "../test_common.h"

extern void dlarrj_(int *n, double *d, double *e2, int *ifirst, int *ilast, double *rtol, int *offset, double *w, double *werr, double *work, int *iwork, int *info);

static void test_dlarrj_basic(void) {
    TEST_SUITE("dlarrj_ basic");
    TEST_CASE("Rejects non-positive sizes");
    {
    int n = 0;
    double d[1] = {0.0};
    double e2[1] = {0.0};
    int ifirst = 0;
    int ilast = 0;
    double rtol[1] = {0.0};
    int offset = 0;
    double w[1] = {0.0};
    double werr[1] = {0.0};
    double work[1] = {0.0};
    int iwork = 0;
    int info = 0;
        dlarrj_(&n, d, e2, &ifirst, &ilast, rtol, &offset, w, werr, work, &iwork, &info);
        ASSERT_EQ_INT(-1, info, "dlarrj invalid n info");
    }
    TEST_CASE("Refines requested interval and shrinks errors");
    {
        int n = 3;
        double d[3] = {1.0, 2.0, 3.0};
        double e2[3] = {0.0, 0.0, 0.0};
        int ifirst = 1;
        int ilast = 2;
        double rtol = 1.0e-12;
        int offset = 0;
        double w[3] = {5.0, 10.0, 20.0};
        double werr[3] = {1.0, 2.0, 4.0};
        double work[3] = {0.0, 0.0, 0.0};
        int iwork[3] = {0, 0, 0};
        int info = -1;

        dlarrj_(&n, d, e2, &ifirst, &ilast, &rtol, &offset, w, werr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dlarrj refinement info");
        ASSERT_TRUE(w[0] > 5.0, "dlarrj updated first eigenvalue estimate");
        ASSERT_TRUE(w[1] > 10.0, "dlarrj updated second eigenvalue estimate");
        ASSERT_TRUE(werr[0] < 1.0, "dlarrj shrank first error bound");
        ASSERT_TRUE(werr[1] < 2.0, "dlarrj shrank second error bound");
        ASSERT_EQ_DBL(20.0, w[2], 0.0, "dlarrj untouched trailing eigenvalue");
    }
}

int main(void) {
    srand(42);
    test_dlarrj_basic();
    print_test_summary("dlarrj_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
