/* Test for slarrr_ */
#include "../test_common.h"

extern void slarrr_(int *n, float *d, float *e, int *m, int *wa, int *wb, float *wl, float *wu, int *nab, float *abstol,
                    float *reltol, float *work, int *iwork, int *info);

static void test_slarrr_basic(void) {
    TEST_SUITE("slarrr_ basic");
    TEST_CASE("Quick returns for empty input");
    {
    int n = 0;
    float d[1] = {0.0F};
    float e[1] = {0.0F};
    int m = -1;
    int wa = -1;
    int wb = -1;
    float wl[1] = {0.0F};
    float wu[1] = {0.0F};
    int nab = -1;
    float abstol[1] = {0.0F};
    float reltol[1] = {0.0F};
    float work[2] = {0.0F, 0.0F};
    int iwork[1] = {0};
    int info = 0;

    slarrr_(&n, d, e, &m, &wa, &wb, wl, wu, &nab, abstol, reltol, work, iwork, &info);

    ASSERT_EQ_INT(0, info, "slarrr empty info");
    ASSERT_EQ_INT(0, m, "slarrr empty count");
    ASSERT_EQ_INT(0, wa, "slarrr empty first index");
    ASSERT_EQ_INT(0, wb, "slarrr empty last index");
    ASSERT_EQ_INT(0, nab, "slarrr empty nab");
    }
    TEST_CASE("Rejects descending interval bounds");
    {
        int n = 2;
        float d[2] = {1.0F, 2.0F};
        float e[2] = {0.0F, 0.0F};
        int m = 0;
        int wa = 0;
        int wb = 0;
        float wl[1] = {3.0F};
        float wu[1] = {2.0F};
        int nab = 0;
        float abstol[1] = {0.0F};
        float reltol[1] = {0.0F};
        float work[2] = {0.0F, 0.0F};
        int iwork[1] = {0};
        int info = 0;

        slarrr_(&n, d, e, &m, &wa, &wb, wl, wu, &nab, abstol, reltol, work, iwork, &info);

        ASSERT_EQ_INT(-8, info, "slarrr invalid interval info");
    }
    TEST_CASE("Counts Gershgorin intervals overlapping a value range");
    {
        int n = 3;
        float d[3] = {1.0F, 3.0F, 6.0F};
        float e[3] = {0.5F, 0.25F, 0.0F};
        int m = 0;
        int wa = 0;
        int wb = 0;
        float wl[1] = {1.0F};
        float wu[1] = {4.0F};
        int nab = 0;
        float abstol[1] = {0.0F};
        float reltol[1] = {0.0F};
        float work[2] = {0.0F, 0.0F};
        int iwork[1] = {0};
        int info = -1;

        slarrr_(&n, d, e, &m, &wa, &wb, wl, wu, &nab, abstol, reltol, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "slarrr overlap info");
        ASSERT_EQ_INT(2, m, "slarrr overlap count");
        ASSERT_EQ_INT(1, wa, "slarrr first overlap");
        ASSERT_EQ_INT(2, wb, "slarrr last overlap");
        ASSERT_EQ_INT(2, nab, "slarrr overlap nab");
    }
}

int main(void) {
    srand(42);
    test_slarrr_basic();
    print_test_summary("slarrr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
