/* Test for slarrj_ */
#include "../test_common.h"

extern void slarrj_(int *n, float *d, float *e2, int *ifirst, int *ilast, float *rtol, int *offset, float *w, float *werr, float *work, int *iwork, int *info);

static void test_slarrj_basic(void) {
    TEST_SUITE("slarrj_ basic");
    TEST_CASE("Rejects non-positive sizes");
    {
    int n = 0;
    float d[1] = {0.0F};
    float e2[1] = {0.0F};
    int ifirst = 0;
    int ilast = 0;
    float rtol[1] = {0.0F};
    int offset = 0;
    float w[1] = {0.0F};
    float werr[1] = {0.0F};
    float work[1] = {0.0F};
    int iwork = 0;
    int info = 0;
        slarrj_(&n, d, e2, &ifirst, &ilast, rtol, &offset, w, werr, work, &iwork, &info);
        ASSERT_EQ_INT(-1, info, "slarrj invalid n info");
    }
    TEST_CASE("Refines requested interval and shrinks errors");
    {
        int n = 3;
        float d[3] = {1.0F, 2.0F, 3.0F};
        float e2[3] = {0.0F, 0.0F, 0.0F};
        int ifirst = 1;
        int ilast = 2;
        float rtol = 1.0e-3F;
        int offset = 0;
        float w[3] = {5.0F, 10.0F, 20.0F};
        float werr[3] = {1.0F, 2.0F, 4.0F};
        float work[3] = {0.0F, 0.0F, 0.0F};
        int iwork[3] = {0, 0, 0};
        int info = -1;

        slarrj_(&n, d, e2, &ifirst, &ilast, &rtol, &offset, w, werr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "slarrj refinement info");
        ASSERT_TRUE(w[0] > 5.0F, "slarrj updated first eigenvalue estimate");
        ASSERT_TRUE(w[1] > 10.0F, "slarrj updated second eigenvalue estimate");
        ASSERT_TRUE(werr[0] < 1.0F, "slarrj shrank first error bound");
        ASSERT_TRUE(werr[1] < 2.0F, "slarrj shrank second error bound");
        ASSERT_EQ_FLT(20.0F, w[2], 0.0F, "slarrj untouched trailing eigenvalue");
    }
}

int main(void) {
    srand(42);
    test_slarrj_basic();
    print_test_summary("slarrj_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
