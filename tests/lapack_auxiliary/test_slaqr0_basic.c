/* Test for slaqr0_ */
#include "../test_common.h"

extern void slaqr0_(int *wantt, int *wantz, int *n, int *ilo, int *ihi, float *h, int *ldh, float *wr, float *wi,
                    int *iloz, int *ihiz, float *z, int *ldz, float *work, int *lwork, int *info);

static void test_slaqr0_basic(void) {
    TEST_SUITE("slaqr0_ basic");

    TEST_CASE("1x1 block extracts eigenvalue and initializes Z");
    {
        int wantt = 1;
        int wantz = 1;
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int ldh = 1;
        int iloz = 1;
        int ihiz = 1;
        int ldz = 1;
        int lwork = 1;
        int info = -1;
        float h[1] = {4.0f};
        float wr[1] = {0.0f};
        float wi[1] = {1.0f};
        float z[1] = {0.0f};
        float work[1] = {0.0f};

        slaqr0_(&wantt, &wantz, &n, &ilo, &ihi, h, &ldh, wr, wi, &iloz, &ihiz, z, &ldz, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "slaqr0 info");
        ASSERT_EQ_FLT(wr[0], 4.0f, 1.0e-6f, "slaqr0 wr");
        ASSERT_EQ_FLT(wi[0], 0.0f, 1.0e-6f, "slaqr0 wi");
        ASSERT_EQ_FLT(z[0], 1.0f, 1.0e-6f, "slaqr0 z");
        ASSERT_EQ_FLT(work[0], 1.0f, 1.0e-6f, "slaqr0 work");
    }

    TEST_CASE("2x2 complex pair is reported deterministically");
    {
        int wantt = 0;
        int wantz = 0;
        int n = 2;
        int ilo = 1;
        int ihi = 2;
        int ldh = 2;
        int iloz = 1;
        int ihiz = 2;
        int ldz = 1;
        int lwork = 2;
        int info = -1;
        float h[4] = {1.0f, -1.0f, 1.0f, 1.0f};
        float wr[2] = {0.0f, 0.0f};
        float wi[2] = {0.0f, 0.0f};
        float z[1] = {0.0f};
        float work[2] = {0.0f, 0.0f};

        slaqr0_(&wantt, &wantz, &n, &ilo, &ihi, h, &ldh, wr, wi, &iloz, &ihiz, z, &ldz, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "slaqr0 2x2 info");
        ASSERT_EQ_FLT(wr[0], 1.0f, 1.0e-6f, "slaqr0 2x2 wr0");
        ASSERT_EQ_FLT(wr[1], 1.0f, 1.0e-6f, "slaqr0 2x2 wr1");
        ASSERT_EQ_FLT(wi[0], 1.0f, 1.0e-6f, "slaqr0 2x2 wi0");
        ASSERT_EQ_FLT(wi[1], -1.0f, 1.0e-6f, "slaqr0 2x2 wi1");
        ASSERT_EQ_FLT(work[0], 2.0f, 1.0e-6f, "slaqr0 2x2 work");
    }

    TEST_CASE("Workspace query reports recommended size");
    {
        int wantt = 0;
        int wantz = 0;
        int n = 2;
        int ilo = 1;
        int ihi = 2;
        int ldh = 2;
        int iloz = 1;
        int ihiz = 2;
        int ldz = 1;
        int lwork = -1;
        int info = -1;
        float h[4] = {1.0f, 0.0f, 0.0f, 2.0f};
        float wr[2] = {0.0f, 0.0f};
        float wi[2] = {0.0f, 0.0f};
        float z[1] = {0.0f};
        float work[1] = {0.0f};

        slaqr0_(&wantt, &wantz, &n, &ilo, &ihi, h, &ldh, wr, wi, &iloz, &ihiz, z, &ldz, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "slaqr0 query info");
        ASSERT_EQ_FLT(work[0], 2.0f, 1.0e-6f, "slaqr0 query work");
    }
}

int main(void) {
    srand(42);
    test_slaqr0_basic();
    print_test_summary("slaqr0_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
