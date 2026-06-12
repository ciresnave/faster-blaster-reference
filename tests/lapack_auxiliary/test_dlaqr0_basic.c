/* Test for dlaqr0_ */
#include "../test_common.h"

extern void dlaqr0_(int *wantt, int *wantz, int *n, int *ilo, int *ihi, double *h, int *ldh, double *wr, double *wi,
                    int *iloz, int *ihiz, double *z, int *ldz, double *work, int *lwork, int *info);

static void test_dlaqr0_basic(void) {
    TEST_SUITE("dlaqr0_ basic");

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
        double h[1] = {4.0};
        double wr[1] = {0.0};
        double wi[1] = {1.0};
        double z[1] = {0.0};
        double work[1] = {0.0};

        dlaqr0_(&wantt, &wantz, &n, &ilo, &ihi, h, &ldh, wr, wi, &iloz, &ihiz, z, &ldz, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "dlaqr0 info");
        ASSERT_EQ_DBL(wr[0], 4.0, 1.0e-12, "dlaqr0 wr");
        ASSERT_EQ_DBL(wi[0], 0.0, 1.0e-12, "dlaqr0 wi");
        ASSERT_EQ_DBL(z[0], 1.0, 1.0e-12, "dlaqr0 z");
        ASSERT_EQ_DBL(work[0], 1.0, 1.0e-12, "dlaqr0 work");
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
        double h[4] = {1.0, -1.0, 1.0, 1.0};
        double wr[2] = {0.0, 0.0};
        double wi[2] = {0.0, 0.0};
        double z[1] = {0.0};
        double work[2] = {0.0, 0.0};

        dlaqr0_(&wantt, &wantz, &n, &ilo, &ihi, h, &ldh, wr, wi, &iloz, &ihiz, z, &ldz, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "dlaqr0 2x2 info");
        ASSERT_EQ_DBL(wr[0], 1.0, 1.0e-12, "dlaqr0 2x2 wr0");
        ASSERT_EQ_DBL(wr[1], 1.0, 1.0e-12, "dlaqr0 2x2 wr1");
        ASSERT_EQ_DBL(wi[0], 1.0, 1.0e-12, "dlaqr0 2x2 wi0");
        ASSERT_EQ_DBL(wi[1], -1.0, 1.0e-12, "dlaqr0 2x2 wi1");
        ASSERT_EQ_DBL(work[0], 2.0, 1.0e-12, "dlaqr0 2x2 work");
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
        double h[4] = {1.0, 0.0, 0.0, 2.0};
        double wr[2] = {0.0, 0.0};
        double wi[2] = {0.0, 0.0};
        double z[1] = {0.0};
        double work[1] = {0.0};

        dlaqr0_(&wantt, &wantz, &n, &ilo, &ihi, h, &ldh, wr, wi, &iloz, &ihiz, z, &ldz, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "dlaqr0 query info");
        ASSERT_EQ_DBL(work[0], 2.0, 1.0e-12, "dlaqr0 query work");
    }
}

int main(void) {
    srand(42);
    test_dlaqr0_basic();
    print_test_summary("dlaqr0_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
