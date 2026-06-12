/* Test for dlaqr2_ */
#include "../test_common.h"

extern void dlaqr2_(int *wantt, int *wantz, int *n, int *ktop, int *kbot, int *nw, double *h, int *ldh, int *iloz,
                    int *ihiz, double *z, int *ldz, int *ns, int *nd, double *sr, double *si, double *v, int *ldv,
                    int *nh, double *t, int *ldt, int *nv, double *wv, int *ldwv, double *work, int *lwork);

static void test_dlaqr2_basic(void) {
    TEST_SUITE("dlaqr2_ basic");

    TEST_CASE("Workspace query reports window-sized workspace");
    {
        int wantt = 0;
        int wantz = 0;
        int n = 2;
        int ktop = 1;
        int kbot = 2;
        int nw = 2;
        int ldh = 2;
        int iloz = 1;
        int ihiz = 2;
        int ldz = 1;
        int ns = -1;
        int nd = -1;
        int ldv = 2;
        int nh = 2;
        int ldt = 2;
        int nv = 2;
        int ldwv = 2;
        int lwork = -1;
        double h[4] = {2.0, 0.0, 0.0, 3.0};
        double z[1] = {0.0};
        double sr[2] = {0.0, 0.0};
        double si[2] = {0.0, 0.0};
        double v[4] = {0.0, 0.0, 0.0, 0.0};
        double t[4] = {0.0, 0.0, 0.0, 0.0};
        double wv[4] = {0.0, 0.0, 0.0, 0.0};
        double work[1] = {0.0};

        dlaqr2_(&wantt, &wantz, &n, &ktop, &kbot, &nw, h, &ldh, &iloz, &ihiz, z, &ldz, &ns, &nd, sr, si, v, &ldv, &nh,
                t, &ldt, &nv, wv, &ldwv, work, &lwork);

        ASSERT_EQ_DBL(work[0], 2.0, 1.0e-12, "dlaqr2 query work");
        ASSERT_EQ_INT(0, ns, "dlaqr2 query ns");
        ASSERT_EQ_INT(0, nd, "dlaqr2 query nd");
    }

    TEST_CASE("Diagonal deflation window reports all shifts deflated");
    {
        int wantt = 1;
        int wantz = 0;
        int n = 2;
        int ktop = 1;
        int kbot = 2;
        int nw = 2;
        int ldh = 2;
        int iloz = 1;
        int ihiz = 2;
        int ldz = 1;
        int ns = -1;
        int nd = -1;
        int ldv = 2;
        int nh = 2;
        int ldt = 2;
        int nv = 2;
        int ldwv = 2;
        int lwork = 2;
        double h[4] = {2.0, 0.0, 0.0, 3.0};
        double z[1] = {0.0};
        double sr[2] = {0.0, 0.0};
        double si[2] = {1.0, 1.0};
        double v[4] = {0.0, 0.0, 0.0, 0.0};
        double t[4] = {0.0, 0.0, 0.0, 0.0};
        double wv[4] = {0.0, 0.0, 0.0, 0.0};
        double work[2] = {0.0, 0.0};

        dlaqr2_(&wantt, &wantz, &n, &ktop, &kbot, &nw, h, &ldh, &iloz, &ihiz, z, &ldz, &ns, &nd, sr, si, v, &ldv, &nh,
                t, &ldt, &nv, wv, &ldwv, work, &lwork);

        ASSERT_EQ_INT(0, ns, "dlaqr2 diagonal ns");
        ASSERT_EQ_INT(2, nd, "dlaqr2 diagonal nd");
        ASSERT_EQ_DBL(sr[0], 2.0, 1.0e-12, "dlaqr2 diagonal sr0");
        ASSERT_EQ_DBL(sr[1], 3.0, 1.0e-12, "dlaqr2 diagonal sr1");
        ASSERT_EQ_DBL(si[0], 0.0, 1.0e-12, "dlaqr2 diagonal si0");
        ASSERT_EQ_DBL(si[1], 0.0, 1.0e-12, "dlaqr2 diagonal si1");
        ASSERT_EQ_DBL(v[0], 1.0, 1.0e-12, "dlaqr2 diagonal v00");
        ASSERT_EQ_DBL(v[3], 1.0, 1.0e-12, "dlaqr2 diagonal v11");
        ASSERT_EQ_DBL(t[0], 2.0, 1.0e-12, "dlaqr2 diagonal t00");
        ASSERT_EQ_DBL(t[3], 3.0, 1.0e-12, "dlaqr2 diagonal t11");
        ASSERT_EQ_DBL(wv[0], 2.0, 1.0e-12, "dlaqr2 diagonal wv00");
        ASSERT_EQ_DBL(wv[3], 3.0, 1.0e-12, "dlaqr2 diagonal wv11");
    }

    TEST_CASE("Non-diagonal window reports unconverged shifts");
    {
        int wantt = 1;
        int wantz = 0;
        int n = 2;
        int ktop = 1;
        int kbot = 2;
        int nw = 2;
        int ldh = 2;
        int iloz = 1;
        int ihiz = 2;
        int ldz = 1;
        int ns = -1;
        int nd = -1;
        int ldv = 2;
        int nh = 2;
        int ldt = 2;
        int nv = 2;
        int ldwv = 2;
        int lwork = 2;
        double h[4] = {2.0, 1.0, 0.0, 3.0};
        double z[1] = {0.0};
        double sr[2] = {0.0, 0.0};
        double si[2] = {0.0, 0.0};
        double v[4] = {0.0, 0.0, 0.0, 0.0};
        double t[4] = {0.0, 0.0, 0.0, 0.0};
        double wv[4] = {0.0, 0.0, 0.0, 0.0};
        double work[2] = {0.0, 0.0};

        dlaqr2_(&wantt, &wantz, &n, &ktop, &kbot, &nw, h, &ldh, &iloz, &ihiz, z, &ldz, &ns, &nd, sr, si, v, &ldv, &nh,
                t, &ldt, &nv, wv, &ldwv, work, &lwork);

        ASSERT_EQ_INT(2, ns, "dlaqr2 non-diagonal ns");
        ASSERT_EQ_INT(0, nd, "dlaqr2 non-diagonal nd");
    }
}

int main(void) {
    srand(42);
    test_dlaqr2_basic();
    print_test_summary("dlaqr2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
