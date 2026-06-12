/* Test for slaqr2_ */
#include "../test_common.h"

extern void slaqr2_(int *wantt, int *wantz, int *n, int *ktop, int *kbot, int *nw, float *h, int *ldh, int *iloz,
                    int *ihiz, float *z, int *ldz, int *ns, int *nd, float *sr, float *si, float *v, int *ldv, int *nh,
                    float *t, int *ldt, int *nv, float *wv, int *ldwv, float *work, int *lwork);

static void test_slaqr2_basic(void) {
    TEST_SUITE("slaqr2_ basic");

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
        float h[4] = {2.0f, 0.0f, 0.0f, 3.0f};
        float z[1] = {0.0f};
        float sr[2] = {0.0f, 0.0f};
        float si[2] = {0.0f, 0.0f};
        float v[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        float t[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        float wv[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        float work[1] = {0.0f};

        slaqr2_(&wantt, &wantz, &n, &ktop, &kbot, &nw, h, &ldh, &iloz, &ihiz, z, &ldz, &ns, &nd, sr, si, v, &ldv, &nh,
                t, &ldt, &nv, wv, &ldwv, work, &lwork);

        ASSERT_EQ_FLT(work[0], 2.0f, 1.0e-6f, "slaqr2 query work");
        ASSERT_EQ_INT(0, ns, "slaqr2 query ns");
        ASSERT_EQ_INT(0, nd, "slaqr2 query nd");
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
        float h[4] = {2.0f, 0.0f, 0.0f, 3.0f};
        float z[1] = {0.0f};
        float sr[2] = {0.0f, 0.0f};
        float si[2] = {1.0f, 1.0f};
        float v[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        float t[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        float wv[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        float work[2] = {0.0f, 0.0f};

        slaqr2_(&wantt, &wantz, &n, &ktop, &kbot, &nw, h, &ldh, &iloz, &ihiz, z, &ldz, &ns, &nd, sr, si, v, &ldv, &nh,
                t, &ldt, &nv, wv, &ldwv, work, &lwork);

        ASSERT_EQ_INT(0, ns, "slaqr2 diagonal ns");
        ASSERT_EQ_INT(2, nd, "slaqr2 diagonal nd");
        ASSERT_EQ_FLT(sr[0], 2.0f, 1.0e-6f, "slaqr2 diagonal sr0");
        ASSERT_EQ_FLT(sr[1], 3.0f, 1.0e-6f, "slaqr2 diagonal sr1");
        ASSERT_EQ_FLT(si[0], 0.0f, 1.0e-6f, "slaqr2 diagonal si0");
        ASSERT_EQ_FLT(si[1], 0.0f, 1.0e-6f, "slaqr2 diagonal si1");
        ASSERT_EQ_FLT(v[0], 1.0f, 1.0e-6f, "slaqr2 diagonal v00");
        ASSERT_EQ_FLT(v[3], 1.0f, 1.0e-6f, "slaqr2 diagonal v11");
        ASSERT_EQ_FLT(t[0], 2.0f, 1.0e-6f, "slaqr2 diagonal t00");
        ASSERT_EQ_FLT(t[3], 3.0f, 1.0e-6f, "slaqr2 diagonal t11");
        ASSERT_EQ_FLT(wv[0], 2.0f, 1.0e-6f, "slaqr2 diagonal wv00");
        ASSERT_EQ_FLT(wv[3], 3.0f, 1.0e-6f, "slaqr2 diagonal wv11");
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
        float h[4] = {2.0f, 1.0f, 0.0f, 3.0f};
        float z[1] = {0.0f};
        float sr[2] = {0.0f, 0.0f};
        float si[2] = {0.0f, 0.0f};
        float v[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        float t[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        float wv[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        float work[2] = {0.0f, 0.0f};

        slaqr2_(&wantt, &wantz, &n, &ktop, &kbot, &nw, h, &ldh, &iloz, &ihiz, z, &ldz, &ns, &nd, sr, si, v, &ldv, &nh,
                t, &ldt, &nv, wv, &ldwv, work, &lwork);

        ASSERT_EQ_INT(2, ns, "slaqr2 non-diagonal ns");
        ASSERT_EQ_INT(0, nd, "slaqr2 non-diagonal nd");
    }
}

int main(void) {
    srand(42);
    test_slaqr2_basic();
    print_test_summary("slaqr2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
