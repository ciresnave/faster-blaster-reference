#include "../test_common.h"

extern void slacn2_(int *n, float *v, float *x, int *isgn, float *est, int *kase, int *isave);

static void fb_apply_diag_sa(int n, const float *diag, float *x) {
    for (int i = 0; i < n; ++i) {
        x[i] = diag[i] * x[i];
    }
}

static void test_slacn2_basic(void) {
    TEST_SUITE("slacn2_ basic");
    TEST_CASE("Quick returns for n equals zero");
    {
        int n = 0;
        float v[1] = {0.0F};
        float x[1] = {0.0F};
        int isgn[1] = {0};
        float est = -1.0F;
        int kase = 0;
        int isave[3] = {9, 9, 9};

        slacn2_(&n, v, x, isgn, &est, &kase, isave);

        ASSERT_EQ_INT(kase, 0, "slacn2 zero-n kase");
        ASSERT_EQ_FLT(est, 0.0F, 0.0F, "slacn2 zero-n estimate");
    }

    TEST_CASE("Reverse communication estimates a diagonal real matrix norm");
    {
        int n = 3;
        float diag[3] = {2.0F, -3.0F, 1.0F};
        float v[3] = {0.0F, 0.0F, 0.0F};
        float x[3] = {0.0F, 0.0F, 0.0F};
        int isgn[3] = {0, 0, 0};
        float est = 0.0F;
        int kase = 0;
        int isave[3] = {0, 0, 0};

        slacn2_(&n, v, x, isgn, &est, &kase, isave);
        ASSERT_EQ_INT(kase, 1, "slacn2 initial kase");
        ASSERT_EQ_FLT(x[0], 1.0F / 3.0F, 1.0E-6F, "slacn2 initial x0");

        fb_apply_diag_sa(n, diag, x);
        slacn2_(&n, v, x, isgn, &est, &kase, isave);
        ASSERT_EQ_INT(kase, 2, "slacn2 second kase");
        ASSERT_EQ_FLT(est, 2.0F, 1.0E-6F, "slacn2 intermediate estimate");
        ASSERT_EQ_INT(isgn[0], 1, "slacn2 first sign");
        ASSERT_EQ_INT(isgn[1], -1, "slacn2 second sign");
        ASSERT_EQ_INT(isgn[2], 1, "slacn2 third sign");

        fb_apply_diag_sa(n, diag, x);
        slacn2_(&n, v, x, isgn, &est, &kase, isave);
        ASSERT_EQ_INT(kase, 1, "slacn2 third kase");
        ASSERT_EQ_FLT(x[1], 1.0F, 0.0F, "slacn2 dominant basis index");
        ASSERT_EQ_FLT(x[0], 0.0F, 0.0F, "slacn2 basis x0");
        ASSERT_EQ_FLT(x[2], 0.0F, 0.0F, "slacn2 basis x2");

        fb_apply_diag_sa(n, diag, x);
        slacn2_(&n, v, x, isgn, &est, &kase, isave);
        ASSERT_EQ_INT(kase, 0, "slacn2 final kase");
        ASSERT_EQ_FLT(est, 3.0F, 1.0E-6F, "slacn2 diagonal norm estimate");
    }
}

int main(void) {
    srand(42);
    test_slacn2_basic();
    print_test_summary("slacn2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}