/* Tests for clacn2_ */
#include "../test_common.h"

extern void clacn2_(int *n, float _Complex *v, float _Complex *x, float *est, int *kase, int *isave);

static float _Complex fb_test_clacn2_make(float real_part, float imag_part) {
    return __builtin_complex(real_part, imag_part);
}

static void fb_apply_diag_a(int n, const float _Complex *diag, float _Complex *x) {
    for (int i = 0; i < n; ++i) {
        const float ar = crealf(diag[i]);
        const float ai = cimagf(diag[i]);
        const float xr = crealf(x[i]);
        const float xi = cimagf(x[i]);

        x[i] = fb_test_clacn2_make((ar * xr) - (ai * xi), (ar * xi) + (ai * xr));
    }
}

static void fb_apply_diag_ah(int n, const float _Complex *diag, float _Complex *x) {
    for (int i = 0; i < n; ++i) {
        const float ar = crealf(diag[i]);
        const float ai = cimagf(diag[i]);
        const float xr = crealf(x[i]);
        const float xi = cimagf(x[i]);

        x[i] = fb_test_clacn2_make((ar * xr) + (ai * xi), (ar * xi) - (ai * xr));
    }
}

static void test_clacn2_basic(void) {
    TEST_SUITE("clacn2_ basic");
    TEST_CASE("Quick returns for n equals zero");
    {
        int n = 0;
        float _Complex v[1] = {0.0F};
        float _Complex x[1] = {0.0F};
        float est = -1.0F;
        int kase = 0;
        int isave[3] = {9, 9, 9};

        clacn2_(&n, v, x, &est, &kase, isave);

        ASSERT_EQ_INT(kase, 0, "clacn2 zero-n kase");
        ASSERT_EQ_FLT(est, 0.0F, 0.0F, "clacn2 zero-n estimate");
    }

    TEST_CASE("Reverse communication estimates a diagonal complex matrix norm");
    {
        int n = 3;
        float _Complex diag[3] = {fb_test_clacn2_make(1.0F, 2.0F), fb_test_clacn2_make(0.0F, -4.0F),
                                  fb_test_clacn2_make(-2.0F, 0.0F)};
        float _Complex v[3] = {0.0F, 0.0F, 0.0F};
        float _Complex x[3] = {0.0F, 0.0F, 0.0F};
        float est = 0.0F;
        int kase = 0;
        int isave[3] = {0, 0, 0};

        clacn2_(&n, v, x, &est, &kase, isave);
        ASSERT_EQ_INT(kase, 1, "clacn2 initial kase");
        ASSERT_EQ_FLT(crealf(x[0]), 1.0F / 3.0F, 1.0E-6F, "clacn2 initial x0");
        ASSERT_EQ_FLT(cimagf(x[0]), 0.0F, 1.0E-6F, "clacn2 initial x0 imag");

        fb_apply_diag_a(n, diag, x);
        clacn2_(&n, v, x, &est, &kase, isave);
        ASSERT_EQ_INT(kase, 2, "clacn2 second kase");
        ASSERT_TRUE(est > 0.0F, "clacn2 intermediate estimate positive");

        fb_apply_diag_ah(n, diag, x);
        clacn2_(&n, v, x, &est, &kase, isave);
        ASSERT_EQ_INT(kase, 1, "clacn2 third kase");
        ASSERT_EQ_FLT(crealf(x[1]), 1.0F, 0.0F, "clacn2 dominant basis index");
        ASSERT_EQ_FLT(crealf(x[0]), 0.0F, 0.0F, "clacn2 basis x0");
        ASSERT_EQ_FLT(crealf(x[2]), 0.0F, 0.0F, "clacn2 basis x2");

        fb_apply_diag_a(n, diag, x);
        clacn2_(&n, v, x, &est, &kase, isave);
        ASSERT_EQ_INT(kase, 0, "clacn2 final kase");
        ASSERT_EQ_FLT(est, 4.0F, 1.0E-5F, "clacn2 diagonal norm estimate");
    }
}

int main(void) {
    srand(42);
    test_clacn2_basic();
    print_test_summary("clacn2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
