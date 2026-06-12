/* Tests for clacon_ */
#include "../test_common.h"

extern void clacon_(int *n, float _Complex *v, float _Complex *x, float *est, int *kase);

static float _Complex fb_test_clacon_make(float real_part, float imag_part) {
    return __builtin_complex(real_part, imag_part);
}

static void fb_apply_diag_ca(int n, const float _Complex *diag, float _Complex *x) {
    for (int i = 0; i < n; ++i) {
        const float ar = crealf(diag[i]);
        const float ai = cimagf(diag[i]);
        const float xr = crealf(x[i]);
        const float xi = cimagf(x[i]);

        x[i] = fb_test_clacon_make((ar * xr) - (ai * xi), (ar * xi) + (ai * xr));
    }
}

static void fb_apply_diag_cah(int n, const float _Complex *diag, float _Complex *x) {
    for (int i = 0; i < n; ++i) {
        const float ar = crealf(diag[i]);
        const float ai = cimagf(diag[i]);
        const float xr = crealf(x[i]);
        const float xi = cimagf(x[i]);

        x[i] = fb_test_clacon_make((ar * xr) + (ai * xi), (ar * xi) - (ai * xr));
    }
}

static void test_clacon_basic(void) {
    TEST_SUITE("clacon_ basic");

    TEST_CASE("Quick return for n=0");
    {
        int n = 0;
        float est = -1.0F;
        int kase = 0;

        clacon_(&n, NULL, NULL, &est, &kase);

        ASSERT_EQ_INT(0, kase, "clacon_ quick return kase");
        ASSERT_EQ_FLT(est, 0.0F, 1.0e-6F, "clacon_ quick return est");
    }

    TEST_CASE("Initialization produces a uniform iterate");
    {
        int n = 3;
        float _Complex v[3] = {0.0F, 0.0F, 0.0F};
        float _Complex x[3] = {0.0F, 0.0F, 0.0F};
        float est = -1.0F;
        int kase = 0;

        clacon_(&n, v, x, &est, &kase);

        ASSERT_EQ_INT(1, kase, "clacon_ initial kase");
        ASSERT_EQ_FLT(est, 0.0F, 1.0e-6F, "clacon_ initial est");
        ASSERT_EQ_FLT(crealf(x[0]), 1.0F / 3.0F, 1.0e-6F, "clacon_ x0 real");
        ASSERT_EQ_FLT(cimagf(x[0]), 0.0F, 1.0e-6F, "clacon_ x0 imag");
        ASSERT_EQ_FLT(crealf(x[1]), 1.0F / 3.0F, 1.0e-6F, "clacon_ x1 real");
        ASSERT_EQ_FLT(cimagf(x[1]), 0.0F, 1.0e-6F, "clacon_ x1 imag");
        ASSERT_EQ_FLT(crealf(x[2]), 1.0F / 3.0F, 1.0e-6F, "clacon_ x2 real");
        ASSERT_EQ_FLT(cimagf(x[2]), 0.0F, 1.0e-6F, "clacon_ x2 imag");
    }

    TEST_CASE("Reverse communication estimates a diagonal complex matrix norm");
    {
        int n = 3;
        const float inv_sqrt5 = 0.4472135955F;
        float _Complex diag[3] = {fb_test_clacon_make(1.0F, 2.0F), fb_test_clacon_make(0.0F, -4.0F),
                                  fb_test_clacon_make(-2.0F, 0.0F)};
        float _Complex v[3] = {0.0F, 0.0F, 0.0F};
        float _Complex x[3] = {0.0F, 0.0F, 0.0F};
        float est = 0.0F;
        int kase = 0;

        clacon_(&n, v, x, &est, &kase);
        fb_apply_diag_ca(n, diag, x);
        clacon_(&n, v, x, &est, &kase);

        ASSERT_EQ_INT(2, kase, "clacon_ second kase");
        ASSERT_EQ_FLT(est, (4.0F / 3.0F) + (sqrtf(5.0F) / 3.0F) + (2.0F / 3.0F), 1.0e-5F, "clacon_ second est");
        ASSERT_EQ_FLT(crealf(x[0]), inv_sqrt5, 1.0e-5F, "clacon_ sign x0 real");
        ASSERT_EQ_FLT(cimagf(x[0]), 2.0F * inv_sqrt5, 1.0e-5F, "clacon_ sign x0 imag");
        ASSERT_EQ_FLT(crealf(x[1]), 0.0F, 1.0e-6F, "clacon_ sign x1 real");
        ASSERT_EQ_FLT(cimagf(x[1]), -1.0F, 1.0e-6F, "clacon_ sign x1 imag");
        ASSERT_EQ_FLT(crealf(x[2]), -1.0F, 1.0e-6F, "clacon_ sign x2 real");
        ASSERT_EQ_FLT(cimagf(x[2]), 0.0F, 1.0e-6F, "clacon_ sign x2 imag");

        fb_apply_diag_cah(n, diag, x);
        clacon_(&n, v, x, &est, &kase);
        ASSERT_EQ_INT(1, kase, "clacon_ third kase");
        ASSERT_EQ_FLT(crealf(x[0]), 0.0F, 0.0F, "clacon_ basis x0 real");
        ASSERT_EQ_FLT(crealf(x[1]), 1.0F, 0.0F, "clacon_ basis x1 real");
        ASSERT_EQ_FLT(crealf(x[2]), 0.0F, 0.0F, "clacon_ basis x2 real");

        fb_apply_diag_ca(n, diag, x);
        clacon_(&n, v, x, &est, &kase);
        ASSERT_EQ_INT(0, kase, "clacon_ final kase");
        ASSERT_EQ_FLT(est, 4.0F, 1.0e-5F, "clacon_ final est");
    }
}

int main(void) {
    srand(42);
    test_clacon_basic();
    print_test_summary("clacon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
