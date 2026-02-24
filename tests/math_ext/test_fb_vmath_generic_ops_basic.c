/*
 * test_fb_vmath_generic_ops_basic.c
 *
 * Verifies generic fb_v* appendix aliases delegate correctly to the existing
 * single-precision typed implementations.
 */
#include "fb_math.h"
#include "test_common.h"

static void assert_arr_eq(const float *a, const float *b, int n, float tol, const char *label) {
    for (int i = 0; i < n; i++) {
        ASSERT_EQ_FLT(a[i], b[i], tol, label);
    }
}

#define DEFINE_UNARY_ALIAS_TEST(TEST_NAME, ALIAS_FN, TYPED_FN, X0, X1, X2, TOL)                                  \
    static void TEST_NAME(void) {                                                                                  \
        const float x[3] = {(X0), (X1), (X2)};                                                                    \
        float y_alias[3] = {0.0F, 0.0F, 0.0F};                                                                    \
        float y_typed[3] = {0.0F, 0.0F, 0.0F};                                                                    \
        ALIAS_FN(3, x, y_alias);                                                                                  \
        TYPED_FN(3, x, y_typed);                                                                                  \
        assert_arr_eq(y_alias, y_typed, 3, (TOL), #ALIAS_FN " matches " #TYPED_FN);                              \
    }

static void test_vpow_alias(void) {
    const float a[3] = {1.5F, 2.0F, 4.0F};
    const float b[3] = {2.0F, 0.5F, 1.5F};
    float y_alias[3] = {0.0F, 0.0F, 0.0F};
    float y_typed[3] = {0.0F, 0.0F, 0.0F};
    fb_vpow(3, a, b, y_alias);
    fb_vspow(3, a, b, y_typed);
    assert_arr_eq(y_alias, y_typed, 3, 1e-6F, "fb_vpow matches fb_vspow");
}

DEFINE_UNARY_ALIAS_TEST(test_vacos_alias, fb_vacos, fb_vsacos, -0.5F, 0.0F, 0.5F, 1e-6F)
DEFINE_UNARY_ALIAS_TEST(test_vacosh_alias, fb_vacosh, fb_vsacosh, 1.0F, 1.5F, 3.0F, 1e-6F)
DEFINE_UNARY_ALIAS_TEST(test_vasin_alias, fb_vasin, fb_vsasin, -0.5F, 0.0F, 0.5F, 1e-6F)
DEFINE_UNARY_ALIAS_TEST(test_vasinh_alias, fb_vasinh, fb_vsasinh, -1.0F, 0.0F, 1.0F, 1e-6F)
DEFINE_UNARY_ALIAS_TEST(test_vatan_alias, fb_vatan, fb_vsatan, -1.0F, 0.0F, 1.0F, 1e-6F)
DEFINE_UNARY_ALIAS_TEST(test_vatanh_alias, fb_vatanh, fb_vsatanh, -0.5F, 0.0F, 0.5F, 1e-6F)
DEFINE_UNARY_ALIAS_TEST(test_vcbrt_alias, fb_vcbrt, fb_vscbrt, 1.0F, 8.0F, 27.0F, 1e-6F)
DEFINE_UNARY_ALIAS_TEST(test_vcos_alias, fb_vcos, fb_vscos, -1.0F, 0.0F, 1.0F, 1e-6F)
DEFINE_UNARY_ALIAS_TEST(test_vcosh_alias, fb_vcosh, fb_vscosh, -1.0F, 0.0F, 1.0F, 1e-6F)
DEFINE_UNARY_ALIAS_TEST(test_verf_alias, fb_verf, fb_vserf, -1.0F, 0.0F, 1.0F, 1e-6F)
DEFINE_UNARY_ALIAS_TEST(test_verfc_alias, fb_verfc, fb_vserfc, -1.0F, 0.0F, 1.0F, 1e-6F)
DEFINE_UNARY_ALIAS_TEST(test_verfinv_alias, fb_verfinv, fb_vserfinv, -0.5F, 0.0F, 0.5F, 1e-5F)
DEFINE_UNARY_ALIAS_TEST(test_vexp_alias, fb_vexp, fb_vsexp, -1.0F, 0.0F, 1.0F, 1e-6F)
DEFINE_UNARY_ALIAS_TEST(test_vexp2_alias, fb_vexp2, fb_vsexp2, -1.0F, 0.0F, 1.0F, 1e-6F)
DEFINE_UNARY_ALIAS_TEST(test_vgamma_alias, fb_vgamma, fb_vsgamma, 0.5F, 1.0F, 2.5F, 1e-5F)
DEFINE_UNARY_ALIAS_TEST(test_vinvcbrt_alias, fb_vinvcbrt, fb_vsinvcbrt, 1.0F, 8.0F, 27.0F, 1e-6F)
DEFINE_UNARY_ALIAS_TEST(test_vinvsqrt_alias, fb_vinvsqrt, fb_vsinvsqrt, 1.0F, 4.0F, 9.0F, 1e-6F)
DEFINE_UNARY_ALIAS_TEST(test_vj0_alias, fb_vj0, fb_vsj0, 0.5F, 1.0F, 2.0F, 1e-5F)
DEFINE_UNARY_ALIAS_TEST(test_vj1_alias, fb_vj1, fb_vsj1, 0.5F, 1.0F, 2.0F, 1e-5F)
DEFINE_UNARY_ALIAS_TEST(test_vlgamma_alias, fb_vlgamma, fb_vslgamma, 0.5F, 1.0F, 2.5F, 1e-5F)
DEFINE_UNARY_ALIAS_TEST(test_vlog_alias, fb_vlog, fb_vslog, 0.5F, 1.0F, 2.0F, 1e-6F)
DEFINE_UNARY_ALIAS_TEST(test_vlog10_alias, fb_vlog10, fb_vslog10, 0.5F, 1.0F, 10.0F, 1e-6F)
DEFINE_UNARY_ALIAS_TEST(test_vlog2_alias, fb_vlog2, fb_vslog2, 0.5F, 1.0F, 8.0F, 1e-6F)
DEFINE_UNARY_ALIAS_TEST(test_vpow2o3_alias, fb_vpow2o3, fb_vspow2o3, 1.0F, 8.0F, 27.0F, 1e-5F)
DEFINE_UNARY_ALIAS_TEST(test_vpow3o2_alias, fb_vpow3o2, fb_vspow3o2, 1.0F, 4.0F, 9.0F, 1e-5F)
DEFINE_UNARY_ALIAS_TEST(test_vsin_alias, fb_vsin, fb_vssin, -1.0F, 0.0F, 1.0F, 1e-6F)
DEFINE_UNARY_ALIAS_TEST(test_vsinh_alias, fb_vsinh, fb_vssinh, -1.0F, 0.0F, 1.0F, 1e-6F)
DEFINE_UNARY_ALIAS_TEST(test_vsqrt_alias, fb_vsqrt, fb_vssqrt, 1.0F, 4.0F, 9.0F, 1e-6F)
DEFINE_UNARY_ALIAS_TEST(test_vtan_alias, fb_vtan, fb_vstan, -0.5F, 0.0F, 0.5F, 1e-6F)
DEFINE_UNARY_ALIAS_TEST(test_vtanh_alias, fb_vtanh, fb_vstanh, -1.0F, 0.0F, 1.0F, 1e-6F)
DEFINE_UNARY_ALIAS_TEST(test_vy0_alias, fb_vy0, fb_vsy0, 0.5F, 1.0F, 2.0F, 1e-5F)
DEFINE_UNARY_ALIAS_TEST(test_vy1_alias, fb_vy1, fb_vsy1, 0.5F, 1.0F, 2.0F, 1e-5F)

int main(void) {
    test_vacos_alias();
    test_vacosh_alias();
    test_vasin_alias();
    test_vasinh_alias();
    test_vatan_alias();
    test_vatanh_alias();
    test_vcbrt_alias();
    test_vcos_alias();
    test_vcosh_alias();
    test_verf_alias();
    test_verfc_alias();
    test_verfinv_alias();
    test_vexp_alias();
    test_vexp2_alias();
    test_vgamma_alias();
    test_vinvcbrt_alias();
    test_vinvsqrt_alias();
    test_vj0_alias();
    test_vj1_alias();
    test_vlgamma_alias();
    test_vlog_alias();
    test_vlog10_alias();
    test_vlog2_alias();
    test_vpow_alias();
    test_vpow2o3_alias();
    test_vpow3o2_alias();
    test_vsin_alias();
    test_vsinh_alias();
    test_vsqrt_alias();
    test_vtan_alias();
    test_vtanh_alias();
    test_vy0_alias();
    test_vy1_alias();

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
