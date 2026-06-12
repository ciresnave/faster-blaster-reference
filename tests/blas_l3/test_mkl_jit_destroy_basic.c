#include "../test_common.h"

static double _Complex zc(double real_part, double imag_part) {
    double _Complex value = 0.0;
    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

extern int mkl_jit_create_sgemm(void **jitter, char transa, char transb, int m, int n, int k, float alpha, int lda,
                                int ldb, float beta, int ldc);
extern int mkl_jit_create_zgemm(void **jitter, char transa, char transb, int m, int n, int k, double _Complex alpha,
                                int lda, int ldb, double _Complex beta, int ldc);
extern void *mkl_jit_get_sgemm_ptr(void *jitter);
extern void *mkl_jit_get_zgemm_ptr(void *jitter);
extern void mkl_jit_destroy(void *jitter);

typedef void (*jit_sgemm_kernel_t)(void *jitter, const float *a, const float *b, float *c);
typedef void (*jit_zgemm_kernel_t)(void *jitter, const double _Complex *a, const double _Complex *b,
                                   double _Complex *c);

static void test_jit_destroy_accepts_null(void) {
    TEST_CASE("mkl_jit_destroy accepts null");

    mkl_jit_destroy(NULL);
    ASSERT_TRUE(1, "mkl_jit_destroy null safe");
}

static void test_jit_destroy_after_sgemm_kernel(void) {
    TEST_CASE("mkl_jit_destroy after sgemm kernel");

    void *handle = NULL;
    int status = mkl_jit_create_sgemm(&handle, 'T', 'N', 2, 2, 2, 1.0F, 2, 2, 1.0F, 2);
    ASSERT_EQ_INT(status, 0, "mkl_jit_destroy s create status");
    ASSERT_TRUE(handle != NULL, "mkl_jit_destroy s create handle");

    jit_sgemm_kernel_t kernel = (jit_sgemm_kernel_t)mkl_jit_get_sgemm_ptr(handle);
    ASSERT_TRUE(kernel != NULL, "mkl_jit_destroy s kernel");

    float a[4] = {1.0F, 3.0F, 2.0F, 4.0F};
    float b[4] = {5.0F, 7.0F, 6.0F, 8.0F};
    float c[4] = {1.0F, 1.0F, 1.0F, 1.0F};
    ASSERT_TRUE(compare_float_array(c, (float[4]){1.0F, 1.0F, 1.0F, 1.0F}, 4, 1.0e-5F),
                "mkl_jit_destroy s precondition");
    kernel(handle, a, b, c);
    ASSERT_TRUE(compare_float_array(c, (float[4]){27.0F, 39.0F, 31.0F, 45.0F}, 4, 1.0e-5F),
                "mkl_jit_destroy s numeric result");

    mkl_jit_destroy(handle);
}

static void test_jit_destroy_after_zgemm_kernel(void) {
    TEST_CASE("mkl_jit_destroy after zgemm kernel");

    void *handle = NULL;
    int status = mkl_jit_create_zgemm(&handle, 'C', 'N', 2, 2, 2, zc(1.0, 0.0), 2, 2, zc(0.0, 0.0), 2);
    ASSERT_EQ_INT(status, 0, "mkl_jit_destroy z create status");
    ASSERT_TRUE(handle != NULL, "mkl_jit_destroy z create handle");

    jit_zgemm_kernel_t kernel = (jit_zgemm_kernel_t)mkl_jit_get_zgemm_ptr(handle);
    ASSERT_TRUE(kernel != NULL, "mkl_jit_destroy z kernel");

    double _Complex a[4] = {zc(1.0, 2.0), zc(3.0, 4.0), zc(5.0, -1.0), zc(6.0, 1.0)};
    double _Complex identity[4] = {zc(1.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(1.0, 0.0)};
    double _Complex c[4] = {zc(0.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0)};
    kernel(handle, a, identity, c);
    ASSERT_TRUE(cabs(c[0] - zc(1.0, -2.0)) < 1.0e-12, "mkl_jit_destroy z c0");
    ASSERT_TRUE(cabs(c[3] - zc(6.0, -1.0)) < 1.0e-12, "mkl_jit_destroy z c3");

    mkl_jit_destroy(handle);
}

static void test_jit_destroy_after_failed_create_is_safe(void) {
    TEST_CASE("mkl_jit_destroy after failed create is safe");

    void *handle = NULL;
    int status = mkl_jit_create_sgemm(&handle, 'N', 'N', 0, 2, 2, 1.0F, 2, 2, 0.0F, 2);
    ASSERT_EQ_INT(status, -1, "mkl_jit_destroy failed create status");
    ASSERT_TRUE(handle == NULL, "mkl_jit_destroy failed create leaves null handle");

    mkl_jit_destroy(handle);
    ASSERT_TRUE(1, "mkl_jit_destroy failed create safe destroy");
}

int main(void) {
    TEST_SUITE("mkl_jit_destroy_basic");
    test_jit_destroy_accepts_null();
    test_jit_destroy_after_sgemm_kernel();
    test_jit_destroy_after_zgemm_kernel();
    test_jit_destroy_after_failed_create_is_safe();
    print_test_summary("mkl_jit_destroy_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
