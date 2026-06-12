#include "../test_common.h"

static float _Complex fc(float real_part, float imag_part) {
    float _Complex value = 0.0F;
    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static double _Complex zc(double real_part, double imag_part) {
    double _Complex value = 0.0;
    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

extern int mkl_jit_create_sgemm(void **jitter, char transa, char transb, int m, int n, int k, float alpha, int lda,
                                int ldb, float beta, int ldc);
extern int mkl_jit_create_dgemm(void **jitter, char transa, char transb, int m, int n, int k, double alpha, int lda,
                                int ldb, double beta, int ldc);
extern int mkl_jit_create_cgemm(void **jitter, char transa, char transb, int m, int n, int k, float _Complex alpha,
                                int lda, int ldb, float _Complex beta, int ldc);
extern int mkl_jit_create_zgemm(void **jitter, char transa, char transb, int m, int n, int k,
                                double _Complex alpha, int lda, int ldb, double _Complex beta, int ldc);

extern void *mkl_jit_get_sgemm_ptr(void *jitter);
extern void *mkl_jit_get_dgemm_ptr(void *jitter);
extern void *mkl_jit_get_cgemm_ptr(void *jitter);
extern void *mkl_jit_get_zgemm_ptr(void *jitter);
extern void mkl_jit_destroy(void *jitter);

typedef void (*jit_sgemm_kernel_t)(void *jitter, const float *a, const float *b, float *c);
typedef void (*jit_dgemm_kernel_t)(void *jitter, const double *a, const double *b, double *c);
typedef void (*jit_cgemm_kernel_t)(void *jitter, const float _Complex *a, const float _Complex *b, float _Complex *c);
typedef void (*jit_zgemm_kernel_t)(void *jitter, const double _Complex *a, const double _Complex *b,
                                   double _Complex *c);

static void test_sgemm_jit(void) {
    TEST_CASE("mkl_jit_create_sgemm / get ptr / destroy");

    void *handle = NULL;
    int status = mkl_jit_create_sgemm(&handle, 'N', 'N', 2, 2, 2, 1.0F, 2, 2, 0.0F, 2);
    ASSERT_EQ_INT(status, 0, "mkl_jit_create_sgemm status");
    ASSERT_TRUE(handle != NULL, "mkl_jit_create_sgemm handle");

    jit_sgemm_kernel_t kernel = (jit_sgemm_kernel_t) mkl_jit_get_sgemm_ptr(handle);
    ASSERT_TRUE(kernel != NULL, "mkl_jit_get_sgemm_ptr non-null");

    float a[4] = {1.0F, 3.0F, 2.0F, 4.0F};
    float b[4] = {5.0F, 7.0F, 6.0F, 8.0F};
    float c[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    kernel(handle, a, b, c);

    ASSERT_TRUE(compare_float_array(c, (float[4]){19.0F, 43.0F, 22.0F, 50.0F}, 4, 1e-5F), "mkl jit sgemm result");
    mkl_jit_destroy(handle);
}

static void test_jit_creation_rejects_nonpositive_dimensions(void) {
    TEST_CASE("mkl_jit_create_* reject nonpositive dimensions");

    void *handle = NULL;
    int s_status = mkl_jit_create_sgemm(&handle, 'N', 'N', 0, 2, 2, 1.0F, 2, 2, 0.0F, 2);
    ASSERT_EQ_INT(s_status, -1, "mkl_jit_create_sgemm rejects m=0");
    ASSERT_TRUE(handle == NULL, "sgemm handle stays null on failure");

    int d_status = mkl_jit_create_dgemm(&handle, 'N', 'N', 2, 0, 2, 1.0, 2, 2, 0.0, 2);
    ASSERT_EQ_INT(d_status, -1, "mkl_jit_create_dgemm rejects n=0");
    ASSERT_TRUE(handle == NULL, "dgemm handle stays null on failure");
}

static void test_jit_get_ptr_rejects_wrong_handle_kind(void) {
    TEST_CASE("mkl_jit_get_*_ptr returns null for wrong handle kind");

    void *handle = NULL;
    int status = mkl_jit_create_dgemm(&handle, 'N', 'N', 2, 2, 2, 1.0, 2, 2, 0.0, 2);
    ASSERT_EQ_INT(status, 0, "mkl_jit_create_dgemm status");
    ASSERT_TRUE(handle != NULL, "mkl_jit_create_dgemm handle");
    ASSERT_TRUE(mkl_jit_get_sgemm_ptr(handle) == NULL, "sgemm ptr rejected for dgemm handle");
    mkl_jit_destroy(handle);
}

static void test_sgemm_jit_kernel_ignores_null_jitter(void) {
    TEST_CASE("mkl_jit sgemm kernel ignores null jitter handle");

    void *handle = NULL;
    int status = mkl_jit_create_sgemm(&handle, 'N', 'N', 2, 2, 2, 1.0F, 2, 2, 0.0F, 2);
    ASSERT_EQ_INT(status, 0, "mkl_jit_create_sgemm status for null-jitter test");
    ASSERT_TRUE(handle != NULL, "mkl_jit_create_sgemm handle for null-jitter test");

    jit_sgemm_kernel_t kernel = (jit_sgemm_kernel_t)mkl_jit_get_sgemm_ptr(handle);
    float a[4] = {1.0F, 3.0F, 2.0F, 4.0F};
    float b[4] = {5.0F, 7.0F, 6.0F, 8.0F};
    float c[4] = {9.0F, -8.0F, 7.0F, -6.0F};

    kernel(NULL, a, b, c);
    ASSERT_TRUE(compare_float_array(c, (float[4]){9.0F, -8.0F, 7.0F, -6.0F}, 4, 0.0F),
                "null jitter leaves output unchanged");
    mkl_jit_destroy(handle);
}

static void test_dgemm_jit(void) {
    TEST_CASE("mkl_jit_create_dgemm / get ptr / destroy");

    void *handle = NULL;
    int status = mkl_jit_create_dgemm(&handle, 'N', 'N', 2, 2, 2, 1.0, 2, 2, 0.0, 2);
    ASSERT_EQ_INT(status, 0, "mkl_jit_create_dgemm status");
    ASSERT_TRUE(handle != NULL, "mkl_jit_create_dgemm handle");

    jit_dgemm_kernel_t kernel = (jit_dgemm_kernel_t) mkl_jit_get_dgemm_ptr(handle);
    ASSERT_TRUE(kernel != NULL, "mkl_jit_get_dgemm_ptr non-null");

    double a[4] = {1.0, 3.0, 2.0, 4.0};
    double b[4] = {5.0, 7.0, 6.0, 8.0};
    double c[4] = {0.0, 0.0, 0.0, 0.0};
    kernel(handle, a, b, c);

    ASSERT_TRUE(compare_double_array(c, (double[4]){19.0, 43.0, 22.0, 50.0}, 4, 1e-12), "mkl jit dgemm result");
    mkl_jit_destroy(handle);
}

static void test_cgemm_jit(void) {
    TEST_CASE("mkl_jit_create_cgemm / get ptr / destroy");

    void *handle = NULL;
    int status = mkl_jit_create_cgemm(&handle, 'N', 'N', 2, 2, 2, fc(1.0F, 0.0F), 2, 2, fc(0.0F, 0.0F), 2);
    ASSERT_EQ_INT(status, 0, "mkl_jit_create_cgemm status");
    ASSERT_TRUE(handle != NULL, "mkl_jit_create_cgemm handle");

    jit_cgemm_kernel_t kernel = (jit_cgemm_kernel_t) mkl_jit_get_cgemm_ptr(handle);
    ASSERT_TRUE(kernel != NULL, "mkl_jit_get_cgemm_ptr non-null");

    float _Complex a[4] = {fc(1.0F, 0.0F), fc(3.0F, 0.0F), fc(2.0F, 0.0F), fc(4.0F, 0.0F)};
    float _Complex b[4] = {fc(5.0F, 0.0F), fc(7.0F, 0.0F), fc(6.0F, 0.0F), fc(8.0F, 0.0F)};
    float _Complex c[4] = {fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F)};
    kernel(handle, a, b, c);

    ASSERT_TRUE(cabsf(c[0] - fc(19.0F, 0.0F)) < 1e-5F, "mkl jit cgemm c0");
    ASSERT_TRUE(cabsf(c[3] - fc(50.0F, 0.0F)) < 1e-5F, "mkl jit cgemm c3");
    mkl_jit_destroy(handle);
}

static void test_zgemm_jit(void) {
    TEST_CASE("mkl_jit_create_zgemm / get ptr / destroy");

    void *handle = NULL;
    int status = mkl_jit_create_zgemm(&handle, 'N', 'N', 2, 2, 2, zc(1.0, 0.0), 2, 2, zc(0.0, 0.0), 2);
    ASSERT_EQ_INT(status, 0, "mkl_jit_create_zgemm status");
    ASSERT_TRUE(handle != NULL, "mkl_jit_create_zgemm handle");

    jit_zgemm_kernel_t kernel = (jit_zgemm_kernel_t) mkl_jit_get_zgemm_ptr(handle);
    ASSERT_TRUE(kernel != NULL, "mkl_jit_get_zgemm_ptr non-null");

    double _Complex a[4] = {zc(1.0, 0.0), zc(3.0, 0.0), zc(2.0, 0.0), zc(4.0, 0.0)};
    double _Complex b[4] = {zc(5.0, 0.0), zc(7.0, 0.0), zc(6.0, 0.0), zc(8.0, 0.0)};
    double _Complex c[4] = {zc(0.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0)};
    kernel(handle, a, b, c);

    ASSERT_TRUE(cabs(c[0] - zc(19.0, 0.0)) < 1e-12, "mkl jit zgemm c0");
    ASSERT_TRUE(cabs(c[3] - zc(50.0, 0.0)) < 1e-12, "mkl jit zgemm c3");
    mkl_jit_destroy(handle);
}

int main(void) {
    TEST_SUITE("mkl_jit_ext_basic");
    test_sgemm_jit();
    test_jit_creation_rejects_nonpositive_dimensions();
    test_jit_get_ptr_rejects_wrong_handle_kind();
    test_sgemm_jit_kernel_ignores_null_jitter();
    test_dgemm_jit();
    test_cgemm_jit();
    test_zgemm_jit();
    print_test_summary("mkl_jit_ext_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
