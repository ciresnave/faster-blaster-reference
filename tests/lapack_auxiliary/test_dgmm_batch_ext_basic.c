#include "../test_common.h"

extern void sdgmm_batch(char side, int m, int n, const float *a, int lda, const float *x, int incx, float *b, int ldb,
                        int batch_count);
extern void ddgmm_batch(char side, int m, int n, const double *a, int lda, const double *x, int incx, double *b,
                        int ldb, int batch_count);
extern void cdgmm_batch(char side, int m, int n, const float _Complex *a, int lda, const float _Complex *x, int incx,
                        float _Complex *b, int ldb, int batch_count);
extern void zdgmm_batch(char side, int m, int n, const double _Complex *a, int lda, const double _Complex *x,
                        int incx, double _Complex *b, int ldb, int batch_count);

extern void cblas_sdgmm_batch(char side, int m, int n, const float *a, int lda, const float *x, int incx, float *b,
                              int ldb, int batch_count);
extern void cblas_ddgmm_batch(char side, int m, int n, const double *a, int lda, const double *x, int incx,
                              double *b, int ldb, int batch_count);
extern void cblas_cdgmm_batch(char side, int m, int n, const float _Complex *a, int lda, const float _Complex *x,
                              int incx, float _Complex *b, int ldb, int batch_count);
extern void cblas_zdgmm_batch(char side, int m, int n, const double _Complex *a, int lda, const double _Complex *x,
                              int incx, double _Complex *b, int ldb, int batch_count);

extern void sdgmm_batch_strided(char side, int m, int n, const float *a, int lda, long long stride_a, const float *x,
                                int incx, long long stride_x, float *b, int ldb, long long stride_b,
                                int batch_count);
extern void ddgmm_batch_strided(char side, int m, int n, const double *a, int lda, long long stride_a,
                                const double *x, int incx, long long stride_x, double *b, int ldb,
                                long long stride_b, int batch_count);
extern void cdgmm_batch_strided(char side, int m, int n, const float _Complex *a, int lda, long long stride_a,
                                const float _Complex *x, int incx, long long stride_x, float _Complex *b, int ldb,
                                long long stride_b, int batch_count);
extern void zdgmm_batch_strided(char side, int m, int n, const double _Complex *a, int lda, long long stride_a,
                                const double _Complex *x, int incx, long long stride_x, double _Complex *b, int ldb,
                                long long stride_b, int batch_count);

extern void cblas_sdgmm_batch_strided(char side, int m, int n, const float *a, int lda, long long stride_a,
                                      const float *x, int incx, long long stride_x, float *b, int ldb,
                                      long long stride_b, int batch_count);
extern void cblas_ddgmm_batch_strided(char side, int m, int n, const double *a, int lda, long long stride_a,
                                      const double *x, int incx, long long stride_x, double *b, int ldb,
                                      long long stride_b, int batch_count);
extern void cblas_cdgmm_batch_strided(char side, int m, int n, const float _Complex *a, int lda, long long stride_a,
                                      const float _Complex *x, int incx, long long stride_x, float _Complex *b,
                                      int ldb, long long stride_b, int batch_count);
extern void cblas_zdgmm_batch_strided(char side, int m, int n, const double _Complex *a, int lda, long long stride_a,
                                      const double _Complex *x, int incx, long long stride_x, double _Complex *b,
                                      int ldb, long long stride_b, int batch_count);

static void assert_cfloat_eq(float _Complex actual, float _Complex expected, const char *msg) {
    ASSERT_EQ_FLT((float)__real__ actual, (float)__real__ expected, 1e-5F, msg);
    ASSERT_EQ_FLT((float)__imag__ actual, (float)__imag__ expected, 1e-5F, msg);
}

static void assert_cdouble_eq(double _Complex actual, double _Complex expected, const char *msg) {
    ASSERT_EQ_DBL((double)__real__ actual, (double)__real__ expected, 1e-12, msg);
    ASSERT_EQ_DBL((double)__imag__ actual, (double)__imag__ expected, 1e-12, msg);
}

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

static void test_real_dgmm_batch(void) {
    TEST_CASE("Real DGMM batch + strided wrappers");

    const int m = 2;
    const int n = 2;
    const int lda = 2;
    const int ldb = 2;
    const int incx = 1;
    const int batch_count = 2;

    float a_s[8] = {1.0F, 3.0F, 2.0F, 4.0F, 10.0F, 30.0F, 20.0F, 40.0F};
    float x_left_s[4] = {2.0F, 3.0F, 4.0F, 5.0F};
    float x_right_s[4] = {5.0F, 7.0F, 2.0F, 3.0F};
    float b_s[8] = {0.0F};

    sdgmm_batch('L', m, n, a_s, lda, x_left_s, incx, b_s, ldb, batch_count);
    ASSERT_EQ_FLT(b_s[0], 2.0F, 1e-6F, "sdgmm_batch left b0");
    ASSERT_EQ_FLT(b_s[1], 9.0F, 1e-6F, "sdgmm_batch left b1");
    ASSERT_EQ_FLT(b_s[4], 40.0F, 1e-6F, "sdgmm_batch left b4");
    ASSERT_EQ_FLT(b_s[5], 150.0F, 1e-6F, "sdgmm_batch left b5");

    cblas_sdgmm_batch('R', m, n, a_s, lda, x_right_s, incx, b_s, ldb, batch_count);
    ASSERT_EQ_FLT(b_s[0], 5.0F, 1e-6F, "cblas_sdgmm_batch right b0");
    ASSERT_EQ_FLT(b_s[2], 14.0F, 1e-6F, "cblas_sdgmm_batch right b2");
    ASSERT_EQ_FLT(b_s[4], 20.0F, 1e-6F, "cblas_sdgmm_batch right b4");
    ASSERT_EQ_FLT(b_s[6], 60.0F, 1e-6F, "cblas_sdgmm_batch right b6");

    sdgmm_batch_strided('L', m, n, a_s, lda, 4, x_left_s, incx, 2, b_s, ldb, 4, batch_count);
    ASSERT_EQ_FLT(b_s[3], 12.0F, 1e-6F, "sdgmm_batch_strided left b3");
    ASSERT_EQ_FLT(b_s[7], 200.0F, 1e-6F, "sdgmm_batch_strided left b7");

    cblas_sdgmm_batch_strided('R', m, n, a_s, lda, 4, x_right_s, incx, 2, b_s, ldb, 4, batch_count);
    ASSERT_EQ_FLT(b_s[1], 15.0F, 1e-6F, "cblas_sdgmm_batch_strided right b1");
    ASSERT_EQ_FLT(b_s[7], 120.0F, 1e-6F, "cblas_sdgmm_batch_strided right b7");

    double a_d[8] = {1.0, 3.0, 2.0, 4.0, 10.0, 30.0, 20.0, 40.0};
    double x_left_d[4] = {2.0, 3.0, 4.0, 5.0};
    double x_right_d[4] = {5.0, 7.0, 2.0, 3.0};
    double b_d[8] = {0.0};

    ddgmm_batch('L', m, n, a_d, lda, x_left_d, incx, b_d, ldb, batch_count);
    ASSERT_EQ_DBL(b_d[0], 2.0, 1e-12, "ddgmm_batch left b0");

    cblas_ddgmm_batch('R', m, n, a_d, lda, x_right_d, incx, b_d, ldb, batch_count);
    ASSERT_EQ_DBL(b_d[2], 14.0, 1e-12, "cblas_ddgmm_batch right b2");

    ddgmm_batch_strided('L', m, n, a_d, lda, 4, x_left_d, incx, 2, b_d, ldb, 4, batch_count);
    ASSERT_EQ_DBL(b_d[7], 200.0, 1e-12, "ddgmm_batch_strided left b7");

    cblas_ddgmm_batch_strided('R', m, n, a_d, lda, 4, x_right_d, incx, 2, b_d, ldb, 4, batch_count);
    ASSERT_EQ_DBL(b_d[7], 120.0, 1e-12, "cblas_ddgmm_batch_strided right b7");
}

static void test_complex_dgmm_batch(void) {
    TEST_CASE("Complex DGMM batch + strided wrappers");

    const int m = 1;
    const int n = 1;
    const int lda = 1;
    const int ldb = 1;
    const int incx = 1;
    const int batch_count = 2;

    float _Complex a_c[2] = {fc(1.0F, 2.0F), fc(3.0F, 4.0F)};
    float _Complex x_c[2] = {fc(2.0F, -1.0F), fc(-1.0F, 0.5F)};
    float _Complex b_c[2] = {fc(0.0F, 0.0F), fc(0.0F, 0.0F)};

    float _Complex expected_c0 = fc(4.0F, 3.0F);
    float _Complex expected_c1 = fc(-5.0F, -2.5F);

    cdgmm_batch('L', m, n, a_c, lda, x_c, incx, b_c, ldb, batch_count);
    assert_cfloat_eq(b_c[0], expected_c0, "cdgmm_batch left c0");
    assert_cfloat_eq(b_c[1], expected_c1, "cdgmm_batch left c1");

    cblas_cdgmm_batch('R', m, n, a_c, lda, x_c, incx, b_c, ldb, batch_count);
    assert_cfloat_eq(b_c[0], expected_c0, "cblas_cdgmm_batch right c0");
    assert_cfloat_eq(b_c[1], expected_c1, "cblas_cdgmm_batch right c1");

    cdgmm_batch_strided('L', m, n, a_c, lda, 1, x_c, incx, 1, b_c, ldb, 1, batch_count);
    assert_cfloat_eq(b_c[0], expected_c0, "cdgmm_batch_strided left c0");

    cblas_cdgmm_batch_strided('R', m, n, a_c, lda, 1, x_c, incx, 1, b_c, ldb, 1, batch_count);
    assert_cfloat_eq(b_c[1], expected_c1, "cblas_cdgmm_batch_strided right c1");

    double _Complex a_z[2] = {zc(1.0, 2.0), zc(3.0, 4.0)};
    double _Complex x_z[2] = {zc(2.0, -1.0), zc(-1.0, 0.5)};
    double _Complex b_z[2] = {zc(0.0, 0.0), zc(0.0, 0.0)};

    double _Complex expected_z0 = zc(4.0, 3.0);
    double _Complex expected_z1 = zc(-5.0, -2.5);

    zdgmm_batch('L', m, n, a_z, lda, x_z, incx, b_z, ldb, batch_count);
    assert_cdouble_eq(b_z[0], expected_z0, "zdgmm_batch left z0");

    cblas_zdgmm_batch('R', m, n, a_z, lda, x_z, incx, b_z, ldb, batch_count);
    assert_cdouble_eq(b_z[1], expected_z1, "cblas_zdgmm_batch right z1");

    zdgmm_batch_strided('L', m, n, a_z, lda, 1, x_z, incx, 1, b_z, ldb, 1, batch_count);
    assert_cdouble_eq(b_z[0], expected_z0, "zdgmm_batch_strided left z0");

    cblas_zdgmm_batch_strided('R', m, n, a_z, lda, 1, x_z, incx, 1, b_z, ldb, 1, batch_count);
    assert_cdouble_eq(b_z[1], expected_z1, "cblas_zdgmm_batch_strided right z1");
}

int main(void) {
    srand(42);
    TEST_SUITE("dgmm_batch_ext");
    test_real_dgmm_batch();
    test_complex_dgmm_batch();
    print_test_summary("dgmm_batch_ext");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
