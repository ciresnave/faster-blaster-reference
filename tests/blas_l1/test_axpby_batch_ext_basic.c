#include "../test_common.h"

static float _Complex fc(float re, float im) {
    return re + (im * _Complex_I);
}

static double _Complex zc(double re, double im) {
    return re + (im * _Complex_I);
}

extern void saxpby(int n, float alpha, const float *x, int incx, float beta, float *y, int incy);
extern void daxpby(int n, double alpha, const double *x, int incx, double beta, double *y, int incy);
extern void caxpby(int n, float _Complex alpha, const float _Complex *x, int incx, float _Complex beta, float _Complex *y,
                   int incy);
extern void zaxpby(int n, double _Complex alpha, const double _Complex *x, int incx, double _Complex beta,
                   double _Complex *y, int incy);

extern void cblas_saxpby(int n, float alpha, const float *x, int incx, float beta, float *y, int incy);
extern void cblas_daxpby(int n, double alpha, const double *x, int incx, double beta, double *y, int incy);
extern void cblas_caxpby(int n, const float _Complex *alpha, const float _Complex *x, int incx, const float _Complex *beta,
                         float _Complex *y, int incy);
extern void cblas_zaxpby(int n, const double _Complex *alpha, const double _Complex *x, int incx,
                         const double _Complex *beta, double _Complex *y, int incy);

extern void saxpy_batch(int n, float alpha, const float *x, int incx, float *y, int incy, int batch_count);
extern void daxpy_batch(int n, double alpha, const double *x, int incx, double *y, int incy, int batch_count);
extern void caxpy_batch(int n, float _Complex alpha, const float _Complex *x, int incx, float _Complex *y, int incy,
                        int batch_count);
extern void zaxpy_batch(int n, double _Complex alpha, const double _Complex *x, int incx, double _Complex *y, int incy,
                        int batch_count);

extern void cblas_saxpy_batch(int n, float alpha, const float *x, int incx, float *y, int incy, int batch_count);
extern void cblas_daxpy_batch(int n, double alpha, const double *x, int incx, double *y, int incy, int batch_count);
extern void cblas_caxpy_batch(int n, const float _Complex *alpha, const float _Complex *x, int incx, float _Complex *y,
                              int incy, int batch_count);
extern void cblas_zaxpy_batch(int n, const double _Complex *alpha, const double _Complex *x, int incx,
                              double _Complex *y, int incy, int batch_count);

extern void saxpy_batch_strided(int n, float alpha, const float *x, int incx, long long stride_x, float *y, int incy,
                                long long stride_y, int batch_count);
extern void daxpy_batch_strided(int n, double alpha, const double *x, int incx, long long stride_x, double *y, int incy,
                                long long stride_y, int batch_count);
extern void caxpy_batch_strided(int n, float _Complex alpha, const float _Complex *x, int incx, long long stride_x,
                                float _Complex *y, int incy, long long stride_y, int batch_count);
extern void zaxpy_batch_strided(int n, double _Complex alpha, const double _Complex *x, int incx, long long stride_x,
                                double _Complex *y, int incy, long long stride_y, int batch_count);

extern void cblas_saxpy_batch_strided(int n, float alpha, const float *x, int incx, long long stride_x, float *y,
                                      int incy, long long stride_y, int batch_count);
extern void cblas_daxpy_batch_strided(int n, double alpha, const double *x, int incx, long long stride_x, double *y,
                                      int incy, long long stride_y, int batch_count);
extern void cblas_caxpy_batch_strided(int n, const float _Complex *alpha, const float _Complex *x, int incx,
                                      long long stride_x, float _Complex *y, int incy, long long stride_y,
                                      int batch_count);
extern void cblas_zaxpy_batch_strided(int n, const double _Complex *alpha, const double _Complex *x, int incx,
                                      long long stride_x, double _Complex *y, int incy, long long stride_y,
                                      int batch_count);

extern void scopy_batch(int n, const float *x, int incx, float *y, int incy, int batch_count);
extern void dcopy_batch(int n, const double *x, int incx, double *y, int incy, int batch_count);
extern void ccopy_batch(int n, const float _Complex *x, int incx, float _Complex *y, int incy, int batch_count);
extern void zcopy_batch(int n, const double _Complex *x, int incx, double _Complex *y, int incy, int batch_count);

extern void cblas_scopy_batch(int n, const float *x, int incx, float *y, int incy, int batch_count);
extern void cblas_dcopy_batch(int n, const double *x, int incx, double *y, int incy, int batch_count);
extern void cblas_ccopy_batch(int n, const float _Complex *x, int incx, float _Complex *y, int incy, int batch_count);
extern void cblas_zcopy_batch(int n, const double _Complex *x, int incx, double _Complex *y, int incy, int batch_count);

extern void scopy_batch_strided(int n, const float *x, int incx, long long stride_x, float *y, int incy,
                                long long stride_y, int batch_count);
extern void dcopy_batch_strided(int n, const double *x, int incx, long long stride_x, double *y, int incy,
                                long long stride_y, int batch_count);
extern void ccopy_batch_strided(int n, const float _Complex *x, int incx, long long stride_x, float _Complex *y,
                                int incy, long long stride_y, int batch_count);
extern void zcopy_batch_strided(int n, const double _Complex *x, int incx, long long stride_x, double _Complex *y,
                                int incy, long long stride_y, int batch_count);

extern void cblas_scopy_batch_strided(int n, const float *x, int incx, long long stride_x, float *y, int incy,
                                      long long stride_y, int batch_count);
extern void cblas_dcopy_batch_strided(int n, const double *x, int incx, long long stride_x, double *y, int incy,
                                      long long stride_y, int batch_count);
extern void cblas_ccopy_batch_strided(int n, const float _Complex *x, int incx, long long stride_x, float _Complex *y,
                                      int incy, long long stride_y, int batch_count);
extern void cblas_zcopy_batch_strided(int n, const double _Complex *x, int incx, long long stride_x, double _Complex *y,
                                      int incy, long long stride_y, int batch_count);

static void test_axpby_symbols(void) {
    TEST_CASE("axpby symbols");

    float sx[2] = {1.0F, 2.0F};
    float sy[2] = {1.0F, 1.0F};
    saxpby(2, 2.0F, sx, 1, 3.0F, sy, 1);
    ASSERT_TRUE(compare_float_array(sy, (float[2]){5.0F, 7.0F}, 2, 1e-6F), "saxpby");

    sy[0] = 1.0F;
    sy[1] = 1.0F;
    cblas_saxpby(2, 2.0F, sx, 1, 3.0F, sy, 1);
    ASSERT_TRUE(compare_float_array(sy, (float[2]){5.0F, 7.0F}, 2, 1e-6F), "cblas_saxpby");

    double dx[2] = {1.0, 2.0};
    double dy[2] = {1.0, 1.0};
    daxpby(2, 2.0, dx, 1, 3.0, dy, 1);
    ASSERT_TRUE(compare_double_array(dy, (double[2]){5.0, 7.0}, 2, 1e-12), "daxpby");

    dy[0] = 1.0;
    dy[1] = 1.0;
    cblas_daxpby(2, 2.0, dx, 1, 3.0, dy, 1);
    ASSERT_TRUE(compare_double_array(dy, (double[2]){5.0, 7.0}, 2, 1e-12), "cblas_daxpby");

    float _Complex ca = fc(2.0F, 0.0F);
    float _Complex cb = fc(3.0F, 0.0F);
    float _Complex cx[2] = {fc(1.0F, 1.0F), fc(2.0F, 0.0F)};
    float _Complex cy[2] = {fc(1.0F, 0.0F), fc(1.0F, 0.0F)};
    caxpby(2, ca, cx, 1, cb, cy, 1);
    ASSERT_TRUE(cabsf(cy[0] - fc(5.0F, 2.0F)) < 1e-6F, "caxpby y0");
    ASSERT_TRUE(cabsf(cy[1] - fc(7.0F, 0.0F)) < 1e-6F, "caxpby y1");

    cy[0] = fc(1.0F, 0.0F);
    cy[1] = fc(1.0F, 0.0F);
    cblas_caxpby(2, &ca, cx, 1, &cb, cy, 1);
    ASSERT_TRUE(cabsf(cy[0] - fc(5.0F, 2.0F)) < 1e-6F, "cblas_caxpby y0");
    ASSERT_TRUE(cabsf(cy[1] - fc(7.0F, 0.0F)) < 1e-6F, "cblas_caxpby y1");

    double _Complex za = zc(2.0, 0.0);
    double _Complex zb = zc(3.0, 0.0);
    double _Complex zx[2] = {zc(1.0, 1.0), zc(2.0, 0.0)};
    double _Complex zy[2] = {zc(1.0, 0.0), zc(1.0, 0.0)};
    zaxpby(2, za, zx, 1, zb, zy, 1);
    ASSERT_TRUE(cabs(zy[0] - zc(5.0, 2.0)) < 1e-12, "zaxpby y0");
    ASSERT_TRUE(cabs(zy[1] - zc(7.0, 0.0)) < 1e-12, "zaxpby y1");

    zy[0] = zc(1.0, 0.0);
    zy[1] = zc(1.0, 0.0);
    cblas_zaxpby(2, &za, zx, 1, &zb, zy, 1);
    ASSERT_TRUE(cabs(zy[0] - zc(5.0, 2.0)) < 1e-12, "cblas_zaxpby y0");
    ASSERT_TRUE(cabs(zy[1] - zc(7.0, 0.0)) < 1e-12, "cblas_zaxpby y1");
}

static void test_batch_axpy_symbols(void) {
    TEST_CASE("batch axpy symbols");

    float sx[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float sy[4] = {10.0F, 20.0F, 30.0F, 40.0F};
    saxpy_batch(2, 1.0F, sx, 1, sy, 1, 2);
    ASSERT_TRUE(compare_float_array(sy, (float[4]){11.0F, 22.0F, 33.0F, 44.0F}, 4, 1e-6F), "saxpy_batch");

    sy[0] = 10.0F;
    sy[1] = 20.0F;
    sy[2] = 30.0F;
    sy[3] = 40.0F;
    cblas_saxpy_batch(2, 1.0F, sx, 1, sy, 1, 2);
    ASSERT_TRUE(compare_float_array(sy, (float[4]){11.0F, 22.0F, 33.0F, 44.0F}, 4, 1e-6F), "cblas_saxpy_batch");

    double dx[4] = {1.0, 2.0, 3.0, 4.0};
    double dy[4] = {10.0, 20.0, 30.0, 40.0};
    daxpy_batch(2, 1.0, dx, 1, dy, 1, 2);
    ASSERT_TRUE(compare_double_array(dy, (double[4]){11.0, 22.0, 33.0, 44.0}, 4, 1e-12), "daxpy_batch");

    dy[0] = 10.0;
    dy[1] = 20.0;
    dy[2] = 30.0;
    dy[3] = 40.0;
    cblas_daxpy_batch(2, 1.0, dx, 1, dy, 1, 2);
    ASSERT_TRUE(compare_double_array(dy, (double[4]){11.0, 22.0, 33.0, 44.0}, 4, 1e-12), "cblas_daxpy_batch");

    float _Complex ca = fc(1.0F, 0.0F);
    float _Complex cx[2] = {fc(1.0F, 1.0F), fc(2.0F, 0.0F)};
    float _Complex cy[2] = {fc(3.0F, 0.0F), fc(4.0F, 0.0F)};
    caxpy_batch(2, ca, cx, 1, cy, 1, 1);
    ASSERT_TRUE(cabsf(cy[0] - fc(4.0F, 1.0F)) < 1e-6F, "caxpy_batch y0");
    ASSERT_TRUE(cabsf(cy[1] - fc(6.0F, 0.0F)) < 1e-6F, "caxpy_batch y1");

    cy[0] = fc(3.0F, 0.0F);
    cy[1] = fc(4.0F, 0.0F);
    cblas_caxpy_batch(2, &ca, cx, 1, cy, 1, 1);
    ASSERT_TRUE(cabsf(cy[0] - fc(4.0F, 1.0F)) < 1e-6F, "cblas_caxpy_batch y0");
    ASSERT_TRUE(cabsf(cy[1] - fc(6.0F, 0.0F)) < 1e-6F, "cblas_caxpy_batch y1");

    double _Complex za = zc(1.0, 0.0);
    double _Complex zx[2] = {zc(1.0, 1.0), zc(2.0, 0.0)};
    double _Complex zy[2] = {zc(3.0, 0.0), zc(4.0, 0.0)};
    zaxpy_batch(2, za, zx, 1, zy, 1, 1);
    ASSERT_TRUE(cabs(zy[0] - zc(4.0, 1.0)) < 1e-12, "zaxpy_batch y0");
    ASSERT_TRUE(cabs(zy[1] - zc(6.0, 0.0)) < 1e-12, "zaxpy_batch y1");

    zy[0] = zc(3.0, 0.0);
    zy[1] = zc(4.0, 0.0);
    cblas_zaxpy_batch(2, &za, zx, 1, zy, 1, 1);
    ASSERT_TRUE(cabs(zy[0] - zc(4.0, 1.0)) < 1e-12, "cblas_zaxpy_batch y0");
    ASSERT_TRUE(cabs(zy[1] - zc(6.0, 0.0)) < 1e-12, "cblas_zaxpy_batch y1");
}

static void test_strided_symbols(void) {
    TEST_CASE("strided batch symbols");

    float sx[6] = {1.0F, 2.0F, 0.0F, 3.0F, 4.0F, 0.0F};
    float sy[6] = {10.0F, 20.0F, 0.0F, 30.0F, 40.0F, 0.0F};
    saxpy_batch_strided(2, 1.0F, sx, 1, 3, sy, 1, 3, 2);
    ASSERT_TRUE(compare_float_array(sy, (float[6]){11.0F, 22.0F, 0.0F, 33.0F, 44.0F, 0.0F}, 6, 1e-6F),
                "saxpy_batch_strided");

    sy[0] = 10.0F;
    sy[1] = 20.0F;
    sy[3] = 30.0F;
    sy[4] = 40.0F;
    cblas_saxpy_batch_strided(2, 1.0F, sx, 1, 3, sy, 1, 3, 2);
    ASSERT_TRUE(compare_float_array(sy, (float[6]){11.0F, 22.0F, 0.0F, 33.0F, 44.0F, 0.0F}, 6, 1e-6F),
                "cblas_saxpy_batch_strided");

    double dx[6] = {1.0, 2.0, 0.0, 3.0, 4.0, 0.0};
    double dy[6] = {10.0, 20.0, 0.0, 30.0, 40.0, 0.0};
    daxpy_batch_strided(2, 1.0, dx, 1, 3, dy, 1, 3, 2);
    ASSERT_TRUE(compare_double_array(dy, (double[6]){11.0, 22.0, 0.0, 33.0, 44.0, 0.0}, 6, 1e-12),
                "daxpy_batch_strided");

    dy[0] = 10.0;
    dy[1] = 20.0;
    dy[3] = 30.0;
    dy[4] = 40.0;
    cblas_daxpy_batch_strided(2, 1.0, dx, 1, 3, dy, 1, 3, 2);
    ASSERT_TRUE(compare_double_array(dy, (double[6]){11.0, 22.0, 0.0, 33.0, 44.0, 0.0}, 6, 1e-12),
                "cblas_daxpy_batch_strided");

    float _Complex ca = fc(1.0F, 0.0F);
    float _Complex cx[2] = {fc(1.0F, 1.0F), fc(2.0F, 0.0F)};
    float _Complex cy[2] = {fc(3.0F, 0.0F), fc(4.0F, 0.0F)};
    caxpy_batch_strided(2, ca, cx, 1, 2, cy, 1, 2, 1);
    ASSERT_TRUE(cabsf(cy[0] - fc(4.0F, 1.0F)) < 1e-6F, "caxpy_batch_strided y0");
    ASSERT_TRUE(cabsf(cy[1] - fc(6.0F, 0.0F)) < 1e-6F, "caxpy_batch_strided y1");

    cy[0] = fc(3.0F, 0.0F);
    cy[1] = fc(4.0F, 0.0F);
    cblas_caxpy_batch_strided(2, &ca, cx, 1, 2, cy, 1, 2, 1);
    ASSERT_TRUE(cabsf(cy[0] - fc(4.0F, 1.0F)) < 1e-6F, "cblas_caxpy_batch_strided y0");
    ASSERT_TRUE(cabsf(cy[1] - fc(6.0F, 0.0F)) < 1e-6F, "cblas_caxpy_batch_strided y1");

    double _Complex za = zc(1.0, 0.0);
    double _Complex zx[2] = {zc(1.0, 1.0), zc(2.0, 0.0)};
    double _Complex zy[2] = {zc(3.0, 0.0), zc(4.0, 0.0)};
    zaxpy_batch_strided(2, za, zx, 1, 2, zy, 1, 2, 1);
    ASSERT_TRUE(cabs(zy[0] - zc(4.0, 1.0)) < 1e-12, "zaxpy_batch_strided y0");
    ASSERT_TRUE(cabs(zy[1] - zc(6.0, 0.0)) < 1e-12, "zaxpy_batch_strided y1");

    zy[0] = zc(3.0, 0.0);
    zy[1] = zc(4.0, 0.0);
    cblas_zaxpy_batch_strided(2, &za, zx, 1, 2, zy, 1, 2, 1);
    ASSERT_TRUE(cabs(zy[0] - zc(4.0, 1.0)) < 1e-12, "cblas_zaxpy_batch_strided y0");
    ASSERT_TRUE(cabs(zy[1] - zc(6.0, 0.0)) < 1e-12, "cblas_zaxpy_batch_strided y1");
}

static void test_copy_batch_symbols(void) {
    TEST_CASE("copy batch symbols");

    float sx[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float sy[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    scopy_batch(2, sx, 1, sy, 1, 2);
    ASSERT_TRUE(compare_float_array(sy, sx, 4, 1e-6F), "scopy_batch");

    sy[0] = 0.0F;
    sy[1] = 0.0F;
    sy[2] = 0.0F;
    sy[3] = 0.0F;
    cblas_scopy_batch(2, sx, 1, sy, 1, 2);
    ASSERT_TRUE(compare_float_array(sy, sx, 4, 1e-6F), "cblas_scopy_batch");

    double dx[4] = {1.0, 2.0, 3.0, 4.0};
    double dy[4] = {0.0, 0.0, 0.0, 0.0};
    dcopy_batch(2, dx, 1, dy, 1, 2);
    ASSERT_TRUE(compare_double_array(dy, dx, 4, 1e-12), "dcopy_batch");

    dy[0] = 0.0;
    dy[1] = 0.0;
    dy[2] = 0.0;
    dy[3] = 0.0;
    cblas_dcopy_batch(2, dx, 1, dy, 1, 2);
    ASSERT_TRUE(compare_double_array(dy, dx, 4, 1e-12), "cblas_dcopy_batch");

    float _Complex cx[2] = {fc(1.0F, 1.0F), fc(2.0F, 0.0F)};
    float _Complex cy[2] = {fc(0.0F, 0.0F), fc(0.0F, 0.0F)};
    ccopy_batch(2, cx, 1, cy, 1, 1);
    ASSERT_TRUE(cabsf(cy[0] - cx[0]) < 1e-6F, "ccopy_batch y0");
    ASSERT_TRUE(cabsf(cy[1] - cx[1]) < 1e-6F, "ccopy_batch y1");

    cy[0] = fc(0.0F, 0.0F);
    cy[1] = fc(0.0F, 0.0F);
    cblas_ccopy_batch(2, cx, 1, cy, 1, 1);
    ASSERT_TRUE(cabsf(cy[0] - cx[0]) < 1e-6F, "cblas_ccopy_batch y0");
    ASSERT_TRUE(cabsf(cy[1] - cx[1]) < 1e-6F, "cblas_ccopy_batch y1");

    double _Complex zx[2] = {zc(1.0, 1.0), zc(2.0, 0.0)};
    double _Complex zy[2] = {zc(0.0, 0.0), zc(0.0, 0.0)};
    zcopy_batch(2, zx, 1, zy, 1, 1);
    ASSERT_TRUE(cabs(zy[0] - zx[0]) < 1e-12, "zcopy_batch y0");
    ASSERT_TRUE(cabs(zy[1] - zx[1]) < 1e-12, "zcopy_batch y1");

    zy[0] = zc(0.0, 0.0);
    zy[1] = zc(0.0, 0.0);
    cblas_zcopy_batch(2, zx, 1, zy, 1, 1);
    ASSERT_TRUE(cabs(zy[0] - zx[0]) < 1e-12, "cblas_zcopy_batch y0");
    ASSERT_TRUE(cabs(zy[1] - zx[1]) < 1e-12, "cblas_zcopy_batch y1");
}

static void test_copy_batch_strided_symbols(void) {
    TEST_CASE("copy batch strided symbols");

    float sx[6] = {1.0F, 2.0F, 0.0F, 3.0F, 4.0F, 0.0F};
    float sy[6] = {0.0F, 0.0F, 9.0F, 0.0F, 0.0F, 9.0F};
    scopy_batch_strided(2, sx, 1, 3, sy, 1, 3, 2);
    ASSERT_TRUE(compare_float_array(sy, (float[6]){1.0F, 2.0F, 9.0F, 3.0F, 4.0F, 9.0F}, 6, 1e-6F),
                "scopy_batch_strided");

    sy[0] = 0.0F;
    sy[1] = 0.0F;
    sy[2] = 9.0F;
    sy[3] = 0.0F;
    sy[4] = 0.0F;
    sy[5] = 9.0F;
    cblas_scopy_batch_strided(2, sx, 1, 3, sy, 1, 3, 2);
    ASSERT_TRUE(compare_float_array(sy, (float[6]){1.0F, 2.0F, 9.0F, 3.0F, 4.0F, 9.0F}, 6, 1e-6F),
                "cblas_scopy_batch_strided");

    double dx[6] = {1.0, 2.0, 0.0, 3.0, 4.0, 0.0};
    double dy[6] = {0.0, 0.0, 9.0, 0.0, 0.0, 9.0};
    dcopy_batch_strided(2, dx, 1, 3, dy, 1, 3, 2);
    ASSERT_TRUE(compare_double_array(dy, (double[6]){1.0, 2.0, 9.0, 3.0, 4.0, 9.0}, 6, 1e-12),
                "dcopy_batch_strided");

    dy[0] = 0.0;
    dy[1] = 0.0;
    dy[2] = 9.0;
    dy[3] = 0.0;
    dy[4] = 0.0;
    dy[5] = 9.0;
    cblas_dcopy_batch_strided(2, dx, 1, 3, dy, 1, 3, 2);
    ASSERT_TRUE(compare_double_array(dy, (double[6]){1.0, 2.0, 9.0, 3.0, 4.0, 9.0}, 6, 1e-12),
                "cblas_dcopy_batch_strided");

    float _Complex cx[2] = {fc(1.0F, 1.0F), fc(2.0F, 0.0F)};
    float _Complex cy[2] = {fc(0.0F, 0.0F), fc(0.0F, 0.0F)};
    ccopy_batch_strided(2, cx, 1, 2, cy, 1, 2, 1);
    ASSERT_TRUE(cabsf(cy[0] - cx[0]) < 1e-6F, "ccopy_batch_strided y0");
    ASSERT_TRUE(cabsf(cy[1] - cx[1]) < 1e-6F, "ccopy_batch_strided y1");

    cy[0] = fc(0.0F, 0.0F);
    cy[1] = fc(0.0F, 0.0F);
    cblas_ccopy_batch_strided(2, cx, 1, 2, cy, 1, 2, 1);
    ASSERT_TRUE(cabsf(cy[0] - cx[0]) < 1e-6F, "cblas_ccopy_batch_strided y0");
    ASSERT_TRUE(cabsf(cy[1] - cx[1]) < 1e-6F, "cblas_ccopy_batch_strided y1");

    double _Complex zx[2] = {zc(1.0, 1.0), zc(2.0, 0.0)};
    double _Complex zy[2] = {zc(0.0, 0.0), zc(0.0, 0.0)};
    zcopy_batch_strided(2, zx, 1, 2, zy, 1, 2, 1);
    ASSERT_TRUE(cabs(zy[0] - zx[0]) < 1e-12, "zcopy_batch_strided y0");
    ASSERT_TRUE(cabs(zy[1] - zx[1]) < 1e-12, "zcopy_batch_strided y1");

    zy[0] = zc(0.0, 0.0);
    zy[1] = zc(0.0, 0.0);
    cblas_zcopy_batch_strided(2, zx, 1, 2, zy, 1, 2, 1);
    ASSERT_TRUE(cabs(zy[0] - zx[0]) < 1e-12, "cblas_zcopy_batch_strided y0");
    ASSERT_TRUE(cabs(zy[1] - zx[1]) < 1e-12, "cblas_zcopy_batch_strided y1");
}

static void test_axpby_boundary_conditions(void) {
    TEST_CASE("axpby boundary conditions");

    float sx_guard[3] = {1.0F, 2.0F, 3.0F};
    float sy_guard[3] = {4.0F, 5.0F, 6.0F};
    saxpby(0, 2.0F, sx_guard, 1, 3.0F, sy_guard, 1);
    ASSERT_TRUE(compare_float_array(sy_guard, (float[3]){4.0F, 5.0F, 6.0F}, 3, 0.0F), "saxpby n=0 no-op");

    float sx_neg[3] = {1.0F, 2.0F, 3.0F};
    float sy_neg[3] = {10.0F, 20.0F, 30.0F};
    saxpby(3, 2.0F, sx_neg, -1, 1.0F, sy_neg, -1);
    ASSERT_TRUE(compare_float_array(sy_neg, (float[3]){12.0F, 24.0F, 36.0F}, 3, 1e-6F), "saxpby negative increments");

    sy_neg[0] = 10.0F;
    sy_neg[1] = 20.0F;
    sy_neg[2] = 30.0F;
    cblas_saxpby(3, 2.0F, sx_neg, -1, 1.0F, sy_neg, -1);
    ASSERT_TRUE(compare_float_array(sy_neg, (float[3]){12.0F, 24.0F, 36.0F}, 3, 1e-6F),
                "cblas_saxpby negative increments");

    double dx_scale[3] = {1.0, 2.0, 3.0};
    double dy_scale[3] = {10.0, 20.0, 30.0};
    daxpby(3, 0.0, dx_scale, 1, -2.0, dy_scale, 1);
    ASSERT_TRUE(compare_double_array(dy_scale, (double[3]){-20.0, -40.0, -60.0}, 3, 1e-12), "daxpby beta-only path");

    float _Complex ca = fc(1.0F, -1.0F);
    float _Complex cb = fc(0.5F, 0.25F);
    float _Complex cx[3] = {fc(1.0F, 2.0F), fc(-1.0F, 0.0F), fc(0.5F, -0.5F)};
    float _Complex cy[3] = {fc(3.0F, 1.0F), fc(0.0F, 1.0F), fc(-2.0F, 2.0F)};
    caxpby(3, ca, cx, -1, cb, cy, -1);
    ASSERT_TRUE(ieee_equal_complex_float(cy[0], fc(4.25F, 2.25F), 1e-6F), "caxpby negative inc y0");
    ASSERT_TRUE(ieee_equal_complex_float(cy[1], fc(-1.25F, 1.5F), 1e-6F), "caxpby negative inc y1");
    ASSERT_TRUE(ieee_equal_complex_float(cy[2], fc(-1.5F, -0.5F), 1e-6F), "caxpby negative inc y2");
}

static void test_batched_layout_edge_cases(void) {
    TEST_CASE("batched layout edge cases");

    float sx_guard[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float sy_guard[4] = {7.0F, 8.0F, 9.0F, 10.0F};
    saxpy_batch(2, 1.0F, sx_guard, 1, sy_guard, 1, 0);
    ASSERT_TRUE(compare_float_array(sy_guard, (float[4]){7.0F, 8.0F, 9.0F, 10.0F}, 4, 0.0F),
                "saxpy_batch batch_count=0 no-op");

    float sx_stride[8] = {1.0F, 99.0F, 2.0F, 99.0F, 3.0F, 99.0F, 4.0F, 99.0F};
    float sy_stride[8] = {10.0F, 77.0F, 20.0F, 77.0F, 30.0F, 77.0F, 40.0F, 77.0F};
    saxpy_batch(2, 1.0F, sx_stride, 2, sy_stride, 2, 2);
    ASSERT_TRUE(
        compare_float_array(sy_stride, (float[8]){11.0F, 77.0F, 22.0F, 77.0F, 33.0F, 77.0F, 44.0F, 77.0F}, 8, 1e-6F),
        "saxpy_batch non-unit increments preserve guards");

    float scopy_x[8] = {5.0F, 55.0F, 6.0F, 55.0F, 7.0F, 55.0F, 8.0F, 55.0F};
    float scopy_y[8] = {-1.0F, 88.0F, -2.0F, 88.0F, -3.0F, 88.0F, -4.0F, 88.0F};
    scopy_batch(2, scopy_x, 2, scopy_y, 2, 2);
    ASSERT_TRUE(compare_float_array(scopy_y, (float[8]){5.0F, 88.0F, 6.0F, 88.0F, 7.0F, 88.0F, 8.0F, 88.0F}, 8, 1e-6F),
                "scopy_batch non-unit increments preserve guards");

    double dx_stride[10] = {1.0, 42.0, 2.0, 42.0, 42.0, 3.0, 42.0, 4.0, 42.0, 42.0};
    double dy_stride[10] = {10.0, 77.0, 20.0, 77.0, 77.0, 30.0, 77.0, 40.0, 77.0, 77.0};
    daxpy_batch_strided(2, 1.0, dx_stride, 2, 5, dy_stride, 2, 5, 2);
    ASSERT_TRUE(compare_double_array(
                    dy_stride, (double[10]){11.0, 77.0, 22.0, 77.0, 77.0, 33.0, 77.0, 44.0, 77.0, 77.0}, 10, 1e-12),
                "daxpy_batch_strided non-unit increments preserve guards");

    float ccopy_x_reim[8] = {0};
    float ccopy_y_reim[8] = {0};
    float _Complex *ccopy_x = (float _Complex *)ccopy_x_reim;
    float _Complex *ccopy_y = (float _Complex *)ccopy_y_reim;
    ccopy_x[0] = fc(1.0F, 1.0F);
    ccopy_x[1] = fc(9.0F, 9.0F);
    ccopy_x[2] = fc(2.0F, 2.0F);
    ccopy_x[3] = fc(9.0F, 9.0F);
    ccopy_x[4] = fc(3.0F, 3.0F);
    ccopy_x[5] = fc(9.0F, 9.0F);
    ccopy_x[6] = fc(4.0F, 4.0F);
    ccopy_x[7] = fc(9.0F, 9.0F);
    ccopy_y[0] = fc(-1.0F, 0.0F);
    ccopy_y[1] = fc(8.0F, 8.0F);
    ccopy_y[2] = fc(-2.0F, 0.0F);
    ccopy_y[3] = fc(8.0F, 8.0F);
    ccopy_y[4] = fc(-3.0F, 0.0F);
    ccopy_y[5] = fc(8.0F, 8.0F);
    ccopy_y[6] = fc(-4.0F, 0.0F);
    ccopy_y[7] = fc(8.0F, 8.0F);
    ccopy_batch(2, ccopy_x, 2, ccopy_y, 2, 2);
    ASSERT_TRUE(ieee_equal_complex_float(ccopy_y[0], fc(1.0F, 1.0F), 1e-6F), "ccopy_batch guard y0");
    ASSERT_TRUE(ieee_equal_complex_float(ccopy_y[1], fc(8.0F, 8.0F), 1e-6F), "ccopy_batch guard y1");
    ASSERT_TRUE(ieee_equal_complex_float(ccopy_y[2], fc(2.0F, 2.0F), 1e-6F), "ccopy_batch guard y2");
    ASSERT_TRUE(ieee_equal_complex_float(ccopy_y[3], fc(8.0F, 8.0F), 1e-6F), "ccopy_batch guard y3");
    ASSERT_TRUE(ieee_equal_complex_float(ccopy_y[4], fc(3.0F, 3.0F), 1e-6F), "ccopy_batch guard y4");
    ASSERT_TRUE(ieee_equal_complex_float(ccopy_y[5], fc(8.0F, 8.0F), 1e-6F), "ccopy_batch guard y5");
    ASSERT_TRUE(ieee_equal_complex_float(ccopy_y[6], fc(4.0F, 4.0F), 1e-6F), "ccopy_batch guard y6");
    ASSERT_TRUE(ieee_equal_complex_float(ccopy_y[7], fc(8.0F, 8.0F), 1e-6F), "ccopy_batch guard y7");
}

int main(void) {
    TEST_SUITE("BLAS L1 axpby/batch extension tests");
    test_axpby_symbols();
    test_batch_axpy_symbols();
    test_strided_symbols();
    test_copy_batch_symbols();
    test_copy_batch_strided_symbols();
    test_axpby_boundary_conditions();
    test_batched_layout_edge_cases();
    print_test_summary("axpby_batch_ext");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
