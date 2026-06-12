#include "../test_common.h"
#include "scalapack_reference.h"

static void test_psgeqrf_basic(void) {
    TEST_CASE("psgeqrf");
    {
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        float a[1] = {4.0F};
        float tau[1] = {-1.0F};
        float work[1] = {0.0F};

        psgeqrf_(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "psgeqrf info");
        ASSERT_EQ_FLT(a[0], 4.0F, 1.0e-5F, "psgeqrf factor");
        ASSERT_EQ_FLT(tau[0], 0.0F, 1.0e-5F, "psgeqrf tau");
    }
}

static void test_pdgeqrf_basic(void) {
    TEST_CASE("pdgeqrf");
    {
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        double a[1] = {4.0};
        double tau[1] = {-1.0};
        double work[1] = {0.0};

        pdgeqrf_(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "pdgeqrf info");
        ASSERT_EQ_DBL(a[0], 4.0, 1.0e-12, "pdgeqrf factor");
        ASSERT_EQ_DBL(tau[0], 0.0, 1.0e-12, "pdgeqrf tau");
    }
}

static void test_pcgeqrf_basic(void) {
    TEST_CASE("pcgeqrf");
    {
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex tau[1] = {-1.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};

        pcgeqrf_(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "pcgeqrf info");
        ASSERT_EQ_FLT(crealf(a[0]), -4.0F, 1.0e-5F, "pcgeqrf factor real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "pcgeqrf factor imag");
        ASSERT_EQ_FLT(crealf(tau[0]), 2.0F, 1.0e-5F, "pcgeqrf tau real");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 1.0e-5F, "pcgeqrf tau imag");
    }
}

static void test_pzgeqrf_basic(void) {
    TEST_CASE("pzgeqrf");
    {
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {-1.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        pzgeqrf_(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "pzgeqrf info");
        ASSERT_EQ_DBL(creal(a[0]), -4.0, 1.0e-12, "pzgeqrf factor real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "pzgeqrf factor imag");
        ASSERT_EQ_DBL(creal(tau[0]), 2.0, 1.0e-12, "pzgeqrf tau real");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 1.0e-12, "pzgeqrf tau imag");
    }
}

static void test_pcgeru_basic(void) {
    TEST_CASE("pcgeru");
    {
        int m = 1;
        int n = 1;
        int ix = 1;
        int jx = 1;
        int iy = 1;
        int jy = 1;
        int ia = 1;
        int ja = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int desca[9] = {0};
        int incx = 1;
        int incy = 1;
        float _Complex alpha = 1.0F + 0.0F * _Complex_I;
        float _Complex x[1] = {1.0F + 1.0F * _Complex_I};
        float _Complex y[1] = {2.0F + 3.0F * _Complex_I};
        float _Complex a[1] = {0.0F + 0.0F * _Complex_I};

        pcgeru_(&m, &n, &alpha, x, &ix, &jx, descx, &incx,
                y, &iy, &jy, descy, &incy, a, &ia, &ja, desca);

        ASSERT_EQ_FLT(crealf(a[0]), -1.0F, 1.0e-5F, "pcgeru result real");
        ASSERT_EQ_FLT(cimagf(a[0]), 5.0F, 1.0e-5F, "pcgeru result imag");
    }
}

static void test_pcgerc_basic(void) {
    TEST_CASE("pcgerc");
    {
        int m = 1;
        int n = 1;
        int ix = 1;
        int jx = 1;
        int iy = 1;
        int jy = 1;
        int ia = 1;
        int ja = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int desca[9] = {0};
        int incx = 1;
        int incy = 1;
        float _Complex alpha = 1.0F + 0.0F * _Complex_I;
        float _Complex x[1] = {1.0F + 1.0F * _Complex_I};
        float _Complex y[1] = {2.0F + 3.0F * _Complex_I};
        float _Complex a[1] = {0.0F + 0.0F * _Complex_I};

        pcgerc_(&m, &n, &alpha, x, &ix, &jx, descx, &incx,
                y, &iy, &jy, descy, &incy, a, &ia, &ja, desca);

        ASSERT_EQ_FLT(crealf(a[0]), 5.0F, 1.0e-5F, "pcgerc result real");
        ASSERT_EQ_FLT(cimagf(a[0]), -1.0F, 1.0e-5F, "pcgerc result imag");
    }
}

static void test_pzgeru_basic(void) {
    TEST_CASE("pzgeru");
    {
        int m = 1;
        int n = 1;
        int ix = 1;
        int jx = 1;
        int iy = 1;
        int jy = 1;
        int ia = 1;
        int ja = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int desca[9] = {0};
        int incx = 1;
        int incy = 1;
        double _Complex alpha = 1.0 + 0.0 * _Complex_I;
        double _Complex x[1] = {1.0 + 1.0 * _Complex_I};
        double _Complex y[1] = {2.0 + 3.0 * _Complex_I};
        double _Complex a[1] = {0.0 + 0.0 * _Complex_I};

        pzgeru_(&m, &n, &alpha, x, &ix, &jx, descx, &incx,
                y, &iy, &jy, descy, &incy, a, &ia, &ja, desca);

        ASSERT_EQ_DBL(creal(a[0]), -1.0, 1.0e-12, "pzgeru result real");
        ASSERT_EQ_DBL(cimag(a[0]), 5.0, 1.0e-12, "pzgeru result imag");
    }
}

static void test_pzgerc_basic(void) {
    TEST_CASE("pzgerc");
    {
        int m = 1;
        int n = 1;
        int ix = 1;
        int jx = 1;
        int iy = 1;
        int jy = 1;
        int ia = 1;
        int ja = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int desca[9] = {0};
        int incx = 1;
        int incy = 1;
        double _Complex alpha = 1.0 + 0.0 * _Complex_I;
        double _Complex x[1] = {1.0 + 1.0 * _Complex_I};
        double _Complex y[1] = {2.0 + 3.0 * _Complex_I};
        double _Complex a[1] = {0.0 + 0.0 * _Complex_I};

        pzgerc_(&m, &n, &alpha, x, &ix, &jx, descx, &incx,
                y, &iy, &jy, descy, &incy, a, &ia, &ja, desca);

        ASSERT_EQ_DBL(creal(a[0]), 5.0, 1.0e-12, "pzgerc result real");
        ASSERT_EQ_DBL(cimag(a[0]), -1.0, 1.0e-12, "pzgerc result imag");
    }
}

int main(void) {
    TEST_SUITE("ScaLAPACK GEQRF/GERC/GERU direct");

    reset_test_stats();

    test_psgeqrf_basic();
    test_pdgeqrf_basic();
    test_pcgeqrf_basic();
    test_pzgeqrf_basic();
    test_pcgeru_basic();
    test_pcgerc_basic();
    test_pzgeru_basic();
    test_pzgerc_basic();

    print_test_summary("ScaLAPACK GEQRF/GERC/GERU direct");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}