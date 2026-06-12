#include "../test_common.h"
#include "scalapack_reference.h"

static void test_pcgerc_basic_rank_one_update(void) {
    TEST_SUITE("pcgerc basic");
    TEST_CASE("pcgerc applies the expected conjugated complex outer product");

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

int main(void) {
    reset_test_stats();
    test_pcgerc_basic_rank_one_update();
    print_test_summary("pcgerc basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}