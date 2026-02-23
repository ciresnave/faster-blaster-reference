/* Individual test for zrot_ (double complex Givens rotation, real c and complex s) */
#include "../test_common.h"
#include <stdio.h>

extern void zrot_(int *n, double _Complex *zx, int *incx, double _Complex *zy, int *incy, const double *c, const double _Complex *s);

static void test_zrot_basic(void) {
    TEST_SUITE("zrot_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    zrot_(&_iv0, NULL, &_iv1, NULL, &_iv2, NULL, NULL);
    ASSERT_TRUE(1, "zrot_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zrot_basic();
    print_test_summary("zrot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
