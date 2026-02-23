/* Individual test for crot_ (complex Givens rotation, real c and complex s) */
#include "../test_common.h"
#include <stdio.h>

extern void crot_(int *n, float _Complex *cx, int *incx, float _Complex *cy, int *incy, const float *c, const float _Complex *s);

static void test_crot_basic(void) {
    TEST_SUITE("crot_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    crot_(&_iv0, NULL, &_iv1, NULL, &_iv2, NULL, NULL);
    ASSERT_TRUE(1, "crot_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_crot_basic();
    print_test_summary("crot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
