/* Test for cpertb_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void cpertb_(int *n, float _Complex *a, int *lda, float *pertval);

static void test_cpertb_basic(void) {
    TEST_SUITE("cpertb_ basic");

    TEST_CASE("adds the perturbation to diagonal entries only");
    {
        int n = 2;
        int lda = 2;
        float pertval = 0.5F;
        float _Complex a[4] = {0};

        __real__ a[0] = 1.0F;
        __imag__ a[0] = 2.0F;
        __real__ a[1] = 3.0F;
        __imag__ a[1] = 4.0F;
        __real__ a[2] = 5.0F;
        __imag__ a[2] = 6.0F;
        __real__ a[3] = 7.0F;
        __imag__ a[3] = 8.0F;

        cpertb_(&n, a, &lda, &pertval);
        ASSERT_EQ_FLT(__real__ a[0], 1.5F, 1.0e-6F, "diag 0 real");
        ASSERT_EQ_FLT(__imag__ a[0], 2.0F, 1.0e-6F, "diag 0 imag");
        ASSERT_EQ_FLT(__real__ a[3], 7.5F, 1.0e-6F, "diag 1 real");
        ASSERT_EQ_FLT(__imag__ a[3], 8.0F, 1.0e-6F, "diag 1 imag");
        ASSERT_EQ_FLT(__real__ a[1], 3.0F, 1.0e-6F, "off-diagonal unchanged");
        ASSERT_EQ_FLT(__real__ a[2], 5.0F, 1.0e-6F, "off-diagonal unchanged 2");
    }

    TEST_CASE("zero size leaves matrix unchanged");
    {
        int n = 0;
        int lda = 1;
        float pertval = 1.0F;
        float _Complex a[1] = {0};

        __real__ a[0] = 8.0F;
        __imag__ a[0] = 9.0F;

        cpertb_(&n, a, &lda, &pertval);
        ASSERT_EQ_FLT(__real__ a[0], 8.0F, 1.0e-6F, "zero n real");
        ASSERT_EQ_FLT(__imag__ a[0], 9.0F, 1.0e-6F, "zero n imag");
    }
}

int main(void) {
    srand(42);
    test_cpertb_basic();
    print_test_summary("cpertb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
