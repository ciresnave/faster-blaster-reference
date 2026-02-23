/* Test for cposv_ */
#include "../test_common.h"
#include <stdio.h>

extern void cposv_(char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb, int *info);

static void test_cposv_basic(void) {
    TEST_SUITE("cposv_ basic");
    TEST_CASE("Solve 2x2 complex Hermitian SPD diagonal system");
    {
        /*
         * A = [[4+0i, 0+0i], [0+0i, 4+0i]] (Hermitian SPD diagonal)
         * uplo='U', n=2, lda=2, nrhs=1
         * Column-major upper: a = {4+0i, 0+0i, 0+0i, 4+0i}
         * b = [2+0i, 4+0i], expected x = [0.5+0i, 1.0+0i]
         */
        char uplo = 'U';
        int n = 2, nrhs = 1, lda = 2, ldb = 2, info = 0;
        float _Complex a[4] = {4.0f + 0.0fi, 0.0f + 0.0fi, 0.0f + 0.0fi, 4.0f + 0.0fi};
        float _Complex b[2] = {2.0f + 0.0fi, 4.0f + 0.0fi};

        cposv_(&uplo, &n, &nrhs, a, &lda, b, &ldb, &info);

        ASSERT_TRUE(info == 0, "cposv_ returned info==0");

        /* Verify: x[0] ~ 0.5, x[1] ~ 1.0 (real parts) */
        float re0 = __real__ b[0];
        float re1 = __real__ b[1];
        float im0 = __imag__ b[0];
        float im1 = __imag__ b[1];
        ASSERT_TRUE(re0 > 0.49f && re0 < 0.51f, "cposv_ x[0] real part ~ 0.5");
        ASSERT_TRUE(re1 > 0.99f && re1 < 1.01f, "cposv_ x[1] real part ~ 1.0");
        ASSERT_TRUE(im0 > -1e-5f && im0 < 1e-5f, "cposv_ x[0] imag part ~ 0");
        ASSERT_TRUE(im1 > -1e-5f && im1 < 1e-5f, "cposv_ x[1] imag part ~ 0");
    }
}

int main(void) {
    srand(42);
    test_cposv_basic();
    print_test_summary("cposv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
