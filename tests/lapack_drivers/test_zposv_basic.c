/* Test for zposv_ */
#include "../test_common.h"
#include <stdio.h>

extern void zposv_(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b, int *ldb,
                   int *info);

static void test_zposv_basic(void) {
    TEST_SUITE("zposv_ basic");
    TEST_CASE("Solve 2x2 complex Hermitian SPD diagonal system (double complex)");
    {
        /*
         * A = [[4+0i, 0+0i], [0+0i, 4+0i]] (Hermitian SPD diagonal)
         * uplo='U', n=2, lda=2, nrhs=1
         * Column-major: a = {4+0i, 0+0i, 0+0i, 4+0i}
         * b = [2+0i, 4+0i], expected x = [0.5+0i, 1.0+0i]
         */
        char uplo = 'U';
        int n = 2, nrhs = 1, lda = 2, ldb = 2, info = 0;
        double _Complex a[4] = {4.0 + 0.0i, 0.0 + 0.0i, 0.0 + 0.0i, 4.0 + 0.0i};
        double _Complex b[2] = {2.0 + 0.0i, 4.0 + 0.0i};

        zposv_(&uplo, &n, &nrhs, a, &lda, b, &ldb, &info);

        ASSERT_TRUE(info == 0, "zposv_ returned info==0");

        double re0 = __real__ b[0];
        double re1 = __real__ b[1];
        double im0 = __imag__ b[0];
        double im1 = __imag__ b[1];
        ASSERT_TRUE(re0 > 0.499 && re0 < 0.501, "zposv_ x[0] real part ~ 0.5");
        ASSERT_TRUE(re1 > 0.999 && re1 < 1.001, "zposv_ x[1] real part ~ 1.0");
        ASSERT_TRUE(im0 > -1e-10 && im0 < 1e-10, "zposv_ x[0] imag part ~ 0");
        ASSERT_TRUE(im1 > -1e-10 && im1 < 1e-10, "zposv_ x[1] imag part ~ 0");
    }
}

int main(void) {
    srand(42);
    test_zposv_basic();
    print_test_summary("zposv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
