/* Test for dsytf2_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dsytf2_(const char *uplo, const int *n, double *A, const int *lda, int *ipiv, int *info);

static void test_dsytf2_basic(void) {
    TEST_SUITE("dsytf2_ basic");

    TEST_CASE("n=0 quick return preserves inputs");
    {
        char uplo = 'L';
        int n = 0;
        int lda = 1;
        int ipiv[2] = {7, 9};
        int info = -1;
        double a[4] = {1.0, 2.0, 3.0, 4.0};

        dsytf2_(&uplo, &n, a, &lda, ipiv, &info);

        ASSERT_EQ_INT(0, info, "dsytf2 zero-size info");
        ASSERT_EQ_INT(7, ipiv[0], "dsytf2 zero-size ipiv0");
        ASSERT_EQ_INT(9, ipiv[1], "dsytf2 zero-size ipiv1");
        ASSERT_EQ_DBL(a[0], 1.0, 0.0, "dsytf2 zero-size a0");
        ASSERT_EQ_DBL(a[1], 2.0, 0.0, "dsytf2 zero-size a1");
        ASSERT_EQ_DBL(a[2], 3.0, 0.0, "dsytf2 zero-size a2");
        ASSERT_EQ_DBL(a[3], 4.0, 0.0, "dsytf2 zero-size a3");
    }

    TEST_CASE("lower path scales the column and updates trailing diagonal");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int ipiv[2] = {0, 0};
        int info = -1;
        double a[4] = {4.0, 2.0, 2.0, 3.0};

        dsytf2_(&uplo, &n, a, &lda, ipiv, &info);

        ASSERT_EQ_INT(0, info, "dsytf2 lower info");
        ASSERT_EQ_INT(1, ipiv[0], "dsytf2 lower ipiv0");
        ASSERT_EQ_INT(2, ipiv[1], "dsytf2 lower ipiv1");
        ASSERT_EQ_DBL(a[0], 4.0, 0.0, "dsytf2 lower a00");
        ASSERT_EQ_DBL(a[1], 0.5, 1.0E-12, "dsytf2 lower a10 scaled");
        ASSERT_EQ_DBL(a[2], 2.0, 0.0, "dsytf2 lower upper entry preserved");
        ASSERT_EQ_DBL(a[3], 2.9375, 1.0E-12, "dsytf2 lower a11 updated");
    }

    TEST_CASE("upper selector is ignored and still follows the lower-path update");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int ipiv[2] = {0, 0};
        int info = -1;
        double a[4] = {4.0, 2.0, 9.0, 3.0};

        dsytf2_(&uplo, &n, a, &lda, ipiv, &info);

        ASSERT_EQ_INT(0, info, "dsytf2 upper-ignored info");
        ASSERT_EQ_INT(1, ipiv[0], "dsytf2 upper-ignored ipiv0");
        ASSERT_EQ_INT(2, ipiv[1], "dsytf2 upper-ignored ipiv1");
        ASSERT_EQ_DBL(a[0], 4.0, 0.0, "dsytf2 upper-ignored a00");
        ASSERT_EQ_DBL(a[1], 0.5, 1.0E-12, "dsytf2 upper-ignored a10 scaled");
        ASSERT_EQ_DBL(a[2], 9.0, 0.0, "dsytf2 upper-ignored upper entry preserved");
        ASSERT_EQ_DBL(a[3], 2.9375, 1.0E-12, "dsytf2 upper-ignored a11 updated");
    }
}

int main(void) {
    srand(42);
    test_dsytf2_basic();
    print_test_summary("dsytf2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
