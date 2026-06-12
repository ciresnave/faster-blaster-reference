/* Test for sgetf2_ - smoke test */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_sgetf2_basic(void) {
    TEST_SUITE("sgetf2_ basic");

    TEST_CASE("quick return with zero rows leaves the matrix unchanged");
    {
        int m = 0;
        int n = 2;
        int lda = 1;
        int lwork = 0;
        int info = -1;
        float a[2] = {7.0F, 8.0F};
        float work[1] = {9.0F};

        sgetf2_(&m, &n, a, &lda, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "sgetf2_ quick return succeeds");
        ASSERT_EQ_FLT(a[0], 7.0F, 0.0F, "sgetf2_ quick return preserves first entry");
        ASSERT_EQ_FLT(a[1], 8.0F, 0.0F, "sgetf2_ quick return preserves second entry");
    }

    TEST_CASE("computes a 2x2 LU factorization without pivoting");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        int lwork = 0;
        int info = -1;
        float a[4] = {2.0F, 4.0F, 1.0F, 3.0F};
        float work[1] = {0.0F};

        sgetf2_(&m, &n, a, &lda, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "sgetf2_ factorization succeeds");
        ASSERT_EQ_FLT(a[0], 2.0F, 1.0E-6F, "sgetf2_ stores U(0,0)");
        ASSERT_EQ_FLT(a[1], 2.0F, 1.0E-6F, "sgetf2_ stores multiplier L(1,0)");
        ASSERT_EQ_FLT(a[2], 1.0F, 1.0E-6F, "sgetf2_ stores U(0,1)");
        ASSERT_EQ_FLT(a[3], 1.0F, 1.0E-6F, "sgetf2_ stores U(1,1)");
    }

    TEST_CASE("reports a zero pivot after updating the trailing submatrix");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        int lwork = 0;
        int info = -1;
        float a[4] = {1.0F, 1.0F, 1.0F, 1.0F};
        float work[1] = {0.0F};

        sgetf2_(&m, &n, a, &lda, work, &lwork, &info);

        ASSERT_EQ_INT(2, info, "sgetf2_ reports the second pivot failure");
        ASSERT_EQ_FLT(a[0], 1.0F, 1.0E-6F, "sgetf2_ preserves the first pivot");
        ASSERT_EQ_FLT(a[1], 1.0F, 1.0E-6F, "sgetf2_ stores the first multiplier before failing");
        ASSERT_EQ_FLT(a[3], 0.0F, 1.0E-6F, "sgetf2_ updates the trailing pivot to zero before failing");
    }
}

int main(void) {
    srand(42);
    test_sgetf2_basic();
    print_test_summary("sgetf2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
