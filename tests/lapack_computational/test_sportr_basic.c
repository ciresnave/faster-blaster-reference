/* Test for sportr_ - smoke test */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_sportr_basic(void) {
    TEST_SUITE("sportr_ basic");

    TEST_CASE("quick return with zero rows leaves buffers unchanged");
    {
        int m = 0;
        int n = 2;
        int k = 1;
        int lda = 2;
        int lwork = 0;
        int info = -1;
        float a[4] = {7.0F, 8.0F, 9.0F, 10.0F};
        float tau[1] = {3.0F};
        float work[1] = {5.0F};

        sportr_(&m, &n, &k, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "sportr_ quick return succeeds");
        ASSERT_EQ_FLT(a[0], 7.0F, 0.0F, "sportr_ quick return preserves A(0)");
        ASSERT_EQ_FLT(work[0], 5.0F, 0.0F, "sportr_ quick return preserves work");
    }

    TEST_CASE("workspace query reports m times n");
    {
        int m = 2;
        int n = 3;
        int k = 1;
        int lda = 3;
        int lwork = -1;
        int info = -1;
        float a[9] = {0.0F};
        float tau[1] = {0.0F};
        float work[1] = {-1.0F};

        sportr_(&m, &n, &k, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "sportr_ workspace query succeeds");
        ASSERT_EQ_FLT(work[0], 6.0F, 0.0F, "sportr_ workspace query reports m*n");
    }

    TEST_CASE("fills the active rectangular block with an identity matrix");
    {
        int m = 2;
        int n = 3;
        int k = 1;
        int lda = 3;
        int lwork = 4;
        int info = -1;
        float a[9] = {9.0F, 9.0F, 90.0F, 8.0F, 8.0F, 80.0F, 7.0F, 7.0F, 70.0F};
        float tau[1] = {2.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        sportr_(&m, &n, &k, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "sportr_ identity generation succeeds");
        ASSERT_EQ_FLT(a[0], 1.0F, 0.0F, "sportr_ sets column 0 row 0");
        ASSERT_EQ_FLT(a[1], 0.0F, 0.0F, "sportr_ clears column 0 row 1");
        ASSERT_EQ_FLT(a[2], 90.0F, 0.0F, "sportr_ preserves column 0 padding row");
        ASSERT_EQ_FLT(a[3], 0.0F, 0.0F, "sportr_ clears column 1 row 0");
        ASSERT_EQ_FLT(a[4], 1.0F, 0.0F, "sportr_ sets column 1 row 1");
        ASSERT_EQ_FLT(a[5], 80.0F, 0.0F, "sportr_ preserves column 1 padding row");
        ASSERT_EQ_FLT(a[6], 0.0F, 0.0F, "sportr_ clears column 2 row 0");
        ASSERT_EQ_FLT(a[7], 0.0F, 0.0F, "sportr_ clears column 2 row 1");
        ASSERT_EQ_FLT(a[8], 70.0F, 0.0F, "sportr_ preserves column 2 padding row");
    }
}

int main(void) {
    srand(42);
    test_sportr_basic();
    print_test_summary("sportr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
