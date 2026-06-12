/* Test for dportr_ - smoke test */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_dportr_basic(void) {
    TEST_SUITE("dportr_ basic");

    TEST_CASE("quick return with zero rows leaves buffers unchanged");
    {
        int m = 0;
        int n = 2;
        int k = 1;
        int lda = 2;
        int lwork = 0;
        int info = -1;
        double a[4] = {7.0, 8.0, 9.0, 10.0};
        double tau[1] = {3.0};
        double work[1] = {5.0};

        dportr_(&m, &n, &k, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "dportr_ quick return succeeds");
        ASSERT_EQ_DBL(a[0], 7.0, 0.0, "dportr_ quick return preserves A(0)");
        ASSERT_EQ_DBL(work[0], 5.0, 0.0, "dportr_ quick return preserves work");
    }

    TEST_CASE("workspace query reports m times n");
    {
        int m = 2;
        int n = 3;
        int k = 1;
        int lda = 3;
        int lwork = -1;
        int info = -1;
        double a[9] = {0.0};
        double tau[1] = {0.0};
        double work[1] = {-1.0};

        dportr_(&m, &n, &k, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "dportr_ workspace query succeeds");
        ASSERT_EQ_DBL(work[0], 6.0, 0.0, "dportr_ workspace query reports m*n");
    }

    TEST_CASE("fills the active rectangular block with an identity matrix");
    {
        int m = 2;
        int n = 3;
        int k = 1;
        int lda = 3;
        int lwork = 4;
        int info = -1;
        double a[9] = {9.0, 9.0, 90.0, 8.0, 8.0, 80.0, 7.0, 7.0, 70.0};
        double tau[1] = {2.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};

        dportr_(&m, &n, &k, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "dportr_ identity generation succeeds");
        ASSERT_EQ_DBL(a[0], 1.0, 0.0, "dportr_ sets column 0 row 0");
        ASSERT_EQ_DBL(a[1], 0.0, 0.0, "dportr_ clears column 0 row 1");
        ASSERT_EQ_DBL(a[2], 90.0, 0.0, "dportr_ preserves column 0 padding row");
        ASSERT_EQ_DBL(a[3], 0.0, 0.0, "dportr_ clears column 1 row 0");
        ASSERT_EQ_DBL(a[4], 1.0, 0.0, "dportr_ sets column 1 row 1");
        ASSERT_EQ_DBL(a[5], 80.0, 0.0, "dportr_ preserves column 1 padding row");
        ASSERT_EQ_DBL(a[6], 0.0, 0.0, "dportr_ clears column 2 row 0");
        ASSERT_EQ_DBL(a[7], 0.0, 0.0, "dportr_ clears column 2 row 1");
        ASSERT_EQ_DBL(a[8], 70.0, 0.0, "dportr_ preserves column 2 padding row");
    }
}

int main(void) {
    srand(42);
    test_dportr_basic();
    print_test_summary("dportr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
