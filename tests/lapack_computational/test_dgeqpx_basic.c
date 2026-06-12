/* Test for dgeqpx_ - smoke test */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_dgeqpx_basic(void) {
    TEST_SUITE("dgeqpx_ basic");

    TEST_CASE("invalid parameters report the documented argument index");
    {
        int m = -1;
        int n = 0;
        double a[1] = {1.0};
        int lda = 1;
        int jpvt[1] = {0};
        double tau[1] = {2.0};
        double work[1] = {3.0};
        int lwork = 0;
        int info = 0;

        dgeqpx_(&m, &n, a, &lda, jpvt, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-1, info, "dgeqpx_ negative m info");

        m = 0;
        n = -1;
        info = 0;
        dgeqpx_(&m, &n, a, &lda, jpvt, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-2, info, "dgeqpx_ negative n info");

        m = 1;
        n = 1;
        lda = 0;
        info = 0;
        dgeqpx_(&m, &n, a, &lda, jpvt, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-4, info, "dgeqpx_ short lda info");
    }

    TEST_CASE("zero-size input returns success without modifying outputs");
    {
        int m = 0;
        int n = 0;
        double a[1] = {1.0};
        int lda = 0;
        int jpvt[1] = {7};
        double tau[1] = {8.0};
        double work[1] = {9.0};
        int lwork = 0;
        int info = -1;

        dgeqpx_(&m, &n, a, &lda, jpvt, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "dgeqpx_ zero-size info");
        ASSERT_EQ_INT(7, jpvt[0], "dgeqpx_ zero-size preserves jpvt");
        ASSERT_EQ_DBL(8.0, tau[0], 0.0, "dgeqpx_ zero-size preserves tau");
    }

    TEST_CASE("valid input initializes zero pivots and clears tau over n entries");
    {
        int m = 2;
        int n = 3;
        double a[6] = {1.0, 4.0, 2.0, 5.0, 3.0, 6.0};
        int lda = 2;
        int jpvt[3] = {0, 5, 0};
        double tau[4] = {9.0, 8.0, 7.0, 6.0};
        double work[1] = {0.0};
        int lwork = 0;
        int info = -1;

        dgeqpx_(&m, &n, a, &lda, jpvt, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "dgeqpx_ valid info");
        ASSERT_EQ_INT(1, jpvt[0], "dgeqpx_ valid jpvt[0]");
        ASSERT_EQ_INT(5, jpvt[1], "dgeqpx_ valid preserves jpvt[1]");
        ASSERT_EQ_INT(3, jpvt[2], "dgeqpx_ valid jpvt[2]");
        ASSERT_EQ_DBL(0.0, tau[0], 0.0, "dgeqpx_ valid tau[0]");
        ASSERT_EQ_DBL(0.0, tau[1], 0.0, "dgeqpx_ valid tau[1]");
        ASSERT_EQ_DBL(0.0, tau[2], 0.0, "dgeqpx_ valid tau[2]");
        ASSERT_EQ_DBL(6.0, tau[3], 0.0, "dgeqpx_ valid preserves tau tail");
    }
}

int main(void) {
    srand(42);
    test_dgeqpx_basic();
    print_test_summary("dgeqpx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
