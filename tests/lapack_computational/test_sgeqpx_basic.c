/* Test for sgeqpx_ - smoke test */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_sgeqpx_basic(void) {
    TEST_SUITE("sgeqpx_ basic");

    TEST_CASE("invalid parameters report the documented argument index");
    {
        int m = -1;
        int n = 0;
        float a[1] = {1.0F};
        int lda = 1;
        int jpvt[1] = {0};
        float tau[1] = {2.0F};
        float work[1] = {3.0F};
        int lwork = 0;
        int info = 0;

        sgeqpx_(&m, &n, a, &lda, jpvt, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-1, info, "sgeqpx_ negative m info");

        m = 0;
        n = -1;
        info = 0;
        sgeqpx_(&m, &n, a, &lda, jpvt, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-2, info, "sgeqpx_ negative n info");

        m = 1;
        n = 1;
        lda = 0;
        info = 0;
        sgeqpx_(&m, &n, a, &lda, jpvt, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-4, info, "sgeqpx_ short lda info");
    }

    TEST_CASE("zero-size input returns success without modifying outputs");
    {
        int m = 0;
        int n = 0;
        float a[1] = {1.0F};
        int lda = 0;
        int jpvt[1] = {7};
        float tau[1] = {8.0F};
        float work[1] = {9.0F};
        int lwork = 0;
        int info = -1;

        sgeqpx_(&m, &n, a, &lda, jpvt, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "sgeqpx_ zero-size info");
        ASSERT_EQ_INT(7, jpvt[0], "sgeqpx_ zero-size preserves jpvt");
        ASSERT_EQ_FLT(8.0F, tau[0], 0.0F, "sgeqpx_ zero-size preserves tau");
    }

    TEST_CASE("valid input initializes zero pivots and clears tau over n entries");
    {
        int m = 2;
        int n = 3;
        float a[6] = {1.0F, 4.0F, 2.0F, 5.0F, 3.0F, 6.0F};
        int lda = 2;
        int jpvt[3] = {0, 5, 0};
        float tau[4] = {9.0F, 8.0F, 7.0F, 6.0F};
        float work[1] = {0.0F};
        int lwork = 0;
        int info = -1;

        sgeqpx_(&m, &n, a, &lda, jpvt, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "sgeqpx_ valid info");
        ASSERT_EQ_INT(1, jpvt[0], "sgeqpx_ valid jpvt[0]");
        ASSERT_EQ_INT(5, jpvt[1], "sgeqpx_ valid preserves jpvt[1]");
        ASSERT_EQ_INT(3, jpvt[2], "sgeqpx_ valid jpvt[2]");
        ASSERT_EQ_FLT(0.0F, tau[0], 0.0F, "sgeqpx_ valid tau[0]");
        ASSERT_EQ_FLT(0.0F, tau[1], 0.0F, "sgeqpx_ valid tau[1]");
        ASSERT_EQ_FLT(0.0F, tau[2], 0.0F, "sgeqpx_ valid tau[2]");
        ASSERT_EQ_FLT(6.0F, tau[3], 0.0F, "sgeqpx_ valid preserves tau tail");
    }
}

int main(void) {
    srand(42);
    test_sgeqpx_basic();
    print_test_summary("sgeqpx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
