/* Additional dedicated tests for dgelqf_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_dgelqf_basic_v2(void) {
    TEST_SUITE("dgelqf_ basic v2");

    TEST_CASE("Positive scalar leaves tau zero");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        int lwork = 1;
        double a[1] = {2.0};
        double tau[1] = {9.0};
        double work[1] = {0.0};
        int info = -1;

        dgelqf_(&m, &n, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "dgelqf_ handles 1x1 input");
        ASSERT_EQ_DBL(a[0], 2.0, 1.0e-12, "dgelqf_ keeps positive scalar diagonal");
        ASSERT_EQ_DBL(tau[0], 0.0, 0.0, "dgelqf_ sets tau to zero for a positive scalar");
    }

    TEST_CASE("Rejects negative m without touching inputs");
    {
        int m = -1;
        int n = 1;
        int lda = 1;
        int lwork = 1;
        double a[1] = {7.0};
        double tau[1] = {5.0};
        double work[1] = {0.0};
        int info = -1;

        dgelqf_(&m, &n, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, -1, "dgelqf_ reports negative m");
        ASSERT_EQ_DBL(a[0], 7.0, 0.0, "negative m preserves matrix data");
        ASSERT_EQ_DBL(tau[0], 5.0, 0.0, "negative m preserves tau");
    }
}

int main(void) {
    srand(42);
    test_dgelqf_basic_v2();
    print_test_summary("dgelqf_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
