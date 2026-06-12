/* Additional dedicated tests for sgelqf_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_sgelqf_basic_v2(void) {
    TEST_SUITE("sgelqf_ basic v2");

    TEST_CASE("Positive scalar leaves tau zero");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        int lwork = 1;
        float a[1] = {2.0F};
        float tau[1] = {9.0F};
        float work[1] = {0.0F};
        int info = -1;

        sgelqf_(&m, &n, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "sgelqf_ handles 1x1 input");
        ASSERT_EQ_FLT(a[0], 2.0F, 1.0e-5F, "sgelqf_ keeps positive scalar diagonal");
        ASSERT_EQ_FLT(tau[0], 0.0F, 0.0F, "sgelqf_ sets tau to zero for a positive scalar");
    }

    TEST_CASE("Rejects negative m without touching inputs");
    {
        int m = -1;
        int n = 1;
        int lda = 1;
        int lwork = 1;
        float a[1] = {7.0F};
        float tau[1] = {5.0F};
        float work[1] = {0.0F};
        int info = -1;

        sgelqf_(&m, &n, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, -1, "sgelqf_ reports negative m");
        ASSERT_EQ_FLT(a[0], 7.0F, 0.0F, "negative m preserves matrix data");
        ASSERT_EQ_FLT(tau[0], 5.0F, 0.0F, "negative m preserves tau");
    }
}

int main(void) {
    srand(42);
    test_sgelqf_basic_v2();
    print_test_summary("sgelqf_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
