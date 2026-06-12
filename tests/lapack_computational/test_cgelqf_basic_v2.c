/* Additional dedicated tests for cgelqf_. */
#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_complexf(float real, float imag) {
    return real + (imag * _Complex_I);
}

static void test_cgelqf_basic_v2(void) {
    TEST_SUITE("cgelqf_ basic v2");

    TEST_CASE("Positive scalar leaves tau zero");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        int lwork = 1;
        float _Complex a[1] = {make_complexf(2.0F, 0.0F)};
        float _Complex tau[1] = {make_complexf(9.0F, 3.0F)};
        float _Complex work[1] = {make_complexf(0.0F, 0.0F)};
        int info = -1;

        cgelqf_(&m, &n, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "cgelqf_ handles 1x1 input");
        ASSERT_EQ_FLT(crealf(a[0]), 2.0F, 1.0e-6F, "cgelqf_ keeps positive scalar diagonal");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-6F, "cgelqf_ keeps positive scalar imaginary part");
        ASSERT_EQ_FLT(crealf(tau[0]), 0.0F, 1.0e-6F, "cgelqf_ sets tau real part to zero");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 1.0e-6F, "cgelqf_ sets tau imaginary part to zero");
    }

    TEST_CASE("Rejects negative m without touching inputs");
    {
        int m = -1;
        int n = 1;
        int lda = 1;
        int lwork = 1;
        float _Complex a[1] = {make_complexf(7.0F, -1.0F)};
        float _Complex tau[1] = {make_complexf(5.0F, 2.0F)};
        float _Complex work[1] = {make_complexf(0.0F, 0.0F)};
        int info = -1;

        cgelqf_(&m, &n, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, -1, "cgelqf_ reports negative m");
        ASSERT_EQ_FLT(crealf(a[0]), 7.0F, 0.0F, "negative m preserves matrix real part");
        ASSERT_EQ_FLT(cimagf(a[0]), -1.0F, 0.0F, "negative m preserves matrix imaginary part");
        ASSERT_EQ_FLT(crealf(tau[0]), 5.0F, 0.0F, "negative m preserves tau real part");
        ASSERT_EQ_FLT(cimagf(tau[0]), 2.0F, 0.0F, "negative m preserves tau imaginary part");
    }
}

int main(void) {
    srand(42);
    test_cgelqf_basic_v2();
    print_test_summary("cgelqf_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
