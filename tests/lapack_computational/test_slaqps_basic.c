/* Tests for slaqps_ */
#include "../test_common.h"

extern void slaqps_(int *m, int *n, int *offset, int *nb, int *kb, float *a, int *lda, int *jpvt, float *tau,
                    float *vn1, float *vn2, float *auxv, float *f, int *ldf);

static void test_slaqps_factorizes_requested_panel(void) {
    TEST_SUITE("slaqps_ basic");
    TEST_CASE("Factorizes one pivoted panel column");
    {
        int m = 3;
        int n = 3;
        int offset = 0;
        int nb = 1;
        int kb = -1;
        int lda = 3;
        int ldf = 3;
        float a[9] = {3.0f, 4.0f, 0.0f, 6.0f, 8.0f, 0.0f, 0.0f, 1.0f, 0.0f};
        int jpvt[3] = {1, 2, 3};
        float tau[3] = {0.0f, 0.0f, 0.0f};
        float vn1[3] = {0.0f, 0.0f, 0.0f};
        float vn2[3] = {0.0f, 0.0f, 0.0f};
        float auxv[3] = {7.0f, 8.0f, 9.0f};
        float f[3] = {5.0f, 6.0f, 7.0f};

        slaqps_(&m, &n, &offset, &nb, &kb, a, &lda, jpvt, tau, vn1, vn2, auxv, f, &ldf);

        ASSERT_EQ_INT(kb, 1, "slaqps_ reports one factorized column");
        ASSERT_EQ_INT(jpvt[0], 2, "slaqps_ pivots the strongest column first");
        ASSERT_EQ_FLT(fabsf(a[0]), 10.0f, 1.0e-5f, "slaqps_ stores the leading column norm on the diagonal");
        ASSERT_EQ_FLT(fabsf(a[4]), 0.0f, 1.0e-5f, "slaqps_ annihilates the proportional trailing column");
        ASSERT_TRUE(fabsf(tau[0]) > 0.0f, "slaqps_ produces a non-trivial reflector");
        ASSERT_EQ_FLT(vn1[1], 0.0f, 1.0e-6f, "slaqps_ recomputes zero trailing norm for the proportional column");
        ASSERT_EQ_FLT(auxv[0], 0.0f, 0.0f, "slaqps_ clears auxv scratch");
        ASSERT_EQ_FLT(f[0], 0.0f, 0.0f, "slaqps_ clears F scratch");
    }
}

static void test_slaqps_quick_return(void) {
    TEST_CASE("Quick return when nb is zero");
    {
        int m = 2;
        int n = 2;
        int offset = 0;
        int nb = 0;
        int kb = 123;
        int lda = 2;
        int ldf = 2;
        float a[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        int jpvt[2] = {1, 2};
        float tau[2] = {5.0f, 6.0f};
        float vn1[2] = {7.0f, 8.0f};
        float vn2[2] = {9.0f, 10.0f};
        float auxv[2] = {11.0f, 12.0f};
        float f[4] = {13.0f, 14.0f, 15.0f, 16.0f};

        slaqps_(&m, &n, &offset, &nb, &kb, a, &lda, jpvt, tau, vn1, vn2, auxv, f, &ldf);

        ASSERT_EQ_INT(kb, 0, "slaqps_ quick return reports zero factorized columns");
        ASSERT_EQ_FLT(a[0], 1.0f, 0.0f, "slaqps_ quick return leaves the matrix unchanged");
        ASSERT_EQ_FLT(tau[0], 5.0f, 0.0f, "slaqps_ quick return leaves tau unchanged");
    }
}

int main(void) {
    srand(42);
    test_slaqps_factorizes_requested_panel();
    test_slaqps_quick_return();
    print_test_summary("slaqps_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
