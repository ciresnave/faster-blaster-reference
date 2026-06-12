/* Tests for claqps_ */
#include "../test_common.h"

extern void claqps_(int *m, int *n, int *offset, int *nb, int *kb, float _Complex *a, int *lda, int *jpvt,
                    float _Complex *tau, float *vn1, float *vn2, float _Complex *auxv, float _Complex *f, int *ldf);

static void test_claqps_factorizes_requested_panel(void) {
    TEST_SUITE("claqps_ basic");
    TEST_CASE("Factorizes one complex pivoted panel column");
    {
        int m = 3;
        int n = 3;
        int offset = 0;
        int nb = 1;
        int kb = -1;
        int lda = 3;
        int ldf = 3;
        float _Complex a[9] = {csetf(1.0f, 1.0f), csetf(2.0f, 0.0f), csetf(0.0f, 0.0f),
                               csetf(2.0f, 2.0f), csetf(4.0f, 0.0f), csetf(0.0f, 0.0f),
                               csetf(0.0f, 0.0f), csetf(1.0f, 0.0f), csetf(0.0f, 0.0f)};
        int jpvt[3] = {1, 2, 3};
        float _Complex tau[3] = {csetf(0.0f, 0.0f), csetf(0.0f, 0.0f), csetf(0.0f, 0.0f)};
        float vn1[3] = {0.0f, 0.0f, 0.0f};
        float vn2[3] = {0.0f, 0.0f, 0.0f};
        float _Complex auxv[3] = {csetf(7.0f, 0.0f), csetf(8.0f, 0.0f), csetf(9.0f, 0.0f)};
        float _Complex f[3] = {csetf(5.0f, 0.0f), csetf(6.0f, 0.0f), csetf(7.0f, 0.0f)};

        claqps_(&m, &n, &offset, &nb, &kb, a, &lda, jpvt, tau, vn1, vn2, auxv, f, &ldf);

        ASSERT_EQ_INT(kb, 1, "claqps_ reports one factorized column");
        ASSERT_EQ_INT(jpvt[0], 2, "claqps_ pivots the strongest column first");
        ASSERT_EQ_FLT(cabsf(a[0]), sqrtf(24.0f), 1.0e-5f, "claqps_ stores the leading column norm on the diagonal");
        ASSERT_EQ_FLT(cabsf(a[4]), 0.0f, 1.0e-5f, "claqps_ annihilates the proportional trailing column");
        ASSERT_TRUE(cabsf(tau[0]) > 0.0f, "claqps_ produces a non-trivial reflector");
        ASSERT_EQ_FLT(vn1[1], 0.0f, 1.0e-6f, "claqps_ recomputes zero trailing norm for the proportional column");
        ASSERT_EQ_FLT(cabsf(auxv[0]), 0.0f, 0.0f, "claqps_ clears auxv scratch");
        ASSERT_EQ_FLT(cabsf(f[0]), 0.0f, 0.0f, "claqps_ clears F scratch");
    }
}

static void test_claqps_quick_return(void) {
    TEST_CASE("Quick return when nb is zero");
    {
        int m = 2;
        int n = 2;
        int offset = 0;
        int nb = 0;
        int kb = 123;
        int lda = 2;
        int ldf = 2;
        float _Complex a[4] = {csetf(1.0f, 2.0f), csetf(3.0f, 4.0f), csetf(5.0f, 6.0f), csetf(7.0f, 8.0f)};
        int jpvt[2] = {1, 2};
        float _Complex tau[2] = {csetf(5.0f, 1.0f), csetf(6.0f, -1.0f)};
        float vn1[2] = {7.0f, 8.0f};
        float vn2[2] = {9.0f, 10.0f};
        float _Complex auxv[2] = {csetf(11.0f, 0.0f), csetf(12.0f, 0.0f)};
        float _Complex f[4] = {csetf(13.0f, 0.0f), csetf(14.0f, 0.0f), csetf(15.0f, 0.0f), csetf(16.0f, 0.0f)};

        claqps_(&m, &n, &offset, &nb, &kb, a, &lda, jpvt, tau, vn1, vn2, auxv, f, &ldf);

        ASSERT_EQ_INT(kb, 0, "claqps_ quick return reports zero factorized columns");
        ASSERT_EQ_FLT(cabsf(a[0] - csetf(1.0f, 2.0f)), 0.0f, 1.0e-6f,
                      "claqps_ quick return leaves the matrix unchanged");
        ASSERT_EQ_FLT(cabsf(tau[0] - csetf(5.0f, 1.0f)), 0.0f, 1.0e-6f, "claqps_ quick return leaves tau unchanged");
    }
}

int main(void) {
    srand(42);
    test_claqps_factorizes_requested_panel();
    test_claqps_quick_return();
    print_test_summary("claqps_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
