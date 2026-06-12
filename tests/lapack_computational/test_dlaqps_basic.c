/* Tests for dlaqps_ */
#include "../test_common.h"

extern void dlaqps_(int *m, int *n, int *offset, int *nb, int *kb, double *a, int *lda, int *jpvt, double *tau,
                    double *vn1, double *vn2, double *auxv, double *f, int *ldf);

static void test_dlaqps_factorizes_requested_panel(void) {
    TEST_SUITE("dlaqps_ basic");
    TEST_CASE("Factorizes one pivoted panel column");
    {
        int m = 3;
        int n = 3;
        int offset = 0;
        int nb = 1;
        int kb = -1;
        int lda = 3;
        int ldf = 3;
        double a[9] = {3.0, 4.0, 0.0, 6.0, 8.0, 0.0, 0.0, 1.0, 0.0};
        int jpvt[3] = {1, 2, 3};
        double tau[3] = {0.0, 0.0, 0.0};
        double vn1[3] = {0.0, 0.0, 0.0};
        double vn2[3] = {0.0, 0.0, 0.0};
        double auxv[3] = {7.0, 8.0, 9.0};
        double f[3] = {5.0, 6.0, 7.0};

        dlaqps_(&m, &n, &offset, &nb, &kb, a, &lda, jpvt, tau, vn1, vn2, auxv, f, &ldf);

        ASSERT_EQ_INT(kb, 1, "dlaqps_ reports one factorized column");
        ASSERT_EQ_INT(jpvt[0], 2, "dlaqps_ pivots the strongest column first");
        ASSERT_EQ_DBL(fabs(a[0]), 10.0, 1.0e-10, "dlaqps_ stores the leading column norm on the diagonal");
        ASSERT_EQ_DBL(fabs(a[4]), 0.0, 1.0e-10, "dlaqps_ annihilates the proportional trailing column");
        ASSERT_TRUE(fabs(tau[0]) > 0.0, "dlaqps_ produces a non-trivial reflector");
        ASSERT_EQ_DBL(vn1[1], 0.0, 1.0e-12, "dlaqps_ recomputes zero trailing norm for the proportional column");
        ASSERT_EQ_DBL(auxv[0], 0.0, 0.0, "dlaqps_ clears auxv scratch");
        ASSERT_EQ_DBL(f[0], 0.0, 0.0, "dlaqps_ clears F scratch");
    }
}

static void test_dlaqps_quick_return(void) {
    TEST_CASE("Quick return when nb is zero");
    {
        int m = 2;
        int n = 2;
        int offset = 0;
        int nb = 0;
        int kb = 123;
        int lda = 2;
        int ldf = 2;
        double a[4] = {1.0, 2.0, 3.0, 4.0};
        int jpvt[2] = {1, 2};
        double tau[2] = {5.0, 6.0};
        double vn1[2] = {7.0, 8.0};
        double vn2[2] = {9.0, 10.0};
        double auxv[2] = {11.0, 12.0};
        double f[4] = {13.0, 14.0, 15.0, 16.0};

        dlaqps_(&m, &n, &offset, &nb, &kb, a, &lda, jpvt, tau, vn1, vn2, auxv, f, &ldf);

        ASSERT_EQ_INT(kb, 0, "dlaqps_ quick return reports zero factorized columns");
        ASSERT_EQ_DBL(a[0], 1.0, 0.0, "dlaqps_ quick return leaves the matrix unchanged");
        ASSERT_EQ_DBL(tau[0], 5.0, 0.0, "dlaqps_ quick return leaves tau unchanged");
    }
}

int main(void) {
    srand(42);
    test_dlaqps_factorizes_requested_panel();
    test_dlaqps_quick_return();
    print_test_summary("dlaqps_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
