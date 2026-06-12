/* Tests for zlaqps_ */
#include "../test_common.h"

extern void zlaqps_(int *m, int *n, int *offset, int *nb, int *kb, double _Complex *a, int *lda, int *jpvt,
                    double _Complex *tau, double *vn1, double *vn2, double _Complex *auxv, double _Complex *f,
                    int *ldf);

static void test_zlaqps_factorizes_requested_panel(void) {
    TEST_SUITE("zlaqps_ basic");
    TEST_CASE("Factorizes one complex pivoted panel column");
    {
        int m = 3;
        int n = 3;
        int offset = 0;
        int nb = 1;
        int kb = -1;
        int lda = 3;
        int ldf = 3;
        double _Complex a[9] = {cset(1.0, 1.0), cset(2.0, 0.0), cset(0.0, 0.0), cset(2.0, 2.0), cset(4.0, 0.0),
                                cset(0.0, 0.0), cset(0.0, 0.0), cset(1.0, 0.0), cset(0.0, 0.0)};
        int jpvt[3] = {1, 2, 3};
        double _Complex tau[3] = {cset(0.0, 0.0), cset(0.0, 0.0), cset(0.0, 0.0)};
        double vn1[3] = {0.0, 0.0, 0.0};
        double vn2[3] = {0.0, 0.0, 0.0};
        double _Complex auxv[3] = {cset(7.0, 0.0), cset(8.0, 0.0), cset(9.0, 0.0)};
        double _Complex f[3] = {cset(5.0, 0.0), cset(6.0, 0.0), cset(7.0, 0.0)};

        zlaqps_(&m, &n, &offset, &nb, &kb, a, &lda, jpvt, tau, vn1, vn2, auxv, f, &ldf);

        ASSERT_EQ_INT(kb, 1, "zlaqps_ reports one factorized column");
        ASSERT_EQ_INT(jpvt[0], 2, "zlaqps_ pivots the strongest column first");
        ASSERT_EQ_DBL(cabs(a[0]), sqrt(24.0), 1.0e-10, "zlaqps_ stores the leading column norm on the diagonal");
        ASSERT_EQ_DBL(cabs(a[4]), 0.0, 1.0e-10, "zlaqps_ annihilates the proportional trailing column");
        ASSERT_TRUE(cabs(tau[0]) > 0.0, "zlaqps_ produces a non-trivial reflector");
        ASSERT_EQ_DBL(vn1[1], 0.0, 1.0e-12, "zlaqps_ recomputes zero trailing norm for the proportional column");
        ASSERT_EQ_DBL(cabs(auxv[0]), 0.0, 0.0, "zlaqps_ clears auxv scratch");
        ASSERT_EQ_DBL(cabs(f[0]), 0.0, 0.0, "zlaqps_ clears F scratch");
    }
}

static void test_zlaqps_quick_return(void) {
    TEST_CASE("Quick return when nb is zero");
    {
        int m = 2;
        int n = 2;
        int offset = 0;
        int nb = 0;
        int kb = 123;
        int lda = 2;
        int ldf = 2;
        double _Complex a[4] = {cset(1.0, 2.0), cset(3.0, 4.0), cset(5.0, 6.0), cset(7.0, 8.0)};
        int jpvt[2] = {1, 2};
        double _Complex tau[2] = {cset(5.0, 1.0), cset(6.0, -1.0)};
        double vn1[2] = {7.0, 8.0};
        double vn2[2] = {9.0, 10.0};
        double _Complex auxv[2] = {cset(11.0, 0.0), cset(12.0, 0.0)};
        double _Complex f[4] = {cset(13.0, 0.0), cset(14.0, 0.0), cset(15.0, 0.0), cset(16.0, 0.0)};

        zlaqps_(&m, &n, &offset, &nb, &kb, a, &lda, jpvt, tau, vn1, vn2, auxv, f, &ldf);

        ASSERT_EQ_INT(kb, 0, "zlaqps_ quick return reports zero factorized columns");
        ASSERT_EQ_DBL(cabs(a[0] - cset(1.0, 2.0)), 0.0, 1.0e-12, "zlaqps_ quick return leaves the matrix unchanged");
        ASSERT_EQ_DBL(cabs(tau[0] - cset(5.0, 1.0)), 0.0, 1.0e-12, "zlaqps_ quick return leaves tau unchanged");
    }
}

int main(void) {
    srand(42);
    test_zlaqps_factorizes_requested_panel();
    test_zlaqps_quick_return();
    print_test_summary("zlaqps_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
