#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_zc(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_zgebrd_basic(void) {
    TEST_SUITE("zgebrd_ basic");

    TEST_CASE("Rejects negative m");
    {
        int m = -1;
        int n = 1;
        double _Complex a[1] = {make_zc(0.0, 0.0)};
        int lda = 1;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double _Complex tauq[1] = {make_zc(0.0, 0.0)};
        double _Complex taup[1] = {make_zc(0.0, 0.0)};
        double _Complex work[1] = {make_zc(0.0, 0.0)};
        int lwork = 1;
        int info = 0;

        zgebrd_(&m, &n, a, &lda, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "zgebrd negative m info");
    }

    TEST_CASE("Rejects negative n");
    {
        int m = 1;
        int n = -1;
        double _Complex a[1] = {make_zc(0.0, 0.0)};
        int lda = 1;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double _Complex tauq[1] = {make_zc(0.0, 0.0)};
        double _Complex taup[1] = {make_zc(0.0, 0.0)};
        double _Complex work[1] = {make_zc(0.0, 0.0)};
        int lwork = 1;
        int info = 0;

        zgebrd_(&m, &n, a, &lda, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "zgebrd negative n info");
    }

    TEST_CASE("Rejects invalid lda");
    {
        int m = 2;
        int n = 1;
        double _Complex a[2] = {make_zc(1.0, 0.0), make_zc(2.0, 0.0)};
        int lda = 1;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double _Complex tauq[1] = {make_zc(0.0, 0.0)};
        double _Complex taup[1] = {make_zc(0.0, 0.0)};
        double _Complex work[1] = {make_zc(0.0, 0.0)};
        int lwork = 1;
        int info = 0;

        zgebrd_(&m, &n, a, &lda, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_EQ_INT(info, -4, "zgebrd invalid lda info");
    }

    TEST_CASE("Rejects invalid lwork");
    {
        int m = 1;
        int n = 1;
        double _Complex a[1] = {make_zc(1.0, 0.0)};
        int lda = 1;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double _Complex tauq[1] = {make_zc(0.0, 0.0)};
        double _Complex taup[1] = {make_zc(0.0, 0.0)};
        double _Complex work[1] = {make_zc(0.0, 0.0)};
        int lwork = 0;
        int info = 0;

        zgebrd_(&m, &n, a, &lda, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_EQ_INT(info, -10, "zgebrd invalid lwork info");
    }

    TEST_CASE("Workspace query reports positive size");
    {
        int m = 3;
        int n = 2;
        double _Complex a[6] = {make_zc(0.0, 0.0)};
        int lda = 3;
        double d[2] = {0.0, 0.0};
        double e[2] = {0.0, 0.0};
        double _Complex tauq[2] = {make_zc(0.0, 0.0), make_zc(0.0, 0.0)};
        double _Complex taup[2] = {make_zc(0.0, 0.0), make_zc(0.0, 0.0)};
        double _Complex work[1] = {make_zc(-1.0, 3.0)};
        int lwork = -1;
        int info = -1;

        zgebrd_(&m, &n, a, &lda, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zgebrd workspace query info");
        ASSERT_EQ_DBL(creal(work[0]), 1.0, 0.0, "zgebrd workspace query size");
        ASSERT_EQ_DBL(cimag(work[0]), 0.0, 0.0, "zgebrd workspace query imag");
    }

    TEST_CASE("m=0 quick-return preserves guards");
    {
        int m = 0;
        int n = 2;
        double _Complex A[1] = {make_zc(1.0, -2.0)};
        int lda = 1;
        double d[1] = {-0.0};
        double e[1] = {INFINITY};
        double _Complex tauq[1] = {make_zc(-3.0, 4.0)};
        double _Complex taup[1] = {make_zc(5.0, -6.0)};
        double _Complex work[1] = {make_zc(7.0, 8.0)};
        int lwork = 1;
        int info = -123;
        const double _Complex expected_A[1] = {make_zc(1.0, -2.0)};
        const double expected_d[1] = {-0.0};
        const double expected_e[1] = {INFINITY};
        const double _Complex expected_tauq[1] = {make_zc(-3.0, 4.0)};
        const double _Complex expected_taup[1] = {make_zc(5.0, -6.0)};
        const double _Complex expected_work[1] = {make_zc(7.0, 8.0)};
        zgebrd_(&m, &n, A, &lda, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_TRUE(info == 0, "zgebrd_ info for m=0");
        ASSERT_TRUE(compare_complex_double_array_ieee(A, expected_A, 1, 0.0), "zgebrd_ preserves A");
        ASSERT_TRUE(compare_double_array_ieee(d, expected_d, 1, 0.0), "zgebrd_ preserves d");
        ASSERT_TRUE(compare_double_array_ieee(e, expected_e, 1, 0.0), "zgebrd_ preserves e");
        ASSERT_TRUE(compare_complex_double_array_ieee(tauq, expected_tauq, 1, 0.0), "zgebrd_ preserves tauq");
        ASSERT_TRUE(compare_complex_double_array_ieee(taup, expected_taup, 1, 0.0), "zgebrd_ preserves taup");
        ASSERT_TRUE(compare_complex_double_array_ieee(work, expected_work, 1, 0.0), "zgebrd_ preserves work");
    }

    TEST_CASE("1x1 complex pivot is normalized to a positive real bidiagonal value");
    {
        int m = 1;
        int n = 1;
        double _Complex a[1] = {make_zc(-3.0, 0.0)};
        int lda = 1;
        double d[1] = {0.0};
        double e[1] = {7.0};
        double _Complex tauq[1] = {make_zc(0.0, 0.0)};
        double _Complex taup[1] = {make_zc(5.0, -6.0)};
        double _Complex work[1] = {make_zc(7.0, 8.0)};
        int lwork = 1;
        int info = -1;

        zgebrd_(&m, &n, a, &lda, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zgebrd 1x1 info");
        ASSERT_EQ_DBL(d[0], 3.0, 0.0, "zgebrd 1x1 singular value");
        ASSERT_EQ_DBL(creal(a[0]), 3.0, 0.0, "zgebrd 1x1 reduced pivot real part");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 0.0, "zgebrd 1x1 reduced pivot imaginary part");
        ASSERT_EQ_DBL(creal(tauq[0]), 2.0, 0.0, "zgebrd 1x1 tauq real part");
        ASSERT_EQ_DBL(cimag(tauq[0]), 0.0, 0.0, "zgebrd 1x1 tauq imaginary part");
        ASSERT_TRUE(compare_complex_double_array_ieee(taup, (const double _Complex[]){make_zc(0.0, 0.0)}, 1, 0.0),
                    "zgebrd 1x1 taup zero");
        ASSERT_EQ_DBL(e[0], 7.0, 0.0, "zgebrd 1x1 e unchanged");
    }
}

int main(void) {
    srand(42);
    test_zgebrd_basic();
    print_test_summary("zgebrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
