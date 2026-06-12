#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_complex_double(double real_part, double imag_part) {
    double _Complex value = 0.0;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static void test_zsytrd_basic(void) {
    TEST_SUITE("zsytrd_ basic");

    TEST_CASE("Invalid uplo is rejected");
    {
        char uplo = 'X';
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        double _Complex a[1] = {make_complex_double(5.0, 0.0)};
        double _Complex d[1] = {make_complex_double(0.0, 0.0)};
        double _Complex e[1] = {make_complex_double(0.0, 0.0)};
        double _Complex tau[1] = {make_complex_double(0.0, 0.0)};
        double _Complex work[1] = {make_complex_double(0.0, 0.0)};

        zsytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-1, info, "zsytrd rejects invalid uplo");
    }

    TEST_CASE("Invalid dimensions are rejected");
    {
        char uplo = 'U';
        int n = -1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        double _Complex a[4] = {make_complex_double(5.0, 0.0), make_complex_double(0.0, 0.0),
                                make_complex_double(0.0, 0.0), make_complex_double(6.0, 0.0)};
        double _Complex d[2] = {make_complex_double(0.0, 0.0), make_complex_double(0.0, 0.0)};
        double _Complex e[1] = {make_complex_double(0.0, 0.0)};
        double _Complex tau[1] = {make_complex_double(0.0, 0.0)};
        double _Complex work[2] = {make_complex_double(0.0, 0.0), make_complex_double(0.0, 0.0)};

        zsytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-2, info, "zsytrd rejects negative n");

        n = 2;
        lda = 1;
        zsytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-4, info, "zsytrd rejects too-small lda");
    }

    TEST_CASE("Insufficient work is rejected and query reports recommendation");
    {
        char uplo = 'L';
        int n = 3;
        int lda = 3;
        int lwork = -1;
        int info = 0;
        double _Complex a[9] = {0};
        double _Complex d[3] = {0};
        double _Complex e[2] = {0};
        double _Complex tau[2] = {0};
        double _Complex work[3] = {0};

        zsytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zsytrd workspace query info");
        ASSERT_EQ_DBL(creal(work[0]), 96.0, 1.0E-12, "zsytrd workspace query size");
        ASSERT_EQ_DBL(cimag(work[0]), 0.0, 0.0, "zsytrd workspace query imag");

        lwork = 2;
        zsytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-9, info, "zsytrd rejects insufficient work");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char uplo = 'U';
        int n = 0;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        double _Complex work[1] = {make_complex_double(0.0, 0.0)};

        zsytrd_(&uplo, &n, NULL, &lda, NULL, NULL, NULL, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zsytrd quick return info");
    }

    TEST_CASE("1x1 returns the diagonal entry");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        double _Complex a[1] = {make_complex_double(5.0, 0.25)};
        double _Complex d[1] = {make_complex_double(0.0, 0.0)};
        double _Complex e[1] = {make_complex_double(-1.0, 0.0)};
        double _Complex tau[1] = {make_complex_double(-1.0, 0.0)};
        double _Complex work[1] = {make_complex_double(0.0, 0.0)};

        zsytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zsytrd 1x1 info");
        ASSERT_EQ_DBL(creal(d[0]), 5.0, 1.0E-12, "zsytrd 1x1 diagonal real");
        ASSERT_EQ_DBL(cimag(d[0]), 0.25, 1.0E-12, "zsytrd 1x1 diagonal imag");
    }

    TEST_CASE("2x2 upper symmetric matrix reduces to matching tridiagonal data");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int lwork = 2;
        int info = -1;
        double _Complex a[4] = {make_complex_double(4.0, 0.0), make_complex_double(0.0, 0.0),
                                make_complex_double(1.5, 0.25), make_complex_double(3.0, 0.0)};
        double _Complex d[2] = {make_complex_double(0.0, 0.0), make_complex_double(0.0, 0.0)};
        double _Complex e[1] = {make_complex_double(0.0, 0.0)};
        double _Complex tau[1] = {make_complex_double(9.0, 0.0)};
        double _Complex work[2] = {make_complex_double(0.0, 0.0), make_complex_double(0.0, 0.0)};

        zsytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zsytrd upper 2x2 info");
        ASSERT_EQ_DBL(creal(d[0]), 4.0, 1.0E-12, "zsytrd upper d0 real");
        ASSERT_EQ_DBL(creal(d[1]), 3.0, 1.0E-12, "zsytrd upper d1 real");
        ASSERT_EQ_DBL(creal(e[0]), 1.5, 1.0E-12, "zsytrd upper e0 real");
        ASSERT_EQ_DBL(cimag(e[0]), 0.25, 1.0E-12, "zsytrd upper e0 imag");
        ASSERT_EQ_DBL(creal(tau[0]), 0.0, 1.0E-12, "zsytrd upper tau real");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 1.0E-12, "zsytrd upper tau imag");
    }

    TEST_CASE("2x2 lower symmetric matrix reduces to matching tridiagonal data");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int lwork = 2;
        int info = -1;
        double _Complex a[4] = {make_complex_double(4.0, 0.0), make_complex_double(1.5, 0.25),
                                make_complex_double(0.0, 0.0), make_complex_double(3.0, 0.0)};
        double _Complex d[2] = {make_complex_double(0.0, 0.0), make_complex_double(0.0, 0.0)};
        double _Complex e[1] = {make_complex_double(0.0, 0.0)};
        double _Complex tau[1] = {make_complex_double(9.0, 0.0)};
        double _Complex work[2] = {make_complex_double(0.0, 0.0), make_complex_double(0.0, 0.0)};

        zsytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zsytrd lower 2x2 info");
        ASSERT_EQ_DBL(creal(d[0]), 4.0, 1.0E-12, "zsytrd lower d0 real");
        ASSERT_EQ_DBL(creal(d[1]), 3.0, 1.0E-12, "zsytrd lower d1 real");
        ASSERT_EQ_DBL(creal(e[0]), 1.5, 1.0E-12, "zsytrd lower e0 real");
        ASSERT_EQ_DBL(cimag(e[0]), 0.25, 1.0E-12, "zsytrd lower e0 imag");
        ASSERT_EQ_DBL(creal(tau[0]), 0.0, 1.0E-12, "zsytrd lower tau real");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 1.0E-12, "zsytrd lower tau imag");
    }

    TEST_CASE("3x3 upper reduction uses the far off-diagonal entry");
    {
        char uplo = 'U';
        int n = 3;
        int lda = 3;
        int lwork = 3;
        int info = -1;
        double _Complex a[9] = {
            make_complex_double(4.0, 0.0), make_complex_double(0.0, 0.0), make_complex_double(0.0, 0.0),
            make_complex_double(0.0, 0.0), make_complex_double(3.0, 0.0), make_complex_double(0.0, 0.0),
            make_complex_double(2.0, 0.0), make_complex_double(0.0, 0.0), make_complex_double(6.0, 0.0)};
        double _Complex d[3] = {0};
        double _Complex e[2] = {0};
        double _Complex tau[2] = {0};
        double _Complex work[3] = {0};

        zsytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zsytrd upper 3x3 info");
        ASSERT_EQ_DBL(creal(d[0]), 3.0, 1.0E-12, "zsytrd upper 3x3 d0 real");
        ASSERT_EQ_DBL(creal(d[1]), 4.0, 1.0E-12, "zsytrd upper 3x3 d1 real");
        ASSERT_EQ_DBL(creal(d[2]), 6.0, 1.0E-12, "zsytrd upper 3x3 d2 real");
        ASSERT_EQ_DBL(creal(e[0]), 0.0, 1.0E-12, "zsytrd upper 3x3 e0 real");
        ASSERT_EQ_DBL(creal(e[1]), 2.0, 1.0E-12, "zsytrd upper 3x3 e1 real");
        ASSERT_EQ_DBL(creal(tau[0]), 0.0, 1.0E-12, "zsytrd upper 3x3 tau0 real");
        ASSERT_EQ_DBL(creal(tau[1]), 1.0, 1.0E-12, "zsytrd upper 3x3 tau1 real");
    }

    TEST_CASE("3x3 lower reduction uses the far off-diagonal entry");
    {
        char uplo = 'L';
        int n = 3;
        int lda = 3;
        int lwork = 3;
        int info = -1;
        double _Complex a[9] = {
            make_complex_double(4.0, 0.0), make_complex_double(0.0, 0.0), make_complex_double(2.0, 0.0),
            make_complex_double(0.0, 0.0), make_complex_double(3.0, 0.0), make_complex_double(0.0, 0.0),
            make_complex_double(0.0, 0.0), make_complex_double(0.0, 0.0), make_complex_double(6.0, 0.0)};
        double _Complex d[3] = {0};
        double _Complex e[2] = {0};
        double _Complex tau[2] = {0};
        double _Complex work[3] = {0};

        zsytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zsytrd lower 3x3 info");
        ASSERT_EQ_DBL(creal(d[0]), 4.0, 1.0E-12, "zsytrd lower 3x3 d0 real");
        ASSERT_EQ_DBL(creal(d[1]), 6.0, 1.0E-12, "zsytrd lower 3x3 d1 real");
        ASSERT_EQ_DBL(creal(d[2]), 3.0, 1.0E-12, "zsytrd lower 3x3 d2 real");
        ASSERT_EQ_DBL(creal(e[0]), 2.0, 1.0E-12, "zsytrd lower 3x3 e0 real");
        ASSERT_EQ_DBL(creal(e[1]), 0.0, 1.0E-12, "zsytrd lower 3x3 e1 real");
        ASSERT_EQ_DBL(creal(tau[0]), 1.0, 1.0E-12, "zsytrd lower 3x3 tau0 real");
        ASSERT_EQ_DBL(creal(tau[1]), 0.0, 1.0E-12, "zsytrd lower 3x3 tau1 real");
    }
}

int main(void) {
    srand(42);
    test_zsytrd_basic();
    print_test_summary("zsytrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
