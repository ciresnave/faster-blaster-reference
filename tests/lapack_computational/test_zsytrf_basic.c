/* Deterministic tests for zsytrf_. */
#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_complex_double(double real_part, double imag_part) {
    double _Complex value = 0.0;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static void test_zsytrf_basic(void) {
    TEST_SUITE("zsytrf_ basic");

    TEST_CASE("Invalid uplo is rejected");
    {
        char uplo = 'X';
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        int ipiv[1] = {0};
        double _Complex a[1] = {make_complex_double(4.0, 0.0)};
        double _Complex work[1] = {make_complex_double(0.0, 0.0)};

        zsytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(-1, info, "zsytrf rejects invalid uplo");
    }

    TEST_CASE("Invalid dimensions are rejected");
    {
        char uplo = 'L';
        int n = -1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        int ipiv[1] = {0};
        double _Complex a[1] = {make_complex_double(4.0, 0.0)};
        double _Complex work[1] = {make_complex_double(0.0, 0.0)};

        zsytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(-2, info, "zsytrf rejects negative n");

        n = 2;
        lda = 1;
        zsytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(-4, info, "zsytrf rejects too-small lda");
    }

    TEST_CASE("Workspace query and insufficient work handling");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int lwork = -1;
        int info = 0;
        int ipiv[2] = {0, 0};
        double _Complex a[4] = {make_complex_double(4.0, 0.0), make_complex_double(0.0, 0.0),
                                make_complex_double(2.0, 0.0), make_complex_double(5.0, 0.0)};
        double _Complex work[1] = {make_complex_double(0.0, 0.0)};

        zsytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zsytrf workspace query info");
        ASSERT_EQ_DBL(creal(work[0]), 2.0, 1.0E-12, "zsytrf workspace query size");
        ASSERT_EQ_DBL(cimag(work[0]), 0.0, 0.0, "zsytrf workspace query imag");

        lwork = 0;
        zsytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(-7, info, "zsytrf rejects insufficient work");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char uplo = 'L';
        int n = 0;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        int ipiv[1] = {0};
        double _Complex a[1] = {make_complex_double(0.0, 0.0)};
        double _Complex work[1] = {make_complex_double(0.0, 0.0)};

        zsytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zsytrf quick return info");
    }

    TEST_CASE("Singular diagonal reports pivot failure");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        int ipiv[1] = {0};
        double _Complex a[1] = {make_complex_double(0.0, 0.0)};
        double _Complex work[1] = {make_complex_double(0.0, 0.0)};

        zsytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(1, info, "zsytrf singular diagonal info");
    }

    TEST_CASE("2x2 lower symmetric matrix factors into LDLT form");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int lwork = 1;
        int info = -1;
        int ipiv[2] = {0, 0};
        double _Complex a[4] = {make_complex_double(4.0, 0.0), make_complex_double(2.0, 0.0),
                                make_complex_double(0.0, 0.0), make_complex_double(5.0, 0.0)};
        double _Complex work[1] = {make_complex_double(0.0, 0.0)};

        zsytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zsytrf lower factor info");
        ASSERT_EQ_INT(1, ipiv[0], "zsytrf lower pivot 0");
        ASSERT_EQ_INT(2, ipiv[1], "zsytrf lower pivot 1");
        ASSERT_EQ_DBL(creal(a[1]), 0.5, 1.0E-12, "zsytrf lower multiplier real");
        ASSERT_EQ_DBL(cimag(a[1]), 0.0, 1.0E-12, "zsytrf lower multiplier imag");
        ASSERT_EQ_DBL(creal(a[3]), 4.0, 1.0E-12, "zsytrf lower trailing diagonal real");
        ASSERT_EQ_DBL(cimag(a[3]), 0.0, 1.0E-12, "zsytrf lower trailing diagonal imag");
    }

    TEST_CASE("2x2 upper symmetric matrix factors into UDTU form");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int lwork = 1;
        int info = -1;
        int ipiv[2] = {0, 0};
        double _Complex a[4] = {make_complex_double(4.0, 0.0), make_complex_double(0.0, 0.0),
                                make_complex_double(2.0, 0.0), make_complex_double(5.0, 0.0)};
        double _Complex work[1] = {make_complex_double(0.0, 0.0)};

        zsytrf_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zsytrf upper factor info");
        ASSERT_EQ_INT(1, ipiv[0], "zsytrf upper pivot 0");
        ASSERT_EQ_INT(2, ipiv[1], "zsytrf upper pivot 1");
        ASSERT_EQ_DBL(creal(a[0]), 3.2, 1.0E-12, "zsytrf upper leading diagonal real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0E-12, "zsytrf upper leading diagonal imag");
        ASSERT_EQ_DBL(creal(a[2]), 0.4, 1.0E-12, "zsytrf upper multiplier real");
        ASSERT_EQ_DBL(cimag(a[2]), 0.0, 1.0E-12, "zsytrf upper multiplier imag");
        ASSERT_EQ_DBL(creal(a[3]), 5.0, 1.0E-12, "zsytrf upper pivot diagonal real");
        ASSERT_EQ_DBL(cimag(a[3]), 0.0, 1.0E-12, "zsytrf upper pivot diagonal imag");
    }
}

int main(void) {
    srand(42);
    test_zsytrf_basic();
    print_test_summary("zsytrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
