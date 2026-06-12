#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_cd(double real_part, double imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_zhetrs_basic(void) {
    TEST_SUITE("zhetrs_ basic");

    TEST_CASE("Invalid uplo returns argument error");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int info = 0;
        int ipiv[1] = {1};
        double _Complex a[1] = {make_cd(4.0, 0.0)};
        double _Complex b[1] = {make_cd(8.0, 0.0)};

        zhetrs_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(-1, info, "zhetrs invalid uplo");
    }

    TEST_CASE("Negative n and nrhs return argument errors");
    {
        char uplo = 'L';
        int n = -1;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int info = 0;
        int ipiv[1] = {1};
        double _Complex a[1] = {make_cd(4.0, 0.0)};
        double _Complex b[1] = {make_cd(8.0, 0.0)};

        zhetrs_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(-2, info, "zhetrs negative n");

        n = 1;
        nrhs = -1;
        zhetrs_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(-3, info, "zhetrs negative nrhs");
    }

    TEST_CASE("Invalid lda and ldb are rejected");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 1;
        int ldb = 2;
        int info = 0;
        int ipiv[2] = {1, 2};
        double _Complex a[4] = {make_cd(4.0, 0.0), make_cd(0.25, -0.25), make_cd(0.0, 0.0), make_cd(2.5, 0.0)};
        double _Complex b[2] = {make_cd(5.0, 1.0), make_cd(4.0, -1.0)};

        zhetrs_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(-5, info, "zhetrs invalid lda");

        lda = 2;
        ldb = 1;
        zhetrs_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(-8, info, "zhetrs invalid ldb");
    }

    TEST_CASE("Quick return for n=0 and nrhs=0 succeeds");
    {
        char uplo = 'U';
        int n = 0;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int info = -1;
        int ipiv[1] = {1};
        double _Complex a[1] = {make_cd(0.0, 0.0)};
        double _Complex b[1] = {make_cd(0.0, 0.0)};

        zhetrs_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(0, info, "zhetrs n=0 info");

        n = 1;
        nrhs = 0;
        zhetrs_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(0, info, "zhetrs nrhs=0 info");
    }

    TEST_CASE("Lower factorization solves a 2x2 system exactly");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        int info = -1;
        int ipiv[2] = {1, 2};
        double _Complex a[4] = {make_cd(4.0, 0.0), make_cd(0.25, -0.25), make_cd(0.0, 0.0), make_cd(2.5, 0.0)};
        double _Complex b[2] = {make_cd(5.0, 1.0), make_cd(4.0, -1.0)};

        zhetrs_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(0, info, "zhetrs lower info");
        ASSERT_EQ_DBL(1.0, __real__ b[0], 1.0E-12, "zhetrs lower x0 real");
        ASSERT_EQ_DBL(0.0, __imag__ b[0], 1.0E-12, "zhetrs lower x0 imag");
        ASSERT_EQ_DBL(1.0, __real__ b[1], 1.0E-12, "zhetrs lower x1 real");
        ASSERT_EQ_DBL(0.0, __imag__ b[1], 1.0E-12, "zhetrs lower x1 imag");
    }

    TEST_CASE("Upper factorization solves a 2x2 system exactly");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        int info = -1;
        int ipiv[2] = {1, 2};
        double _Complex a[4] = {make_cd(4.0, 0.0), make_cd(0.0, 0.0), make_cd(0.25, 0.25), make_cd(2.5, 0.0)};
        double _Complex b[2] = {make_cd(5.0, 1.0), make_cd(4.0, -1.0)};

        zhetrs_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(0, info, "zhetrs upper info");
        ASSERT_EQ_DBL(1.0, __real__ b[0], 1.0E-12, "zhetrs upper x0 real");
        ASSERT_EQ_DBL(0.0, __imag__ b[0], 1.0E-12, "zhetrs upper x0 imag");
        ASSERT_EQ_DBL(1.0, __real__ b[1], 1.0E-12, "zhetrs upper x1 real");
        ASSERT_EQ_DBL(0.0, __imag__ b[1], 1.0E-12, "zhetrs upper x1 imag");
    }

    TEST_CASE("Lower factorization handles multiple right-hand sides");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 2;
        int lda = 2;
        int ldb = 2;
        int info = -1;
        int ipiv[2] = {1, 2};
        double _Complex a[4] = {make_cd(4.0, 0.0), make_cd(0.25, -0.25), make_cd(0.0, 0.0), make_cd(2.5, 0.0)};
        double _Complex b[4] = {make_cd(5.0, 1.0), make_cd(4.0, -1.0), make_cd(7.0, -1.0), make_cd(-1.0, -2.0)};

        zhetrs_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(0, info, "zhetrs multi rhs info");
        ASSERT_EQ_DBL(1.0, __real__ b[0], 1.0E-12, "zhetrs rhs0 x0 real");
        ASSERT_EQ_DBL(1.0, __real__ b[1], 1.0E-12, "zhetrs rhs0 x1 real");
        ASSERT_EQ_DBL(2.0, __real__ b[2], 1.0E-12, "zhetrs rhs1 x0 real");
        ASSERT_EQ_DBL(-1.0, __real__ b[3], 1.0E-12, "zhetrs rhs1 x1 real");
        ASSERT_EQ_DBL(0.0, __imag__ b[0], 1.0E-12, "zhetrs rhs0 x0 imag");
        ASSERT_EQ_DBL(0.0, __imag__ b[1], 1.0E-12, "zhetrs rhs0 x1 imag");
        ASSERT_EQ_DBL(0.0, __imag__ b[2], 1.0E-12, "zhetrs rhs1 x0 imag");
        ASSERT_EQ_DBL(0.0, __imag__ b[3], 1.0E-12, "zhetrs rhs1 x1 imag");
    }
}

int main(void) {
    srand(42);
    test_zhetrs_basic();
    print_test_summary("zhetrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
