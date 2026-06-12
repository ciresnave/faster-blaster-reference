#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_cd(double real_part, double imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_zhptrs_basic(void) {
    TEST_SUITE("zhptrs_ basic");

    TEST_CASE("Invalid uplo returns argument error");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        int ipiv[1] = {1};
        double _Complex ap[1] = {make_cd(4.0, 0.0)};
        double _Complex b[1] = {make_cd(8.0, 0.0)};

        zhptrs_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(-1, info, "zhptrs invalid uplo");
    }

    TEST_CASE("Negative n returns argument error");
    {
        char uplo = 'U';
        int n = -1;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        int ipiv[1] = {1};
        double _Complex ap[1] = {make_cd(4.0, 0.0)};
        double _Complex b[1] = {make_cd(8.0, 0.0)};

        zhptrs_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(-2, info, "zhptrs negative n");
    }

    TEST_CASE("Negative nrhs returns argument error");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = -1;
        int ldb = 1;
        int info = 0;
        int ipiv[1] = {1};
        double _Complex ap[1] = {make_cd(4.0, 0.0)};
        double _Complex b[1] = {make_cd(8.0, 0.0)};

        zhptrs_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(-3, info, "zhptrs negative nrhs");
    }

    TEST_CASE("Invalid ldb returns argument error");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        int ipiv[2] = {1, 2};
        double _Complex ap[3] = {make_cd(4.0, 0.0), make_cd(0.25, 0.25), make_cd(2.5, 0.0)};
        double _Complex b[2] = {make_cd(5.0, 1.0), make_cd(4.0, -1.0)};

        zhptrs_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(-7, info, "zhptrs invalid ldb");
    }

    TEST_CASE("Quick return for n=0 succeeds");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 1;
        int ldb = 1;
        int info = -1;
        int ipiv[1] = {1};
        double _Complex ap[1] = {make_cd(0.0, 0.0)};
        double _Complex b[1] = {make_cd(0.0, 0.0)};

        zhptrs_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(0, info, "zhptrs n=0 info");
    }

    TEST_CASE("Quick return for nrhs=0 succeeds");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 0;
        int ldb = 1;
        int info = -1;
        int ipiv[1] = {1};
        double _Complex ap[1] = {make_cd(4.0, 0.0)};
        double _Complex b[1] = {make_cd(8.0, 0.0)};

        zhptrs_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(0, info, "zhptrs nrhs=0 info");
    }

    TEST_CASE("Lower packed factorization solves a 2x2 system exactly");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        int ipiv[2] = {1, 2};
        double _Complex ap[3] = {make_cd(4.0, 0.0), make_cd(0.25, -0.25), make_cd(2.5, 0.0)};
        double _Complex b[2] = {make_cd(5.0, 1.0), make_cd(4.0, -1.0)};

        zhptrs_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(0, info, "zhptrs lower solve info");
        ASSERT_EQ_DBL(1.0, __real__ b[0], 1.0E-12, "zhptrs lower x0 real");
        ASSERT_EQ_DBL(0.0, __imag__ b[0], 1.0E-12, "zhptrs lower x0 imag");
        ASSERT_EQ_DBL(1.0, __real__ b[1], 1.0E-12, "zhptrs lower x1 real");
        ASSERT_EQ_DBL(0.0, __imag__ b[1], 1.0E-12, "zhptrs lower x1 imag");
    }

    TEST_CASE("Upper packed factorization solves the same 2x2 system exactly");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        int ipiv[2] = {1, 2};
        double _Complex ap[3] = {make_cd(10.0 / 3.0, 0.0), make_cd(1.0 / 3.0, 1.0 / 3.0), make_cd(3.0, 0.0)};
        double _Complex b[2] = {make_cd(5.0, 1.0), make_cd(4.0, -1.0)};

        zhptrs_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(0, info, "zhptrs upper solve info");
        ASSERT_EQ_DBL(1.0, __real__ b[0], 1.0E-12, "zhptrs upper x0 real");
        ASSERT_EQ_DBL(0.0, __imag__ b[0], 1.0E-12, "zhptrs upper x0 imag");
        ASSERT_EQ_DBL(1.0, __real__ b[1], 1.0E-12, "zhptrs upper x1 real");
        ASSERT_EQ_DBL(0.0, __imag__ b[1], 1.0E-12, "zhptrs upper x1 imag");
    }

    TEST_CASE("Lower packed factorization handles multiple right-hand sides");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 2;
        int ldb = 2;
        int info = -1;
        int ipiv[2] = {1, 2};
        double _Complex ap[3] = {make_cd(4.0, 0.0), make_cd(0.25, -0.25), make_cd(2.5, 0.0)};
        double _Complex b[4] = {make_cd(5.0, 1.0), make_cd(4.0, -1.0), make_cd(7.0, -1.0), make_cd(-1.0, -2.0)};

        zhptrs_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(0, info, "zhptrs multi rhs info");
        ASSERT_EQ_DBL(1.0, __real__ b[0], 1.0E-12, "zhptrs multi rhs0 x0 real");
        ASSERT_EQ_DBL(1.0, __real__ b[1], 1.0E-12, "zhptrs multi rhs0 x1 real");
        ASSERT_EQ_DBL(2.0, __real__ b[2], 1.0E-12, "zhptrs multi rhs1 x0 real");
        ASSERT_EQ_DBL(-1.0, __real__ b[3], 1.0E-12, "zhptrs multi rhs1 x1 real");
        ASSERT_EQ_DBL(0.0, __imag__ b[0], 1.0E-12, "zhptrs multi rhs0 x0 imag");
        ASSERT_EQ_DBL(0.0, __imag__ b[1], 1.0E-12, "zhptrs multi rhs0 x1 imag");
        ASSERT_EQ_DBL(0.0, __imag__ b[2], 1.0E-12, "zhptrs multi rhs1 x0 imag");
        ASSERT_EQ_DBL(0.0, __imag__ b[3], 1.0E-12, "zhptrs multi rhs1 x1 imag");
    }
}

int main(void) {
    srand(42);
    test_zhptrs_basic();
    print_test_summary("zhptrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
