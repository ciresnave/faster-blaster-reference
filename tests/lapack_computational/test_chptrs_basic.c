#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_cf(float real_part, float imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_chptrs_basic(void) {
    TEST_SUITE("chptrs_ basic");

    TEST_CASE("Invalid uplo returns argument error");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        int ipiv[1] = {1};
        float _Complex ap[1] = {make_cf(4.0F, 0.0F)};
        float _Complex b[1] = {make_cf(8.0F, 0.0F)};

        chptrs_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(-1, info, "chptrs invalid uplo");
    }

    TEST_CASE("Negative n returns argument error");
    {
        char uplo = 'U';
        int n = -1;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        int ipiv[1] = {1};
        float _Complex ap[1] = {make_cf(4.0F, 0.0F)};
        float _Complex b[1] = {make_cf(8.0F, 0.0F)};

        chptrs_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(-2, info, "chptrs negative n");
    }

    TEST_CASE("Negative nrhs returns argument error");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = -1;
        int ldb = 1;
        int info = 0;
        int ipiv[1] = {1};
        float _Complex ap[1] = {make_cf(4.0F, 0.0F)};
        float _Complex b[1] = {make_cf(8.0F, 0.0F)};

        chptrs_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(-3, info, "chptrs negative nrhs");
    }

    TEST_CASE("Invalid ldb returns argument error");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        int ipiv[2] = {1, 2};
        float _Complex ap[3] = {make_cf(4.0F, 0.0F), make_cf(0.25F, 0.25F), make_cf(2.5F, 0.0F)};
        float _Complex b[2] = {make_cf(5.0F, 1.0F), make_cf(4.0F, -1.0F)};

        chptrs_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(-7, info, "chptrs invalid ldb");
    }

    TEST_CASE("Quick return for n=0 succeeds");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 1;
        int ldb = 1;
        int info = -1;
        int ipiv[1] = {1};
        float _Complex ap[1] = {make_cf(0.0F, 0.0F)};
        float _Complex b[1] = {make_cf(0.0F, 0.0F)};

        chptrs_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(0, info, "chptrs n=0 info");
    }

    TEST_CASE("Quick return for nrhs=0 succeeds");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 0;
        int ldb = 1;
        int info = -1;
        int ipiv[1] = {1};
        float _Complex ap[1] = {make_cf(4.0F, 0.0F)};
        float _Complex b[1] = {make_cf(8.0F, 0.0F)};

        chptrs_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(0, info, "chptrs nrhs=0 info");
    }

    TEST_CASE("Lower packed factorization solves a 2x2 system exactly");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        int ipiv[2] = {1, 2};
        float _Complex ap[3] = {make_cf(4.0F, 0.0F), make_cf(0.25F, -0.25F), make_cf(2.5F, 0.0F)};
        float _Complex b[2] = {make_cf(5.0F, 1.0F), make_cf(4.0F, -1.0F)};

        chptrs_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(0, info, "chptrs lower solve info");
        ASSERT_EQ_FLT(1.0F, __real__ b[0], 1.0E-5F, "chptrs lower x0 real");
        ASSERT_EQ_FLT(0.0F, __imag__ b[0], 1.0E-5F, "chptrs lower x0 imag");
        ASSERT_EQ_FLT(1.0F, __real__ b[1], 1.0E-5F, "chptrs lower x1 real");
        ASSERT_EQ_FLT(0.0F, __imag__ b[1], 1.0E-5F, "chptrs lower x1 imag");
    }

    TEST_CASE("Upper packed factorization solves the same 2x2 system exactly");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        int ipiv[2] = {1, 2};
        float _Complex ap[3] = {make_cf(10.0F / 3.0F, 0.0F), make_cf(1.0F / 3.0F, 1.0F / 3.0F), make_cf(3.0F, 0.0F)};
        float _Complex b[2] = {make_cf(5.0F, 1.0F), make_cf(4.0F, -1.0F)};

        chptrs_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(0, info, "chptrs upper solve info");
        ASSERT_EQ_FLT(1.0F, __real__ b[0], 1.0E-5F, "chptrs upper x0 real");
        ASSERT_EQ_FLT(0.0F, __imag__ b[0], 1.0E-5F, "chptrs upper x0 imag");
        ASSERT_EQ_FLT(1.0F, __real__ b[1], 1.0E-5F, "chptrs upper x1 real");
        ASSERT_EQ_FLT(0.0F, __imag__ b[1], 1.0E-5F, "chptrs upper x1 imag");
    }

    TEST_CASE("Lower packed factorization handles multiple right-hand sides");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 2;
        int ldb = 2;
        int info = -1;
        int ipiv[2] = {1, 2};
        float _Complex ap[3] = {make_cf(4.0F, 0.0F), make_cf(0.25F, -0.25F), make_cf(2.5F, 0.0F)};
        float _Complex b[4] = {make_cf(5.0F, 1.0F), make_cf(4.0F, -1.0F), make_cf(7.0F, -1.0F), make_cf(-1.0F, -2.0F)};

        chptrs_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(0, info, "chptrs multi rhs info");
        ASSERT_EQ_FLT(1.0F, __real__ b[0], 1.0E-5F, "chptrs multi rhs0 x0 real");
        ASSERT_EQ_FLT(1.0F, __real__ b[1], 1.0E-5F, "chptrs multi rhs0 x1 real");
        ASSERT_EQ_FLT(2.0F, __real__ b[2], 1.0E-5F, "chptrs multi rhs1 x0 real");
        ASSERT_EQ_FLT(-1.0F, __real__ b[3], 1.0E-5F, "chptrs multi rhs1 x1 real");
        ASSERT_EQ_FLT(0.0F, __imag__ b[0], 1.0E-5F, "chptrs multi rhs0 x0 imag");
        ASSERT_EQ_FLT(0.0F, __imag__ b[1], 1.0E-5F, "chptrs multi rhs0 x1 imag");
        ASSERT_EQ_FLT(0.0F, __imag__ b[2], 1.0E-5F, "chptrs multi rhs1 x0 imag");
        ASSERT_EQ_FLT(0.0F, __imag__ b[3], 1.0E-5F, "chptrs multi rhs1 x1 imag");
    }
}

int main(void) {
    srand(42);
    test_chptrs_basic();
    print_test_summary("chptrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
