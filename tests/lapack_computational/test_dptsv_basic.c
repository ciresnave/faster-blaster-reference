#include "../test_common.h"
#include <blas_reference.h>

static void test_dptsv_basic(void) {
    TEST_SUITE("dptsv_ basic");

    TEST_CASE("negative sizes and short ldb report argument errors");
    {
        int n = -1;
        int nrhs = 1;
        double d[2] = {4.0, 5.0};
        double e[1] = {2.0};
        double b[2] = {8.0, 12.0};
        int ldb = 2;
        int info = 0;

        dptsv_(&n, &nrhs, d, e, b, &ldb, &info);
        ASSERT_EQ_INT(-1, info, "dptsv negative n info");

        n = 2;
        nrhs = -1;
        info = 0;
        dptsv_(&n, &nrhs, d, e, b, &ldb, &info);
        ASSERT_EQ_INT(-2, info, "dptsv negative nrhs info");

        nrhs = 1;
        ldb = 1;
        info = 0;
        dptsv_(&n, &nrhs, d, e, b, &ldb, &info);
        ASSERT_EQ_INT(-6, info, "dptsv short ldb info");
    }

    TEST_CASE("n=0 quick return preserves inputs");
    {
        int n = 0;
        int nrhs = 1;
        double d[1] = {4.0};
        double e[1] = {2.0};
        double b[1] = {8.0};
        int ldb = 1;
        int info = -123;

        dptsv_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "dptsv n=0 info");
        ASSERT_EQ_DBL(d[0], 4.0, 0.0, "dptsv n=0 preserves d");
        ASSERT_EQ_DBL(e[0], 2.0, 0.0, "dptsv n=0 preserves e");
        ASSERT_EQ_DBL(b[0], 8.0, 0.0, "dptsv n=0 preserves b");
    }

    TEST_CASE("nrhs=0 still factors the matrix but preserves B");
    {
        int n = 2;
        int nrhs = 0;
        double d[2] = {4.0, 5.0};
        double e[1] = {2.0};
        double b[2] = {8.0, 12.0};
        int ldb = 2;
        int info = -123;

        dptsv_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "dptsv nrhs=0 info");
        ASSERT_EQ_DBL(d[0], 4.0, 0.0, "dptsv nrhs=0 d[0]");
        ASSERT_EQ_DBL(d[1], 4.0, 1.0E-12, "dptsv nrhs=0 d[1]");
        ASSERT_EQ_DBL(e[0], 0.5, 1.0E-12, "dptsv nrhs=0 e[0]");
        ASSERT_EQ_DBL(b[0], 8.0, 0.0, "dptsv nrhs=0 preserves b[0]");
        ASSERT_EQ_DBL(b[1], 12.0, 0.0, "dptsv nrhs=0 preserves b[1]");
    }

    TEST_CASE("2x2 solve factors in place and solves multiple right hand sides");
    {
        int n = 2;
        int nrhs = 2;
        double d[2] = {4.0, 5.0};
        double e[1] = {2.0};
        double b[4] = {8.0, 12.0, 2.0, 13.0};
        int ldb = 2;
        int info = -123;

        dptsv_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "dptsv 2x2 info");
        ASSERT_EQ_DBL(d[0], 4.0, 0.0, "dptsv 2x2 d[0]");
        ASSERT_EQ_DBL(d[1], 4.0, 1.0E-12, "dptsv 2x2 d[1]");
        ASSERT_EQ_DBL(e[0], 0.5, 1.0E-12, "dptsv 2x2 e[0]");
        ASSERT_EQ_DBL(b[0], 1.0, 1.0E-12, "dptsv rhs0 x[0]");
        ASSERT_EQ_DBL(b[1], 2.0, 1.0E-12, "dptsv rhs0 x[1]");
        ASSERT_EQ_DBL(b[2], -1.0, 1.0E-12, "dptsv rhs1 x[0]");
        ASSERT_EQ_DBL(b[3], 3.0, 1.0E-12, "dptsv rhs1 x[1]");
    }

    TEST_CASE("factorization failure returns the pivot index and leaves B untouched");
    {
        int n = 2;
        int nrhs = 1;
        double d[2] = {4.0, 1.0};
        double e[1] = {2.0};
        double b[2] = {8.0, 12.0};
        int ldb = 2;
        int info = -123;

        dptsv_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(2, info, "dptsv factorization failure info");
        ASSERT_EQ_DBL(d[0], 4.0, 0.0, "dptsv failure d[0]");
        ASSERT_EQ_DBL(d[1], 0.0, 1.0E-12, "dptsv failure d[1]");
        ASSERT_EQ_DBL(e[0], 0.5, 1.0E-12, "dptsv failure e[0]");
        ASSERT_EQ_DBL(b[0], 8.0, 0.0, "dptsv failure preserves b[0]");
        ASSERT_EQ_DBL(b[1], 12.0, 0.0, "dptsv failure preserves b[1]");
    }
}

int main(void) {
    srand(42);
    test_dptsv_basic();
    print_test_summary("dptsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}