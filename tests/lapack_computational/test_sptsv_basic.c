#include "../test_common.h"
#include <blas_reference.h>

static void test_sptsv_basic(void) {
    TEST_SUITE("sptsv_ basic");

    TEST_CASE("negative sizes and short ldb report argument errors");
    {
        int n = -1;
        int nrhs = 1;
        float d[2] = {4.0F, 5.0F};
        float e[1] = {2.0F};
        float b[2] = {8.0F, 12.0F};
        int ldb = 2;
        int info = 0;

        sptsv_(&n, &nrhs, d, e, b, &ldb, &info);
        ASSERT_EQ_INT(-1, info, "sptsv negative n info");

        n = 2;
        nrhs = -1;
        info = 0;
        sptsv_(&n, &nrhs, d, e, b, &ldb, &info);
        ASSERT_EQ_INT(-2, info, "sptsv negative nrhs info");

        nrhs = 1;
        ldb = 1;
        info = 0;
        sptsv_(&n, &nrhs, d, e, b, &ldb, &info);
        ASSERT_EQ_INT(-6, info, "sptsv short ldb info");
    }

    TEST_CASE("n=0 quick return preserves inputs");
    {
        int n = 0;
        int nrhs = 1;
        float d[1] = {4.0F};
        float e[1] = {2.0F};
        float b[1] = {8.0F};
        int ldb = 1;
        int info = -123;

        sptsv_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "sptsv n=0 info");
        ASSERT_EQ_FLT(d[0], 4.0F, 0.0F, "sptsv n=0 preserves d");
        ASSERT_EQ_FLT(e[0], 2.0F, 0.0F, "sptsv n=0 preserves e");
        ASSERT_EQ_FLT(b[0], 8.0F, 0.0F, "sptsv n=0 preserves b");
    }

    TEST_CASE("nrhs=0 still factors the matrix but preserves B");
    {
        int n = 2;
        int nrhs = 0;
        float d[2] = {4.0F, 5.0F};
        float e[1] = {2.0F};
        float b[2] = {8.0F, 12.0F};
        int ldb = 2;
        int info = -123;

        sptsv_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "sptsv nrhs=0 info");
        ASSERT_EQ_FLT(d[0], 4.0F, 0.0F, "sptsv nrhs=0 d[0]");
        ASSERT_EQ_FLT(d[1], 4.0F, 1.0E-7F, "sptsv nrhs=0 d[1]");
        ASSERT_EQ_FLT(e[0], 0.5F, 1.0E-7F, "sptsv nrhs=0 e[0]");
        ASSERT_EQ_FLT(b[0], 8.0F, 0.0F, "sptsv nrhs=0 preserves b[0]");
        ASSERT_EQ_FLT(b[1], 12.0F, 0.0F, "sptsv nrhs=0 preserves b[1]");
    }

    TEST_CASE("2x2 solve factors in place and solves multiple right hand sides");
    {
        int n = 2;
        int nrhs = 2;
        float d[2] = {4.0F, 5.0F};
        float e[1] = {2.0F};
        float b[4] = {8.0F, 12.0F, 2.0F, 13.0F};
        int ldb = 2;
        int info = -123;

        sptsv_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "sptsv 2x2 info");
        ASSERT_EQ_FLT(d[0], 4.0F, 0.0F, "sptsv 2x2 d[0]");
        ASSERT_EQ_FLT(d[1], 4.0F, 1.0E-7F, "sptsv 2x2 d[1]");
        ASSERT_EQ_FLT(e[0], 0.5F, 1.0E-7F, "sptsv 2x2 e[0]");
        ASSERT_EQ_FLT(b[0], 1.0F, 1.0E-7F, "sptsv rhs0 x[0]");
        ASSERT_EQ_FLT(b[1], 2.0F, 1.0E-7F, "sptsv rhs0 x[1]");
        ASSERT_EQ_FLT(b[2], -1.0F, 1.0E-7F, "sptsv rhs1 x[0]");
        ASSERT_EQ_FLT(b[3], 3.0F, 1.0E-7F, "sptsv rhs1 x[1]");
    }

    TEST_CASE("factorization failure returns the pivot index and leaves B untouched");
    {
        int n = 2;
        int nrhs = 1;
        float d[2] = {4.0F, 1.0F};
        float e[1] = {2.0F};
        float b[2] = {8.0F, 12.0F};
        int ldb = 2;
        int info = -123;

        sptsv_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(2, info, "sptsv factorization failure info");
        ASSERT_EQ_FLT(d[0], 4.0F, 0.0F, "sptsv failure d[0]");
        ASSERT_EQ_FLT(d[1], 0.0F, 1.0E-7F, "sptsv failure d[1]");
        ASSERT_EQ_FLT(e[0], 0.5F, 1.0E-7F, "sptsv failure e[0]");
        ASSERT_EQ_FLT(b[0], 8.0F, 0.0F, "sptsv failure preserves b[0]");
        ASSERT_EQ_FLT(b[1], 12.0F, 0.0F, "sptsv failure preserves b[1]");
    }
}

int main(void) {
    srand(42);
    test_sptsv_basic();
    print_test_summary("sptsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}