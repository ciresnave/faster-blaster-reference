#include "../test_common.h"
#include <stdlib.h>

typedef int integer;
typedef double doublereal;

extern void dggglm_(integer *n, integer *m, integer *p, doublereal *a, integer *lda, doublereal *b, integer *ldb,
                    doublereal *d__, doublereal *x, doublereal *y, doublereal *work, integer *lwork, integer *info);

static void test_dggglm_basic(void) {
    TEST_SUITE("dggglm_ basic");

    TEST_CASE("Workspace query");
    {
        integer n = 1;
        integer m = 1;
        integer p = 1;
        integer lda = 1;
        integer ldb = 1;
        integer lwork = -1;
        integer info = -1;
        doublereal a[1] = {2.0};
        doublereal b[1] = {1.0};
        doublereal rhs[1] = {5.0};
        doublereal x[1] = {0.0};
        doublereal y[1] = {0.0};
        doublereal work[1] = {0.0};

        dggglm_(&n, &m, &p, a, &lda, b, &ldb, rhs, x, y, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "dggglm_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 3.0, "dggglm_ reports nontrivial workspace");
    }

    TEST_CASE("Too-small workspace is rejected");
    {
        integer n = 1;
        integer m = 1;
        integer p = 1;
        integer lda = 1;
        integer ldb = 1;
        integer lwork = 2;
        integer info = -1;
        doublereal a[1] = {2.0};
        doublereal b[1] = {1.0};
        doublereal rhs[1] = {5.0};
        doublereal x[1] = {0.0};
        doublereal y[1] = {0.0};
        doublereal work[2] = {0.0, 0.0};

        dggglm_(&n, &m, &p, a, &lda, b, &ldb, rhs, x, y, work, &lwork, &info);

        ASSERT_EQ_INT(info, -12, "dggglm_ rejects insufficient workspace");
    }

    TEST_CASE("N equals zero clears Y outputs");
    {
        integer n = 0;
        integer m = 0;
        integer p = 2;
        integer lda = 1;
        integer ldb = 1;
        integer lwork = 1;
        integer info = -1;
        doublereal a[1] = {0.0};
        doublereal b[1] = {0.0};
        doublereal rhs[1] = {0.0};
        doublereal x[1] = {7.0};
        doublereal y[2] = {8.0, 9.0};
        doublereal work[1] = {0.0};

        dggglm_(&n, &m, &p, a, &lda, b, &ldb, rhs, x, y, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "dggglm_ quick return succeeds when n and m are zero");
        ASSERT_EQ_DBL(y[0], 0.0, 1.0E-12, "dggglm_ clears first y entry on quick return");
        ASSERT_EQ_DBL(y[1], 0.0, 1.0E-12, "dggglm_ clears second y entry on quick return");
    }

    TEST_CASE("Singular T22 reports first failure path");
    {
        integer n = 1;
        integer m = 0;
        integer p = 1;
        integer lda = 1;
        integer ldb = 1;
        integer lwork = 8;
        integer info = -1;
        doublereal a[1] = {0.0};
        doublereal b[1] = {0.0};
        doublereal rhs[1] = {5.0};
        doublereal x[1] = {-1.0};
        doublereal y[1] = {-1.0};
        doublereal work[8] = {0.0};

        dggglm_(&n, &m, &p, a, &lda, b, &ldb, rhs, x, y, work, &lwork, &info);

        ASSERT_EQ_INT(info, 1, "dggglm_ reports singular T22 as info=1");
    }

    TEST_CASE("Singular R11 reports second failure path");
    {
        integer n = 1;
        integer m = 1;
        integer p = 0;
        integer lda = 1;
        integer ldb = 1;
        integer lwork = 8;
        integer info = -1;
        doublereal a[1] = {0.0};
        doublereal b[1] = {0.0};
        doublereal rhs[1] = {5.0};
        doublereal x[1] = {-1.0};
        doublereal y[1] = {-1.0};
        doublereal work[8] = {0.0};

        dggglm_(&n, &m, &p, a, &lda, b, &ldb, rhs, x, y, work, &lwork, &info);

        ASSERT_EQ_INT(info, 2, "dggglm_ reports singular R11 as info=2");
    }

    TEST_CASE("1x1 solvable system returns minimum norm solution");
    {
        integer n = 1;
        integer m = 1;
        integer p = 1;
        integer lda = 1;
        integer ldb = 1;
        integer lwork = 8;
        integer info = -1;
        doublereal a[1] = {2.0};
        doublereal b[1] = {1.0};
        doublereal rhs[1] = {5.0};
        doublereal x[1] = {-1.0};
        doublereal y[1] = {-1.0};
        doublereal work[8] = {0.0};

        dggglm_(&n, &m, &p, a, &lda, b, &ldb, rhs, x, y, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "dggglm_ solves the 1x1 GLM case");
        ASSERT_EQ_DBL(x[0], 2.5, 1.0E-12, "dggglm_ returns the expected x");
        ASSERT_EQ_DBL(y[0], 0.0, 1.0E-12, "dggglm_ returns the minimum norm y");
    }
}

int main(void) {
    srand(42);
    test_dggglm_basic();
    print_test_summary("dggglm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
