#include "../test_common.h"
#include <stdlib.h>

typedef int integer;
typedef float real;

extern void sggglm_(integer *n, integer *m, integer *p, real *a, integer *lda, real *b, integer *ldb, real *d__,
                    real *x, real *y, real *work, integer *lwork, integer *info);

static void test_sggglm_basic(void) {
    TEST_SUITE("sggglm_ basic");

    TEST_CASE("Workspace query");
    {
        integer n = 1;
        integer m = 1;
        integer p = 1;
        integer lda = 1;
        integer ldb = 1;
        integer lwork = -1;
        integer info = -1;
        real a[1] = {2.0F};
        real b[1] = {1.0F};
        real rhs[1] = {5.0F};
        real x[1] = {0.0F};
        real y[1] = {0.0F};
        real work[1] = {0.0F};

        sggglm_(&n, &m, &p, a, &lda, b, &ldb, rhs, x, y, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "sggglm_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 3.0F, "sggglm_ reports nontrivial workspace");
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
        real a[1] = {2.0F};
        real b[1] = {1.0F};
        real rhs[1] = {5.0F};
        real x[1] = {0.0F};
        real y[1] = {0.0F};
        real work[2] = {0.0F, 0.0F};

        sggglm_(&n, &m, &p, a, &lda, b, &ldb, rhs, x, y, work, &lwork, &info);

        ASSERT_EQ_INT(info, -12, "sggglm_ rejects insufficient workspace");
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
        real a[1] = {0.0F};
        real b[1] = {0.0F};
        real rhs[1] = {0.0F};
        real x[1] = {7.0F};
        real y[2] = {8.0F, 9.0F};
        real work[1] = {0.0F};

        sggglm_(&n, &m, &p, a, &lda, b, &ldb, rhs, x, y, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "sggglm_ quick return succeeds when n and m are zero");
        ASSERT_EQ_FLT(y[0], 0.0F, 1.0E-6F, "sggglm_ clears first y entry on quick return");
        ASSERT_EQ_FLT(y[1], 0.0F, 1.0E-6F, "sggglm_ clears second y entry on quick return");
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
        real a[1] = {0.0F};
        real b[1] = {0.0F};
        real rhs[1] = {5.0F};
        real x[1] = {-1.0F};
        real y[1] = {-1.0F};
        real work[8] = {0.0F};

        sggglm_(&n, &m, &p, a, &lda, b, &ldb, rhs, x, y, work, &lwork, &info);

        ASSERT_EQ_INT(info, 1, "sggglm_ reports singular T22 as info=1");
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
        real a[1] = {0.0F};
        real b[1] = {0.0F};
        real rhs[1] = {5.0F};
        real x[1] = {-1.0F};
        real y[1] = {-1.0F};
        real work[8] = {0.0F};

        sggglm_(&n, &m, &p, a, &lda, b, &ldb, rhs, x, y, work, &lwork, &info);

        ASSERT_EQ_INT(info, 2, "sggglm_ reports singular R11 as info=2");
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
        real a[1] = {2.0F};
        real b[1] = {1.0F};
        real rhs[1] = {5.0F};
        real x[1] = {-1.0F};
        real y[1] = {-1.0F};
        real work[8] = {0.0F};

        sggglm_(&n, &m, &p, a, &lda, b, &ldb, rhs, x, y, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "sggglm_ solves the 1x1 GLM case");
        ASSERT_EQ_FLT(x[0], 2.5F, 1.0E-5F, "sggglm_ returns the expected x");
        ASSERT_EQ_FLT(y[0], 0.0F, 1.0E-5F, "sggglm_ returns the minimum norm y");
    }
}

int main(void) {
    srand(42);
    test_sggglm_basic();
    print_test_summary("sggglm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
