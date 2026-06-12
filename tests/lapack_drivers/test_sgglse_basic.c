/* Deterministic tests for sgglse_. */
#include "../test_common.h"

typedef int integer;
typedef float real;

extern void sgglse_(integer *m, integer *n, integer *p, real *a, integer *lda, real *b, integer *ldb, real *c__,
                    real *d__, real *x, real *work, integer *lwork, integer *info);

static void test_sgglse_basic(void) {
    TEST_SUITE("sgglse_ basic");

    TEST_CASE("Workspace query");
    {
        integer m = 1;
        integer n = 1;
        integer p = 1;
        integer lda = 1;
        integer ldb = 1;
        integer lwork = -1;
        integer info = -1;
        real a[1] = {1.0F};
        real b[1] = {2.0F};
        real c__[1] = {5.0F};
        real d__[1] = {6.0F};
        real x[1] = {0.0F};
        real work[1] = {0.0F};

        sgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "sgglse_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 3.0F, "sgglse_ reports nontrivial workspace");
    }

    TEST_CASE("Too-small workspace is rejected");
    {
        integer m = 1;
        integer n = 1;
        integer p = 1;
        integer lda = 1;
        integer ldb = 1;
        integer lwork = 2;
        integer info = -1;
        real a[1] = {1.0F};
        real b[1] = {2.0F};
        real c__[1] = {5.0F};
        real d__[1] = {6.0F};
        real x[1] = {0.0F};
        real work[2] = {0.0F, 0.0F};

        sgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, -12, "sgglse_ rejects insufficient workspace");
    }

    TEST_CASE("Invalid p smaller than n minus m is rejected");
    {
        integer m = 1;
        integer n = 2;
        integer p = 0;
        integer lda = 1;
        integer ldb = 1;
        integer lwork = 8;
        integer info = -1;
        real a[2] = {1.0F, 2.0F};
        real b[1] = {0.0F};
        real c__[1] = {5.0F};
        real d__[1] = {0.0F};
        real x[2] = {0.0F, 0.0F};
        real work[8] = {0.0F};

        sgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, -3, "sgglse_ rejects p < n - m");
    }

    TEST_CASE("N equals zero quick return preserves c");
    {
        integer m = 2;
        integer n = 0;
        integer p = 0;
        integer lda = 2;
        integer ldb = 1;
        integer lwork = 1;
        integer info = -1;
        real a[2] = {7.0F, 8.0F};
        real b[1] = {9.0F};
        real c__[2] = {3.0F, 4.0F};
        real d__[1] = {5.0F};
        real x[1] = {6.0F};
        real work[1] = {0.0F};

        sgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "sgglse_ quick return succeeds when n is zero");
        ASSERT_EQ_FLT(c__[0], 3.0F, 1.0e-6F, "sgglse_ preserves first c entry on quick return");
        ASSERT_EQ_FLT(c__[1], 4.0F, 1.0e-6F, "sgglse_ preserves second c entry on quick return");
    }

    TEST_CASE("Singular R factor reports first failure path");
    {
        integer m = 0;
        integer n = 1;
        integer p = 1;
        integer lda = 1;
        integer ldb = 1;
        integer lwork = 4;
        integer info = -1;
        real a[1] = {0.0F};
        real b[1] = {0.0F};
        real c__[1] = {0.0F};
        real d__[1] = {5.0F};
        real x[1] = {-1.0F};
        real work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        sgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, 1, "sgglse_ reports singular R as info=1");
    }

    TEST_CASE("Singular T factor reports second failure path");
    {
        integer m = 1;
        integer n = 1;
        integer p = 0;
        integer lda = 1;
        integer ldb = 1;
        integer lwork = 4;
        integer info = -1;
        real a[1] = {0.0F};
        real b[1] = {0.0F};
        real c__[1] = {5.0F};
        real d__[1] = {0.0F};
        real x[1] = {-1.0F};
        real work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        sgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, 2, "sgglse_ reports singular T as info=2");
    }

    TEST_CASE("1x1 unconstrained system returns least squares solution");
    {
        integer m = 1;
        integer n = 1;
        integer p = 0;
        integer lda = 1;
        integer ldb = 1;
        integer lwork = 4;
        integer info = -1;
        real a[1] = {2.0F};
        real b[1] = {0.0F};
        real c__[1] = {5.0F};
        real d__[1] = {0.0F};
        real x[1] = {-1.0F};
        real work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        sgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "sgglse_ solves the unconstrained 1x1 case");
        ASSERT_EQ_FLT(x[0], 2.5F, 1.0e-5F, "sgglse_ returns the expected least squares solution");
    }

    TEST_CASE("1x1 constrained system respects Bx equals d");
    {
        integer m = 1;
        integer n = 1;
        integer p = 1;
        integer lda = 1;
        integer ldb = 1;
        integer lwork = 4;
        integer info = -1;
        real a[1] = {1.0F};
        real b[1] = {2.0F};
        real c__[1] = {5.0F};
        real d__[1] = {6.0F};
        real x[1] = {-1.0F};
        real work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        sgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "sgglse_ solves the constrained 1x1 case");
        ASSERT_EQ_FLT(x[0], 3.0F, 1.0e-5F, "sgglse_ returns the constrained solution");
    }
}

int main(void) {
    srand(42);
    test_sgglse_basic();
    print_test_summary("sgglse_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
