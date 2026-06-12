/* Deterministic tests for dgglse_. */
#include "../test_common.h"

typedef int integer;
typedef double doublereal;

extern void dgglse_(integer *m, integer *n, integer *p, doublereal *a, integer *lda, doublereal *b, integer *ldb,
                    doublereal *c__, doublereal *d__, doublereal *x, doublereal *work, integer *lwork, integer *info);

static void test_dgglse_basic(void) {
    TEST_SUITE("dgglse_ basic");

    TEST_CASE("Workspace query");
    {
        integer m = 1;
        integer n = 1;
        integer p = 1;
        integer lda = 1;
        integer ldb = 1;
        integer lwork = -1;
        integer info = -1;
        doublereal a[1] = {1.0};
        doublereal b[1] = {2.0};
        doublereal c__[1] = {5.0};
        doublereal d__[1] = {6.0};
        doublereal x[1] = {0.0};
        doublereal work[1] = {0.0};

        dgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "dgglse_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 3.0, "dgglse_ reports nontrivial workspace");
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
        doublereal a[1] = {1.0};
        doublereal b[1] = {2.0};
        doublereal c__[1] = {5.0};
        doublereal d__[1] = {6.0};
        doublereal x[1] = {0.0};
        doublereal work[2] = {0.0, 0.0};

        dgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, -12, "dgglse_ rejects insufficient workspace");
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
        doublereal a[2] = {1.0, 2.0};
        doublereal b[1] = {0.0};
        doublereal c__[1] = {5.0};
        doublereal d__[1] = {0.0};
        doublereal x[2] = {0.0, 0.0};
        doublereal work[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

        dgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, -3, "dgglse_ rejects p < n - m");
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
        doublereal a[2] = {7.0, 8.0};
        doublereal b[1] = {9.0};
        doublereal c__[2] = {3.0, 4.0};
        doublereal d__[1] = {5.0};
        doublereal x[1] = {6.0};
        doublereal work[1] = {0.0};

        dgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "dgglse_ quick return succeeds when n is zero");
        ASSERT_EQ_DBL(c__[0], 3.0, 1.0e-12, "dgglse_ preserves first c entry on quick return");
        ASSERT_EQ_DBL(c__[1], 4.0, 1.0e-12, "dgglse_ preserves second c entry on quick return");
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
        doublereal a[1] = {0.0};
        doublereal b[1] = {0.0};
        doublereal c__[1] = {0.0};
        doublereal d__[1] = {5.0};
        doublereal x[1] = {-1.0};
        doublereal work[4] = {0.0, 0.0, 0.0, 0.0};

        dgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, 1, "dgglse_ reports singular R as info=1");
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
        doublereal a[1] = {0.0};
        doublereal b[1] = {0.0};
        doublereal c__[1] = {5.0};
        doublereal d__[1] = {0.0};
        doublereal x[1] = {-1.0};
        doublereal work[4] = {0.0, 0.0, 0.0, 0.0};

        dgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, 2, "dgglse_ reports singular T as info=2");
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
        doublereal a[1] = {2.0};
        doublereal b[1] = {0.0};
        doublereal c__[1] = {5.0};
        doublereal d__[1] = {0.0};
        doublereal x[1] = {-1.0};
        doublereal work[4] = {0.0, 0.0, 0.0, 0.0};

        dgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "dgglse_ solves the unconstrained 1x1 case");
        ASSERT_EQ_DBL(x[0], 2.5, 1.0e-12, "dgglse_ returns the expected least squares solution");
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
        doublereal a[1] = {1.0};
        doublereal b[1] = {2.0};
        doublereal c__[1] = {5.0};
        doublereal d__[1] = {6.0};
        doublereal x[1] = {-1.0};
        doublereal work[4] = {0.0, 0.0, 0.0, 0.0};

        dgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "dgglse_ solves the constrained 1x1 case");
        ASSERT_EQ_DBL(x[0], 3.0, 1.0e-12, "dgglse_ returns the constrained solution");
    }
}

int main(void) {
    srand(42);
    test_dgglse_basic();
    print_test_summary("dgglse_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
