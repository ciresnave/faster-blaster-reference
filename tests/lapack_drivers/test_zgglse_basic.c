/* Deterministic tests for zgglse_. */
#include "../test_common.h"
#include <stdlib.h>

typedef int integer;
typedef double doublereal;

typedef struct {
    doublereal r;
    doublereal i;
} dcomplex_t;

extern void zgglse_(integer *m, integer *n, integer *p, dcomplex_t *a, integer *lda, dcomplex_t *b, integer *ldb,
                    dcomplex_t *c__, dcomplex_t *d__, dcomplex_t *x, dcomplex_t *work, integer *lwork, integer *info);

static void test_zgglse_basic(void) {
    TEST_SUITE("zgglse_ basic");

    TEST_CASE("Workspace query");
    {
        integer m = 1;
        integer n = 1;
        integer p = 1;
        integer lda = 1;
        integer ldb = 1;
        integer lwork = -1;
        integer info = -1;
        dcomplex_t a[1] = {{1.0, 0.0}};
        dcomplex_t b[1] = {{2.0, 0.0}};
        dcomplex_t c__[1] = {{5.0, 0.0}};
        dcomplex_t d__[1] = {{6.0, 0.0}};
        dcomplex_t x[1] = {{0.0, 0.0}};
        dcomplex_t work[1] = {{0.0, 0.0}};

        zgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "zgglse_ workspace query succeeds");
        ASSERT_TRUE(work[0].r >= 3.0, "zgglse_ reports nontrivial workspace");
        ASSERT_EQ_DBL(work[0].i, 0.0, 1.0e-12, "zgglse_ workspace query keeps imaginary part zero");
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
        dcomplex_t a[1] = {{1.0, 0.0}};
        dcomplex_t b[1] = {{2.0, 0.0}};
        dcomplex_t c__[1] = {{5.0, 0.0}};
        dcomplex_t d__[1] = {{6.0, 0.0}};
        dcomplex_t x[1] = {{0.0, 0.0}};
        dcomplex_t work[2] = {{0.0, 0.0}, {0.0, 0.0}};

        zgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, -12, "zgglse_ rejects insufficient workspace");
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
        dcomplex_t a[2] = {{1.0, 0.0}, {2.0, 0.0}};
        dcomplex_t b[1] = {{0.0, 0.0}};
        dcomplex_t c__[1] = {{5.0, 0.0}};
        dcomplex_t d__[1] = {{0.0, 0.0}};
        dcomplex_t x[2] = {{0.0, 0.0}, {0.0, 0.0}};
        dcomplex_t work[8] = {
            {0.0, 0.0}, {0.0, 0.0}, {0.0, 0.0}, {0.0, 0.0}, {0.0, 0.0}, {0.0, 0.0}, {0.0, 0.0}, {0.0, 0.0},
        };

        zgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, -3, "zgglse_ rejects p < n - m");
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
        dcomplex_t a[2] = {{7.0, 1.0}, {8.0, 2.0}};
        dcomplex_t b[1] = {{9.0, 3.0}};
        dcomplex_t c__[2] = {{3.0, 1.0}, {4.0, 2.0}};
        dcomplex_t d__[1] = {{5.0, 4.0}};
        dcomplex_t x[1] = {{6.0, 5.0}};
        dcomplex_t work[1] = {{0.0, 0.0}};

        zgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "zgglse_ quick return succeeds when n is zero");
        ASSERT_EQ_DBL(c__[0].r, 3.0, 1.0e-12, "zgglse_ preserves first c real part on quick return");
        ASSERT_EQ_DBL(c__[0].i, 1.0, 1.0e-12, "zgglse_ preserves first c imaginary part on quick return");
        ASSERT_EQ_DBL(c__[1].r, 4.0, 1.0e-12, "zgglse_ preserves second c real part on quick return");
        ASSERT_EQ_DBL(c__[1].i, 2.0, 1.0e-12, "zgglse_ preserves second c imaginary part on quick return");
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
        dcomplex_t a[1] = {{0.0, 0.0}};
        dcomplex_t b[1] = {{0.0, 0.0}};
        dcomplex_t c__[1] = {{0.0, 0.0}};
        dcomplex_t d__[1] = {{5.0, 0.0}};
        dcomplex_t x[1] = {{-1.0, 0.0}};
        dcomplex_t work[4] = {{0.0, 0.0}, {0.0, 0.0}, {0.0, 0.0}, {0.0, 0.0}};

        zgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, 1, "zgglse_ reports singular R as info=1");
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
        dcomplex_t a[1] = {{0.0, 0.0}};
        dcomplex_t b[1] = {{0.0, 0.0}};
        dcomplex_t c__[1] = {{5.0, 0.0}};
        dcomplex_t d__[1] = {{0.0, 0.0}};
        dcomplex_t x[1] = {{-1.0, 0.0}};
        dcomplex_t work[4] = {{0.0, 0.0}, {0.0, 0.0}, {0.0, 0.0}, {0.0, 0.0}};

        zgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, 2, "zgglse_ reports singular T as info=2");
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
        dcomplex_t a[1] = {{2.0, 0.0}};
        dcomplex_t b[1] = {{0.0, 0.0}};
        dcomplex_t c__[1] = {{5.0, 0.0}};
        dcomplex_t d__[1] = {{0.0, 0.0}};
        dcomplex_t x[1] = {{-1.0, 0.0}};
        dcomplex_t work[4] = {{0.0, 0.0}, {0.0, 0.0}, {0.0, 0.0}, {0.0, 0.0}};

        zgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "zgglse_ solves the unconstrained 1x1 case");
        ASSERT_EQ_DBL(x[0].r, 2.5, 1.0e-12, "zgglse_ returns the expected least squares solution real part");
        ASSERT_EQ_DBL(x[0].i, 0.0, 1.0e-12, "zgglse_ returns the expected least squares solution imaginary part");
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
        dcomplex_t a[1] = {{1.0, 0.0}};
        dcomplex_t b[1] = {{2.0, 0.0}};
        dcomplex_t c__[1] = {{5.0, 0.0}};
        dcomplex_t d__[1] = {{6.0, 0.0}};
        dcomplex_t x[1] = {{-1.0, 0.0}};
        dcomplex_t work[4] = {{0.0, 0.0}, {0.0, 0.0}, {0.0, 0.0}, {0.0, 0.0}};

        zgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "zgglse_ solves the constrained 1x1 case");
        ASSERT_EQ_DBL(x[0].r, 3.0, 1.0e-12, "zgglse_ returns the constrained solution real part");
        ASSERT_EQ_DBL(x[0].i, 0.0, 1.0e-12, "zgglse_ returns the constrained solution imaginary part");
    }
}

int main(void) {
    srand(42);
    test_zgglse_basic();
    print_test_summary("zgglse_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
