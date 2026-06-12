/* Deterministic tests for cgglse_. */
#include "../test_common.h"
#include <stdlib.h>

typedef int integer;
typedef float real;

typedef struct {
    real r;
    real i;
} fcomplex_t;

extern void cgglse_(integer *m, integer *n, integer *p, fcomplex_t *a, integer *lda, fcomplex_t *b, integer *ldb,
                    fcomplex_t *c__, fcomplex_t *d__, fcomplex_t *x, fcomplex_t *work, integer *lwork, integer *info);

static void test_cgglse_basic(void) {
    TEST_SUITE("cgglse_ basic");

    TEST_CASE("Workspace query");
    {
        integer m = 1;
        integer n = 1;
        integer p = 1;
        integer lda = 1;
        integer ldb = 1;
        integer lwork = -1;
        integer info = -1;
        fcomplex_t a[1] = {{1.0F, 0.0F}};
        fcomplex_t b[1] = {{2.0F, 0.0F}};
        fcomplex_t c__[1] = {{5.0F, 0.0F}};
        fcomplex_t d__[1] = {{6.0F, 0.0F}};
        fcomplex_t x[1] = {{0.0F, 0.0F}};
        fcomplex_t work[1] = {{0.0F, 0.0F}};

        cgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "cgglse_ workspace query succeeds");
        ASSERT_TRUE(work[0].r >= 3.0F, "cgglse_ reports nontrivial workspace");
        ASSERT_EQ_FLT(work[0].i, 0.0F, 1.0e-6F, "cgglse_ workspace query keeps imaginary part zero");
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
        fcomplex_t a[1] = {{1.0F, 0.0F}};
        fcomplex_t b[1] = {{2.0F, 0.0F}};
        fcomplex_t c__[1] = {{5.0F, 0.0F}};
        fcomplex_t d__[1] = {{6.0F, 0.0F}};
        fcomplex_t x[1] = {{0.0F, 0.0F}};
        fcomplex_t work[2] = {{0.0F, 0.0F}, {0.0F, 0.0F}};

        cgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, -12, "cgglse_ rejects insufficient workspace");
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
        fcomplex_t a[2] = {{1.0F, 0.0F}, {2.0F, 0.0F}};
        fcomplex_t b[1] = {{0.0F, 0.0F}};
        fcomplex_t c__[1] = {{5.0F, 0.0F}};
        fcomplex_t d__[1] = {{0.0F, 0.0F}};
        fcomplex_t x[2] = {{0.0F, 0.0F}, {0.0F, 0.0F}};
        fcomplex_t work[8] = {
            {0.0F, 0.0F}, {0.0F, 0.0F}, {0.0F, 0.0F}, {0.0F, 0.0F},
            {0.0F, 0.0F}, {0.0F, 0.0F}, {0.0F, 0.0F}, {0.0F, 0.0F},
        };

        cgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, -3, "cgglse_ rejects p < n - m");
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
        fcomplex_t a[2] = {{7.0F, 1.0F}, {8.0F, 2.0F}};
        fcomplex_t b[1] = {{9.0F, 3.0F}};
        fcomplex_t c__[2] = {{3.0F, 1.0F}, {4.0F, 2.0F}};
        fcomplex_t d__[1] = {{5.0F, 4.0F}};
        fcomplex_t x[1] = {{6.0F, 5.0F}};
        fcomplex_t work[1] = {{0.0F, 0.0F}};

        cgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "cgglse_ quick return succeeds when n is zero");
        ASSERT_EQ_FLT(c__[0].r, 3.0F, 1.0e-6F, "cgglse_ preserves first c real part on quick return");
        ASSERT_EQ_FLT(c__[0].i, 1.0F, 1.0e-6F, "cgglse_ preserves first c imaginary part on quick return");
        ASSERT_EQ_FLT(c__[1].r, 4.0F, 1.0e-6F, "cgglse_ preserves second c real part on quick return");
        ASSERT_EQ_FLT(c__[1].i, 2.0F, 1.0e-6F, "cgglse_ preserves second c imaginary part on quick return");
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
        fcomplex_t a[1] = {{0.0F, 0.0F}};
        fcomplex_t b[1] = {{0.0F, 0.0F}};
        fcomplex_t c__[1] = {{0.0F, 0.0F}};
        fcomplex_t d__[1] = {{5.0F, 0.0F}};
        fcomplex_t x[1] = {{-1.0F, 0.0F}};
        fcomplex_t work[4] = {{0.0F, 0.0F}, {0.0F, 0.0F}, {0.0F, 0.0F}, {0.0F, 0.0F}};

        cgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, 1, "cgglse_ reports singular R as info=1");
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
        fcomplex_t a[1] = {{0.0F, 0.0F}};
        fcomplex_t b[1] = {{0.0F, 0.0F}};
        fcomplex_t c__[1] = {{5.0F, 0.0F}};
        fcomplex_t d__[1] = {{0.0F, 0.0F}};
        fcomplex_t x[1] = {{-1.0F, 0.0F}};
        fcomplex_t work[4] = {{0.0F, 0.0F}, {0.0F, 0.0F}, {0.0F, 0.0F}, {0.0F, 0.0F}};

        cgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, 2, "cgglse_ reports singular T as info=2");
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
        fcomplex_t a[1] = {{2.0F, 0.0F}};
        fcomplex_t b[1] = {{0.0F, 0.0F}};
        fcomplex_t c__[1] = {{5.0F, 0.0F}};
        fcomplex_t d__[1] = {{0.0F, 0.0F}};
        fcomplex_t x[1] = {{-1.0F, 0.0F}};
        fcomplex_t work[4] = {{0.0F, 0.0F}, {0.0F, 0.0F}, {0.0F, 0.0F}, {0.0F, 0.0F}};

        cgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "cgglse_ solves the unconstrained 1x1 case");
        ASSERT_EQ_FLT(x[0].r, 2.5F, 1.0e-5F, "cgglse_ returns the expected least squares solution real part");
        ASSERT_EQ_FLT(x[0].i, 0.0F, 1.0e-5F, "cgglse_ returns the expected least squares solution imaginary part");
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
        fcomplex_t a[1] = {{1.0F, 0.0F}};
        fcomplex_t b[1] = {{2.0F, 0.0F}};
        fcomplex_t c__[1] = {{5.0F, 0.0F}};
        fcomplex_t d__[1] = {{6.0F, 0.0F}};
        fcomplex_t x[1] = {{-1.0F, 0.0F}};
        fcomplex_t work[4] = {{0.0F, 0.0F}, {0.0F, 0.0F}, {0.0F, 0.0F}, {0.0F, 0.0F}};

        cgglse_(&m, &n, &p, a, &lda, b, &ldb, c__, d__, x, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "cgglse_ solves the constrained 1x1 case");
        ASSERT_EQ_FLT(x[0].r, 3.0F, 1.0e-5F, "cgglse_ returns the constrained solution real part");
        ASSERT_EQ_FLT(x[0].i, 0.0F, 1.0e-5F, "cgglse_ returns the constrained solution imaginary part");
    }
}

int main(void) {
    srand(42);
    test_cgglse_basic();
    print_test_summary("cgglse_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
