#include "../test_common.h"
#include <stdlib.h>

typedef int integer;
typedef double doublereal;

typedef struct {
    doublereal r;
    doublereal i;
} dcomplex_t;

extern void zggglm_(integer *n, integer *m, integer *p, dcomplex_t *a, integer *lda, dcomplex_t *b, integer *ldb,
                    dcomplex_t *d__, dcomplex_t *x, dcomplex_t *y, dcomplex_t *work, integer *lwork, integer *info);

static void test_zggglm_basic(void) {
    TEST_SUITE("zggglm_ basic");

    TEST_CASE("Workspace query");
    {
        integer n = 1;
        integer m = 1;
        integer p = 1;
        integer lda = 1;
        integer ldb = 1;
        integer lwork = -1;
        integer info = -1;
        dcomplex_t a[1] = {{2.0, 0.0}};
        dcomplex_t b[1] = {{1.0, 0.0}};
        dcomplex_t rhs[1] = {{5.0, 0.0}};
        dcomplex_t x[1] = {{0.0, 0.0}};
        dcomplex_t y[1] = {{0.0, 0.0}};
        dcomplex_t work[1] = {{0.0, 0.0}};

        zggglm_(&n, &m, &p, a, &lda, b, &ldb, rhs, x, y, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "zggglm_ workspace query succeeds");
        ASSERT_TRUE(work[0].r >= 3.0, "zggglm_ reports nontrivial workspace");
        ASSERT_EQ_DBL(work[0].i, 0.0, 1.0E-12, "zggglm_ workspace query keeps imaginary part zero");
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
        dcomplex_t a[1] = {{2.0, 0.0}};
        dcomplex_t b[1] = {{1.0, 0.0}};
        dcomplex_t rhs[1] = {{5.0, 0.0}};
        dcomplex_t x[1] = {{0.0, 0.0}};
        dcomplex_t y[1] = {{0.0, 0.0}};
        dcomplex_t work[2] = {{0.0, 0.0}, {0.0, 0.0}};

        zggglm_(&n, &m, &p, a, &lda, b, &ldb, rhs, x, y, work, &lwork, &info);

        ASSERT_EQ_INT(info, -12, "zggglm_ rejects insufficient workspace");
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
        dcomplex_t a[1] = {{0.0, 0.0}};
        dcomplex_t b[1] = {{0.0, 0.0}};
        dcomplex_t rhs[1] = {{0.0, 0.0}};
        dcomplex_t x[1] = {{7.0, 1.0}};
        dcomplex_t y[2] = {{8.0, 1.0}, {9.0, 2.0}};
        dcomplex_t work[1] = {{0.0, 0.0}};

        zggglm_(&n, &m, &p, a, &lda, b, &ldb, rhs, x, y, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "zggglm_ quick return succeeds when n and m are zero");
        ASSERT_EQ_DBL(y[0].r, 0.0, 1.0E-12, "zggglm_ clears first y real part on quick return");
        ASSERT_EQ_DBL(y[0].i, 0.0, 1.0E-12, "zggglm_ clears first y imaginary part on quick return");
        ASSERT_EQ_DBL(y[1].r, 0.0, 1.0E-12, "zggglm_ clears second y real part on quick return");
        ASSERT_EQ_DBL(y[1].i, 0.0, 1.0E-12, "zggglm_ clears second y imaginary part on quick return");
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
        dcomplex_t a[1] = {{0.0, 0.0}};
        dcomplex_t b[1] = {{0.0, 0.0}};
        dcomplex_t rhs[1] = {{5.0, 0.0}};
        dcomplex_t x[1] = {{-1.0, 0.0}};
        dcomplex_t y[1] = {{-1.0, 0.0}};
        dcomplex_t work[8] = {{0.0, 0.0}};

        zggglm_(&n, &m, &p, a, &lda, b, &ldb, rhs, x, y, work, &lwork, &info);

        ASSERT_EQ_INT(info, 1, "zggglm_ reports singular T22 as info=1");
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
        dcomplex_t a[1] = {{0.0, 0.0}};
        dcomplex_t b[1] = {{0.0, 0.0}};
        dcomplex_t rhs[1] = {{5.0, 0.0}};
        dcomplex_t x[1] = {{-1.0, 0.0}};
        dcomplex_t y[1] = {{-1.0, 0.0}};
        dcomplex_t work[8] = {{0.0, 0.0}};

        zggglm_(&n, &m, &p, a, &lda, b, &ldb, rhs, x, y, work, &lwork, &info);

        ASSERT_EQ_INT(info, 2, "zggglm_ reports singular R11 as info=2");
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
        dcomplex_t a[1] = {{2.0, 0.0}};
        dcomplex_t b[1] = {{1.0, 0.0}};
        dcomplex_t rhs[1] = {{5.0, 0.0}};
        dcomplex_t x[1] = {{-1.0, 0.0}};
        dcomplex_t y[1] = {{-1.0, 0.0}};
        dcomplex_t work[8] = {{0.0, 0.0}};

        zggglm_(&n, &m, &p, a, &lda, b, &ldb, rhs, x, y, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "zggglm_ solves the 1x1 GLM case");
        ASSERT_EQ_DBL(x[0].r, 2.5, 1.0E-12, "zggglm_ returns the expected x real part");
        ASSERT_EQ_DBL(x[0].i, 0.0, 1.0E-12, "zggglm_ returns the expected x imaginary part");
        ASSERT_EQ_DBL(y[0].r, 0.0, 1.0E-12, "zggglm_ returns the minimum norm y real part");
        ASSERT_EQ_DBL(y[0].i, 0.0, 1.0E-12, "zggglm_ returns the minimum norm y imaginary part");
    }
}

int main(void) {
    srand(42);
    test_zggglm_basic();
    print_test_summary("zggglm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
