#include "../test_common.h"
#include <stdlib.h>

typedef int integer;
typedef float real;

typedef struct {
    real r;
    real i;
} fcomplex_t;

extern void cggglm_(integer *n, integer *m, integer *p, fcomplex_t *a, integer *lda, fcomplex_t *b, integer *ldb,
                    fcomplex_t *d__, fcomplex_t *x, fcomplex_t *y, fcomplex_t *work, integer *lwork, integer *info);

static void test_cggglm_basic(void) {
    TEST_SUITE("cggglm_ basic");

    TEST_CASE("Workspace query");
    {
        integer n = 1;
        integer m = 1;
        integer p = 1;
        integer lda = 1;
        integer ldb = 1;
        integer lwork = -1;
        integer info = -1;
        fcomplex_t a[1] = {{2.0F, 0.0F}};
        fcomplex_t b[1] = {{1.0F, 0.0F}};
        fcomplex_t rhs[1] = {{5.0F, 0.0F}};
        fcomplex_t x[1] = {{0.0F, 0.0F}};
        fcomplex_t y[1] = {{0.0F, 0.0F}};
        fcomplex_t work[1] = {{0.0F, 0.0F}};

        cggglm_(&n, &m, &p, a, &lda, b, &ldb, rhs, x, y, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "cggglm_ workspace query succeeds");
        ASSERT_TRUE(work[0].r >= 3.0F, "cggglm_ reports nontrivial workspace");
        ASSERT_EQ_FLT(work[0].i, 0.0F, 1.0E-6F, "cggglm_ workspace query keeps imaginary part zero");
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
        fcomplex_t a[1] = {{2.0F, 0.0F}};
        fcomplex_t b[1] = {{1.0F, 0.0F}};
        fcomplex_t rhs[1] = {{5.0F, 0.0F}};
        fcomplex_t x[1] = {{0.0F, 0.0F}};
        fcomplex_t y[1] = {{0.0F, 0.0F}};
        fcomplex_t work[2] = {{0.0F, 0.0F}, {0.0F, 0.0F}};

        cggglm_(&n, &m, &p, a, &lda, b, &ldb, rhs, x, y, work, &lwork, &info);

        ASSERT_EQ_INT(info, -12, "cggglm_ rejects insufficient workspace");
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
        fcomplex_t a[1] = {{0.0F, 0.0F}};
        fcomplex_t b[1] = {{0.0F, 0.0F}};
        fcomplex_t rhs[1] = {{0.0F, 0.0F}};
        fcomplex_t x[1] = {{7.0F, 1.0F}};
        fcomplex_t y[2] = {{8.0F, 1.0F}, {9.0F, 2.0F}};
        fcomplex_t work[1] = {{0.0F, 0.0F}};

        cggglm_(&n, &m, &p, a, &lda, b, &ldb, rhs, x, y, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "cggglm_ quick return succeeds when n and m are zero");
        ASSERT_EQ_FLT(y[0].r, 0.0F, 1.0E-6F, "cggglm_ clears first y real part on quick return");
        ASSERT_EQ_FLT(y[0].i, 0.0F, 1.0E-6F, "cggglm_ clears first y imaginary part on quick return");
        ASSERT_EQ_FLT(y[1].r, 0.0F, 1.0E-6F, "cggglm_ clears second y real part on quick return");
        ASSERT_EQ_FLT(y[1].i, 0.0F, 1.0E-6F, "cggglm_ clears second y imaginary part on quick return");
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
        fcomplex_t a[1] = {{0.0F, 0.0F}};
        fcomplex_t b[1] = {{0.0F, 0.0F}};
        fcomplex_t rhs[1] = {{5.0F, 0.0F}};
        fcomplex_t x[1] = {{-1.0F, 0.0F}};
        fcomplex_t y[1] = {{-1.0F, 0.0F}};
        fcomplex_t work[8] = {{0.0F, 0.0F}};

        cggglm_(&n, &m, &p, a, &lda, b, &ldb, rhs, x, y, work, &lwork, &info);

        ASSERT_EQ_INT(info, 1, "cggglm_ reports singular T22 as info=1");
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
        fcomplex_t a[1] = {{0.0F, 0.0F}};
        fcomplex_t b[1] = {{0.0F, 0.0F}};
        fcomplex_t rhs[1] = {{5.0F, 0.0F}};
        fcomplex_t x[1] = {{-1.0F, 0.0F}};
        fcomplex_t y[1] = {{-1.0F, 0.0F}};
        fcomplex_t work[8] = {{0.0F, 0.0F}};

        cggglm_(&n, &m, &p, a, &lda, b, &ldb, rhs, x, y, work, &lwork, &info);

        ASSERT_EQ_INT(info, 2, "cggglm_ reports singular R11 as info=2");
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
        fcomplex_t a[1] = {{2.0F, 0.0F}};
        fcomplex_t b[1] = {{1.0F, 0.0F}};
        fcomplex_t rhs[1] = {{5.0F, 0.0F}};
        fcomplex_t x[1] = {{-1.0F, 0.0F}};
        fcomplex_t y[1] = {{-1.0F, 0.0F}};
        fcomplex_t work[8] = {{0.0F, 0.0F}};

        cggglm_(&n, &m, &p, a, &lda, b, &ldb, rhs, x, y, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "cggglm_ solves the 1x1 GLM case");
        ASSERT_EQ_FLT(x[0].r, 2.5F, 1.0E-5F, "cggglm_ returns the expected x real part");
        ASSERT_EQ_FLT(x[0].i, 0.0F, 1.0E-5F, "cggglm_ returns the expected x imaginary part");
        ASSERT_EQ_FLT(y[0].r, 0.0F, 1.0E-5F, "cggglm_ returns the minimum norm y real part");
        ASSERT_EQ_FLT(y[0].i, 0.0F, 1.0E-5F, "cggglm_ returns the minimum norm y imaginary part");
    }
}

int main(void) {
    srand(42);
    test_cggglm_basic();
    print_test_summary("cggglm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
