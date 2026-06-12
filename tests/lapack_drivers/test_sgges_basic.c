#include "../test_common.h"
#include <stdlib.h>

typedef int integer;
typedef int logical;
typedef float real;

typedef logical (*sgges_sel_t)(real *, real *, real *);

extern void sgges_(char *jobvsl, char *jobvsr, char *sort, sgges_sel_t selctg, integer *n, real *a, integer *lda,
                   real *b, integer *ldb, integer *sdim, real *alphar, real *alphai, real *beta, real *vsl,
                   integer *ldvsl, real *vsr, integer *ldvsr, real *work, integer *lwork, logical *bwork,
                   integer *info);

static logical fb_select_positive_ratio(real *alphar, real *alphai, real *beta) {
    (void)alphai;
    return fabsf(*beta) > 1.0E-6F && (*alphar / *beta) > 0.0F;
}

static logical fb_select_negative_ratio(real *alphar, real *alphai, real *beta) {
    (void)alphai;
    return fabsf(*beta) > 1.0E-6F && (*alphar / *beta) < 0.0F;
}

static void test_sgges_basic(void) {
    TEST_SUITE("sgges_ basic");

    TEST_CASE("Workspace query");
    {
        char jobvsl = 'N';
        char jobvsr = 'N';
        char sort = 'N';
        integer n = 1;
        integer lda = 1;
        integer ldb = 1;
        integer ldvsl = 1;
        integer ldvsr = 1;
        integer sdim = 0;
        integer lwork = -1;
        integer info = -1;
        real a[1] = {2.0F};
        real b[1] = {1.0F};
        real alphar[1] = {0.0F};
        real alphai[1] = {0.0F};
        real beta[1] = {0.0F};
        real vsl[1] = {0.0F};
        real vsr[1] = {0.0F};
        real work[1] = {0.0F};
        logical bwork[1] = {0};

        sgges_(&jobvsl, &jobvsr, &sort, NULL, &n, a, &lda, b, &ldb, &sdim, alphar, alphai, beta, vsl, &ldvsl, vsr,
               &ldvsr, work, &lwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "sgges_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 1.0F, "sgges_ reports workspace");
    }

    TEST_CASE("Sorting requires select callback");
    {
        char jobvsl = 'N';
        char jobvsr = 'N';
        char sort = 'S';
        integer n = 1;
        integer lda = 1;
        integer ldb = 1;
        integer ldvsl = 1;
        integer ldvsr = 1;
        integer sdim = 0;
        integer lwork = 32;
        integer info = -1;
        real a[1] = {2.0F};
        real b[1] = {1.0F};
        real alphar[1] = {0.0F};
        real alphai[1] = {0.0F};
        real beta[1] = {0.0F};
        real vsl[1] = {0.0F};
        real vsr[1] = {0.0F};
        real work[32] = {0.0F};
        logical bwork[1] = {0};

        sgges_(&jobvsl, &jobvsr, &sort, NULL, &n, a, &lda, b, &ldb, &sdim, alphar, alphai, beta, vsl, &ldvsl, vsr,
               &ldvsr, work, &lwork, bwork, &info);

        ASSERT_EQ_INT(info, -4, "sgges_ rejects sorting without a select callback");
    }

    TEST_CASE("1x1 generalized Schur fallback with selected ratio");
    {
        char jobvsl = 'V';
        char jobvsr = 'V';
        char sort = 'S';
        integer n = 1;
        integer lda = 1;
        integer ldb = 1;
        integer ldvsl = 1;
        integer ldvsr = 1;
        integer sdim = -1;
        integer lwork = 32;
        integer info = -1;
        real a[1] = {6.0F};
        real b[1] = {2.0F};
        real alphar[1] = {0.0F};
        real alphai[1] = {0.0F};
        real beta[1] = {0.0F};
        real vsl[1] = {0.0F};
        real vsr[1] = {0.0F};
        real work[32] = {0.0F};
        logical bwork[1] = {0};

        sgges_(&jobvsl, &jobvsr, &sort, fb_select_positive_ratio, &n, a, &lda, b, &ldb, &sdim, alphar, alphai, beta,
               vsl, &ldvsl, vsr, &ldvsr, work, &lwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "sgges_ selected 1x1 fallback succeeds");
        ASSERT_EQ_INT(sdim, 1, "sgges_ counts selected eigenvalues");
        ASSERT_EQ_FLT(alphar[0], 6.0F, 1.0E-6F, "sgges_ returns alpha real part");
        ASSERT_EQ_FLT(alphai[0], 0.0F, 1.0E-6F, "sgges_ returns alpha imaginary part");
        ASSERT_EQ_FLT(beta[0], 2.0F, 1.0E-6F, "sgges_ returns beta");
        ASSERT_EQ_FLT(vsl[0], 1.0F, 1.0E-6F, "sgges_ returns left Schur vector identity");
        ASSERT_EQ_FLT(vsr[0], 1.0F, 1.0E-6F, "sgges_ returns right Schur vector identity");
    }

    TEST_CASE("1x1 generalized Schur fallback with rejected ratio");
    {
        char jobvsl = 'V';
        char jobvsr = 'V';
        char sort = 'S';
        integer n = 1;
        integer lda = 1;
        integer ldb = 1;
        integer ldvsl = 1;
        integer ldvsr = 1;
        integer sdim = -1;
        integer lwork = 32;
        integer info = -1;
        real a[1] = {6.0F};
        real b[1] = {2.0F};
        real alphar[1] = {0.0F};
        real alphai[1] = {0.0F};
        real beta[1] = {0.0F};
        real vsl[1] = {0.0F};
        real vsr[1] = {0.0F};
        real work[32] = {0.0F};
        logical bwork[1] = {0};

        sgges_(&jobvsl, &jobvsr, &sort, fb_select_negative_ratio, &n, a, &lda, b, &ldb, &sdim, alphar, alphai, beta,
               vsl, &ldvsl, vsr, &ldvsr, work, &lwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "sgges_ rejected 1x1 fallback succeeds");
        ASSERT_EQ_INT(sdim, 0, "sgges_ reports no selected eigenvalues");
        ASSERT_EQ_FLT(alphar[0], 6.0F, 1.0E-6F, "sgges_ preserves rejected alpha real part");
        ASSERT_EQ_FLT(beta[0], 2.0F, 1.0E-6F, "sgges_ preserves rejected beta");
        ASSERT_EQ_FLT(vsl[0], 1.0F, 1.0E-6F, "sgges_ keeps left Schur vector identity");
        ASSERT_EQ_FLT(vsr[0], 1.0F, 1.0E-6F, "sgges_ keeps right Schur vector identity");
    }
}

int main(void) {
    srand(42);
    test_sgges_basic();
    print_test_summary("sgges_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
