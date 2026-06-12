/* Test for sggesx_ */
#include "../test_common.h"
#include <stdlib.h>

typedef int (*sggesx_sel_t)(float *, float *, float *);
extern void sggesx_(char *jobvsl, char *jobvsr, char *sort, sggesx_sel_t selctg, char *sense, int *n, float *a,
                    int *lda, float *b, int *ldb, int *sdim, float *alphar, float *alphai, float *beta, float *vsl,
                    int *ldvsl, float *vsr, int *ldvsr, float *rconde, float *rcondv, float *work, int *lwork,
                    int *iwork, int *liwork, int *bwork, int *info);

static int select_positive_ratio(float *alphar, float *alphai, float *beta) {
    (void)alphai;
    return *beta != 0.0F && (*alphar / *beta) > 0.0F;
}

static void test_sggesx_basic(void) {
    TEST_SUITE("sggesx_ basic");

    TEST_CASE("Workspace query");
    {
        char jobvsl = 'N';
        char jobvsr = 'N';
        char sort = 'N';
        char sense = 'N';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int sdim = 0;
        int ldvsl = 1;
        int ldvsr = 1;
        int lwork = -1;
        int liwork = -1;
        int info = -1;
        float a[1] = {2.0F};
        float b[1] = {1.0F};
        float alphar[1] = {0.0F};
        float alphai[1] = {0.0F};
        float beta[1] = {0.0F};
        float vsl[1] = {0.0F};
        float vsr[1] = {0.0F};
        float rconde[1] = {0.0F};
        float rcondv[1] = {0.0F};
        float work[2] = {0.0F};
        int iwork[1] = {0};
        int bwork[1] = {0};

        sggesx_(&jobvsl, &jobvsr, &sort, NULL, &sense, &n, a, &lda, b, &ldb, &sdim, alphar, alphai, beta, vsl, &ldvsl,
                vsr, &ldvsr, rconde, rcondv, work, &lwork, iwork, &liwork, bwork, &info);

        ASSERT_EQ_INT(0, info, "sggesx_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 1.0F, "sggesx_ reports workspace");
        ASSERT_TRUE(iwork[0] >= 1, "sggesx_ reports integer workspace");
    }

    TEST_CASE("Sorting requires select callback");
    {
        char jobvsl = 'N';
        char jobvsr = 'N';
        char sort = 'S';
        char sense = 'N';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int sdim = 0;
        int ldvsl = 1;
        int ldvsr = 1;
        int lwork = 8;
        int liwork = 1;
        int info = -1;
        float a[1] = {2.0F};
        float b[1] = {1.0F};
        float alphar[1] = {0.0F};
        float alphai[1] = {0.0F};
        float beta[1] = {0.0F};
        float vsl[1] = {0.0F};
        float vsr[1] = {0.0F};
        float rconde[1] = {0.0F};
        float rcondv[1] = {0.0F};
        float work[8] = {0.0F};
        int iwork[1] = {0};
        int bwork[1] = {0};

        sggesx_(&jobvsl, &jobvsr, &sort, NULL, &sense, &n, a, &lda, b, &ldb, &sdim, alphar, alphai, beta, vsl, &ldvsl,
                vsr, &ldvsr, rconde, rcondv, work, &lwork, iwork, &liwork, bwork, &info);

        ASSERT_EQ_INT(-4, info, "sggesx_ rejects sorting without a select callback");
    }

    TEST_CASE("Condition estimates require sorting");
    {
        char jobvsl = 'N';
        char jobvsr = 'N';
        char sort = 'N';
        char sense = 'B';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int sdim = 0;
        int ldvsl = 1;
        int ldvsr = 1;
        int lwork = 8;
        int liwork = 1;
        int info = -1;
        float a[1] = {2.0F};
        float b[1] = {1.0F};
        float alphar[1] = {0.0F};
        float alphai[1] = {0.0F};
        float beta[1] = {0.0F};
        float vsl[1] = {0.0F};
        float vsr[1] = {0.0F};
        float rconde[1] = {0.0F};
        float rcondv[1] = {0.0F};
        float work[8] = {0.0F};
        int iwork[1] = {0};
        int bwork[1] = {0};

        sggesx_(&jobvsl, &jobvsr, &sort, NULL, &sense, &n, a, &lda, b, &ldb, &sdim, alphar, alphai, beta, vsl, &ldvsl,
                vsr, &ldvsr, rconde, rcondv, work, &lwork, iwork, &liwork, bwork, &info);

        ASSERT_EQ_INT(-5, info, "sggesx_ rejects condition estimates when sorting is disabled");
    }

    TEST_CASE("1x1 generalized Schur fallback");
    {
        char jobvsl = 'V';
        char jobvsr = 'V';
        char sort = 'S';
        char sense = 'B';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int sdim = -1;
        int ldvsl = 1;
        int ldvsr = 1;
        int lwork = 8;
        int liwork = 1;
        int info = -1;
        float a[1] = {6.0F};
        float b[1] = {2.0F};
        float alphar[1] = {0.0F};
        float alphai[1] = {1.0F};
        float beta[1] = {0.0F};
        float vsl[1] = {0.0F};
        float vsr[1] = {0.0F};
        float rconde[1] = {0.0F};
        float rcondv[1] = {0.0F};
        float work[8] = {0.0F};
        int iwork[1] = {0};
        int bwork[1] = {0};

        sggesx_(&jobvsl, &jobvsr, &sort, select_positive_ratio, &sense, &n, a, &lda, b, &ldb, &sdim, alphar, alphai,
                beta, vsl, &ldvsl, vsr, &ldvsr, rconde, rcondv, work, &lwork, iwork, &liwork, bwork, &info);

        ASSERT_EQ_INT(0, info, "sggesx_ 1x1 fallback succeeds");
        ASSERT_EQ_INT(1, sdim, "sggesx_ counts selected eigenvalues");
        ASSERT_EQ_FLT(alphar[0], 6.0F, 1.0E-6F, "sggesx_ returns alpha real part");
        ASSERT_EQ_FLT(alphai[0], 0.0F, 1.0E-6F, "sggesx_ returns alpha imaginary part");
        ASSERT_EQ_FLT(beta[0], 2.0F, 1.0E-6F, "sggesx_ returns beta");
        ASSERT_EQ_FLT(vsl[0], 1.0F, 1.0E-6F, "sggesx_ returns left Schur vector identity");
        ASSERT_EQ_FLT(vsr[0], 1.0F, 1.0E-6F, "sggesx_ returns right Schur vector identity");
        ASSERT_EQ_FLT(rconde[0], 1.0F, 1.0E-6F, "sggesx_ sets reciprocal condition estimate");
        ASSERT_EQ_FLT(rcondv[0], 1.0F, 1.0E-6F, "sggesx_ sets invariant-subspace condition estimate");
    }
}

int main(void) {
    srand(42);
    test_sggesx_basic();
    print_test_summary("sggesx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
