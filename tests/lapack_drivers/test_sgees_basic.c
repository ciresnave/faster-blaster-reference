#include "../test_common.h"
#include <blas_reference.h>

#define FB_SGEES sgees_

typedef int (*sgees_sel_t)(const float *, const float *);

static int select_positive_real_s(const float *wr, const float *wi) {
    (void)wi;
    return *wr > 0.0F;
}

static int select_negative_real_s(const float *wr, const float *wi) {
    (void)wi;
    return *wr < 0.0F;
}

static void test_sgees_basic(void) {
    TEST_SUITE("sgees_ basic");

    TEST_CASE("Workspace query");
    {
        char jobvs = 'N';
        char sort = 'N';
        int n = 1;
        int lda = 1;
        int ldvs = 1;
        int sdim = 0;
        int lwork = -1;
        int info = -1;
        int bwork[1] = {0};
        float a[1] = {2.0F};
        float wr[1] = {0.0F};
        float wi[1] = {0.0F};
        float vs[1] = {0.0F};
        float work[1] = {0.0F};

        FB_SGEES(&jobvs, &sort, NULL, &n, a, &lda, &sdim, wr, wi, vs, &ldvs, work, &lwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "sgees_ workspace query succeeds");
        ASSERT_EQ_FLT(work[0], 1.0F, 1.0E-6F, "sgees_ workspace query reports minimal 1x1 workspace");
    }

    TEST_CASE("Quick return for n=0");
    {
        char jobvs = 'N';
        char sort = 'N';
        int n = 0;
        int lda = 1;
        int ldvs = 1;
        int sdim = -1;
        int lwork = 1;
        int info = -1;
        int bwork[1] = {0};
        float a[1] = {7.0F};
        float wr[1] = {9.0F};
        float wi[1] = {5.0F};
        float vs[1] = {3.0F};
        float work[1] = {-1.0F};

        FB_SGEES(&jobvs, &sort, NULL, &n, a, &lda, &sdim, wr, wi, vs, &ldvs, work, &lwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "sgees_ n=0 quick return succeeds");
        ASSERT_EQ_INT(sdim, 0, "sgees_ n=0 quick return clears sdim");
    }

    TEST_CASE("Invalid ldvs uses sgees argument numbering");
    {
        char jobvs = 'V';
        char sort = 'N';
        int n = 1;
        int lda = 1;
        int ldvs = 0;
        int sdim = -1;
        int lwork = 4;
        int info = -1;
        int bwork[1] = {0};
        float a[1] = {1.0F};
        float wr[1] = {0.0F};
        float wi[1] = {0.0F};
        float vs[1] = {0.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        FB_SGEES(&jobvs, &sort, NULL, &n, a, &lda, &sdim, wr, wi, vs, &ldvs, work, &lwork, bwork, &info);

        ASSERT_EQ_INT(info, -10, "sgees_ reports ldvs using sgees argument numbering");
    }

    TEST_CASE("1x1 no-sort fallback clears sdim");
    {
        char jobvs = 'V';
        char sort = 'N';
        int n = 1;
        int lda = 1;
        int ldvs = 1;
        int sdim = -1;
        int lwork = 4;
        int info = -1;
        int bwork[1] = {7};
        float a[1] = {3.0F};
        float wr[1] = {0.0F};
        float wi[1] = {0.0F};
        float vs[1] = {0.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        FB_SGEES(&jobvs, &sort, NULL, &n, a, &lda, &sdim, wr, wi, vs, &ldvs, work, &lwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "sgees_ 1x1 no-sort fallback succeeds");
        ASSERT_EQ_INT(sdim, 0, "sgees_ leaves sdim zero when sorting is disabled");
        ASSERT_EQ_FLT(wr[0], 3.0F, 1.0E-6F, "sgees_ returns eigenvalue real part");
        ASSERT_EQ_FLT(wi[0], 0.0F, 1.0E-6F, "sgees_ returns zero imaginary part");
        ASSERT_EQ_FLT(vs[0], 1.0F, 1.0E-6F, "sgees_ returns identity Schur vector for 1x1 case");
    }

    TEST_CASE("1x1 sort counts selected eigenvalue");
    {
        char jobvs = 'V';
        char sort = 'S';
        int n = 1;
        int lda = 1;
        int ldvs = 1;
        int sdim = -1;
        int lwork = 4;
        int info = -1;
        int bwork[1] = {0};
        float a[1] = {3.0F};
        float wr[1] = {0.0F};
        float wi[1] = {0.0F};
        float vs[1] = {0.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        FB_SGEES(&jobvs, &sort, select_positive_real_s, &n, a, &lda, &sdim, wr, wi, vs, &ldvs, work, &lwork, bwork,
                 &info);

        ASSERT_EQ_INT(info, 0, "sgees_ selected 1x1 fallback succeeds");
        ASSERT_EQ_INT(sdim, 1, "sgees_ counts selected eigenvalues");
        ASSERT_EQ_INT(bwork[0], 1, "sgees_ marks the selected eigenvalue in bwork");
    }

    TEST_CASE("1x1 sort rejects eigenvalue");
    {
        char jobvs = 'V';
        char sort = 'S';
        int n = 1;
        int lda = 1;
        int ldvs = 1;
        int sdim = -1;
        int lwork = 4;
        int info = -1;
        int bwork[1] = {1};
        float a[1] = {3.0F};
        float wr[1] = {0.0F};
        float wi[1] = {0.0F};
        float vs[1] = {0.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        FB_SGEES(&jobvs, &sort, select_negative_real_s, &n, a, &lda, &sdim, wr, wi, vs, &ldvs, work, &lwork, bwork,
                 &info);

        ASSERT_EQ_INT(info, 0, "sgees_ rejected 1x1 fallback succeeds");
        ASSERT_EQ_INT(sdim, 0, "sgees_ reports no selected eigenvalues");
        ASSERT_EQ_INT(bwork[0], 0, "sgees_ clears bwork for a rejected eigenvalue");
    }
}

int main(void) {
    srand(42);
    test_sgees_basic();
    print_test_summary("sgees_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
