#include "../test_common.h"
#include <blas_reference.h>

#define FB_DGEES dgees_

typedef int (*dgees_sel_t)(const double *, const double *);

static int select_positive_real_d(const double *wr, const double *wi) {
    (void)wi;
    return *wr > 0.0;
}

static int select_negative_real_d(const double *wr, const double *wi) {
    (void)wi;
    return *wr < 0.0;
}

static void test_dgees_basic(void) {
    TEST_SUITE("dgees_ basic");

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
        double a[1] = {2.0};
        double wr[1] = {0.0};
        double wi[1] = {0.0};
        double vs[1] = {0.0};
        double work[1] = {0.0};

        FB_DGEES(&jobvs, &sort, NULL, &n, a, &lda, &sdim, wr, wi, vs, &ldvs, work, &lwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "dgees_ workspace query succeeds");
        ASSERT_EQ_DBL(work[0], 1.0, 1.0E-12, "dgees_ workspace query reports minimal 1x1 workspace");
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
        double a[1] = {7.0};
        double wr[1] = {9.0};
        double wi[1] = {5.0};
        double vs[1] = {3.0};
        double work[1] = {-1.0};

        FB_DGEES(&jobvs, &sort, NULL, &n, a, &lda, &sdim, wr, wi, vs, &ldvs, work, &lwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "dgees_ n=0 quick return succeeds");
        ASSERT_EQ_INT(sdim, 0, "dgees_ n=0 quick return clears sdim");
    }

    TEST_CASE("Invalid ldvs uses dgees argument numbering");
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
        double a[1] = {1.0};
        double wr[1] = {0.0};
        double wi[1] = {0.0};
        double vs[1] = {0.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};

        FB_DGEES(&jobvs, &sort, NULL, &n, a, &lda, &sdim, wr, wi, vs, &ldvs, work, &lwork, bwork, &info);

        ASSERT_EQ_INT(info, -10, "dgees_ reports ldvs using dgees argument numbering");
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
        double a[1] = {3.0};
        double wr[1] = {0.0};
        double wi[1] = {0.0};
        double vs[1] = {0.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};

        FB_DGEES(&jobvs, &sort, NULL, &n, a, &lda, &sdim, wr, wi, vs, &ldvs, work, &lwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "dgees_ 1x1 no-sort fallback succeeds");
        ASSERT_EQ_INT(sdim, 0, "dgees_ leaves sdim zero when sorting is disabled");
        ASSERT_EQ_DBL(wr[0], 3.0, 1.0E-12, "dgees_ returns eigenvalue real part");
        ASSERT_EQ_DBL(wi[0], 0.0, 1.0E-12, "dgees_ returns zero imaginary part");
        ASSERT_EQ_DBL(vs[0], 1.0, 1.0E-12, "dgees_ returns identity Schur vector for 1x1 case");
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
        double a[1] = {3.0};
        double wr[1] = {0.0};
        double wi[1] = {0.0};
        double vs[1] = {0.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};

        FB_DGEES(&jobvs, &sort, select_positive_real_d, &n, a, &lda, &sdim, wr, wi, vs, &ldvs, work, &lwork, bwork,
                 &info);

        ASSERT_EQ_INT(info, 0, "dgees_ selected 1x1 fallback succeeds");
        ASSERT_EQ_INT(sdim, 1, "dgees_ counts selected eigenvalues");
        ASSERT_EQ_INT(bwork[0], 1, "dgees_ marks the selected eigenvalue in bwork");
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
        double a[1] = {3.0};
        double wr[1] = {0.0};
        double wi[1] = {0.0};
        double vs[1] = {0.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};

        FB_DGEES(&jobvs, &sort, select_negative_real_d, &n, a, &lda, &sdim, wr, wi, vs, &ldvs, work, &lwork, bwork,
                 &info);

        ASSERT_EQ_INT(info, 0, "dgees_ rejected 1x1 fallback succeeds");
        ASSERT_EQ_INT(sdim, 0, "dgees_ reports no selected eigenvalues");
        ASSERT_EQ_INT(bwork[0], 0, "dgees_ clears bwork for a rejected eigenvalue");
    }
}

int main(void) {
    srand(42);
    test_dgees_basic();
    print_test_summary("dgees_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
