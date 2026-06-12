#include "../test_common.h"
#include <blas_reference.h>

#define FB_ZGEESX zgeesx_

typedef int (*zgeesx_sel_t)(const double _Complex *);

static int select_positive_real_z(const double _Complex *w) {
    return creal(*w) > 0.0;
}

static int select_negative_real_z(const double _Complex *w) {
    return creal(*w) < 0.0;
}

static void test_zgeesx_basic(void) {
    TEST_SUITE("zgeesx_ basic");

    TEST_CASE("Workspace query");
    {
        char jobvs = 'N';
        char sort = 'N';
        char sense = 'N';
        int n = 1;
        int lda = 1;
        int ldvs = 1;
        int sdim = 0;
        int lwork = -1;
        int info = -1;
        int bwork[1] = {0};
        double _Complex a[1] = {2.0 + (0.5 * _Complex_I)};
        double _Complex w[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex vs[1] = {0.0 + (0.0 * _Complex_I)};
        double rconde[1] = {0.0};
        double rcondv[1] = {0.0};
        double _Complex work[2] = {0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};
        double rwork[1] = {0.0};

        FB_ZGEESX(&jobvs, &sort, NULL, &sense, &n, a, &lda, &sdim, w, vs, &ldvs, rconde, rcondv, work, &lwork, rwork,
                  bwork, &info);

        ASSERT_EQ_INT(info, 0, "zgeesx_ workspace query succeeds");
        ASSERT_TRUE(creal(work[0]) >= 1.0, "zgeesx_ reports workspace");
        ASSERT_EQ_DBL(cimag(work[0]), 0.0, 1.0E-12, "zgeesx_ workspace query keeps imaginary part zero");
    }

    TEST_CASE("Sorting requires select callback");
    {
        char jobvs = 'N';
        char sort = 'S';
        char sense = 'N';
        int n = 1;
        int lda = 1;
        int ldvs = 1;
        int sdim = 0;
        int lwork = 4;
        int info = -1;
        int bwork[1] = {0};
        double _Complex a[1] = {2.0 + (0.5 * _Complex_I)};
        double _Complex w[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex vs[1] = {0.0 + (0.0 * _Complex_I)};
        double rconde[1] = {0.0};
        double rcondv[1] = {0.0};
        double _Complex work[4] = {0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                   0.0 + (0.0 * _Complex_I)};
        double rwork[1] = {0.0};

        FB_ZGEESX(&jobvs, &sort, NULL, &sense, &n, a, &lda, &sdim, w, vs, &ldvs, rconde, rcondv, work, &lwork, rwork,
                  bwork, &info);

        ASSERT_EQ_INT(info, -3, "zgeesx_ rejects sorting without a select callback");
    }

    TEST_CASE("Condition estimates require sorting");
    {
        char jobvs = 'N';
        char sort = 'N';
        char sense = 'B';
        int n = 1;
        int lda = 1;
        int ldvs = 1;
        int sdim = 0;
        int lwork = 4;
        int info = -1;
        int bwork[1] = {0};
        double _Complex a[1] = {2.0 + (0.5 * _Complex_I)};
        double _Complex w[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex vs[1] = {0.0 + (0.0 * _Complex_I)};
        double rconde[1] = {0.0};
        double rcondv[1] = {0.0};
        double _Complex work[4] = {0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                   0.0 + (0.0 * _Complex_I)};
        double rwork[1] = {0.0};

        FB_ZGEESX(&jobvs, &sort, NULL, &sense, &n, a, &lda, &sdim, w, vs, &ldvs, rconde, rcondv, work, &lwork, rwork,
                  bwork, &info);

        ASSERT_EQ_INT(info, -4, "zgeesx_ rejects condition estimates when sorting is disabled");
    }

    TEST_CASE("Quick return for n=0");
    {
        char jobvs = 'N';
        char sort = 'N';
        char sense = 'N';
        int n = 0;
        int lda = 1;
        int ldvs = 1;
        int sdim = -1;
        int lwork = 1;
        int info = -1;
        int bwork[1] = {0};
        double _Complex a[1] = {7.0 + (2.0 * _Complex_I)};
        double _Complex w[1] = {9.0 + (1.0 * _Complex_I)};
        double _Complex vs[1] = {5.0 + (3.0 * _Complex_I)};
        double rconde[1] = {-1.0};
        double rcondv[1] = {-1.0};
        double _Complex work[1] = {-1.0 + (-1.0 * _Complex_I)};
        double rwork[1] = {0.0};

        FB_ZGEESX(&jobvs, &sort, NULL, &sense, &n, a, &lda, &sdim, w, vs, &ldvs, rconde, rcondv, work, &lwork, rwork,
                  bwork, &info);

        ASSERT_EQ_INT(info, 0, "zgeesx_ n=0 quick return succeeds");
        ASSERT_EQ_INT(sdim, 0, "zgeesx_ n=0 quick return clears sdim");
        ASSERT_EQ_DBL(creal(work[0]), 1.0, 1.0E-12, "zgeesx_ n=0 quick return reports minimal workspace");
        ASSERT_EQ_DBL(cimag(work[0]), 0.0, 1.0E-12, "zgeesx_ n=0 quick return clears workspace imaginary part");
    }

    TEST_CASE("1x1 Schur fallback with selected eigenvalue");
    {
        char jobvs = 'V';
        char sort = 'S';
        char sense = 'B';
        int n = 1;
        int lda = 1;
        int ldvs = 1;
        int sdim = -1;
        int lwork = 4;
        int info = -1;
        int bwork[1] = {0};
        double _Complex a[1] = {3.0 + (4.0 * _Complex_I)};
        double _Complex w[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex vs[1] = {0.0 + (0.0 * _Complex_I)};
        double rconde[1] = {0.0};
        double rcondv[1] = {0.0};
        double _Complex work[4] = {0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                   0.0 + (0.0 * _Complex_I)};
        double rwork[1] = {0.0};

        FB_ZGEESX(&jobvs, &sort, select_positive_real_z, &sense, &n, a, &lda, &sdim, w, vs, &ldvs, rconde, rcondv, work,
                  &lwork, rwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "zgeesx_ selected 1x1 fallback succeeds");
        ASSERT_EQ_INT(sdim, 1, "zgeesx_ counts selected eigenvalues");
        ASSERT_EQ_DBL(creal(w[0]), 3.0, 1.0E-12, "zgeesx_ returns eigenvalue real part");
        ASSERT_EQ_DBL(cimag(w[0]), 4.0, 1.0E-12, "zgeesx_ returns eigenvalue imaginary part");
        ASSERT_EQ_DBL(creal(a[0]), 3.0, 1.0E-12, "zgeesx_ stores Schur form real part in A");
        ASSERT_EQ_DBL(cimag(a[0]), 4.0, 1.0E-12, "zgeesx_ stores Schur form imaginary part in A");
        ASSERT_EQ_DBL(creal(vs[0]), 1.0, 1.0E-12, "zgeesx_ returns identity Schur vector real part");
        ASSERT_EQ_DBL(cimag(vs[0]), 0.0, 1.0E-12, "zgeesx_ returns identity Schur vector imaginary part");
        ASSERT_EQ_DBL(rconde[0], 1.0, 1.0E-12, "zgeesx_ sets reciprocal condition estimate");
        ASSERT_EQ_DBL(rcondv[0], 1.0, 1.0E-12, "zgeesx_ sets invariant-subspace estimate");
    }

    TEST_CASE("1x1 Schur fallback with rejected eigenvalue");
    {
        char jobvs = 'V';
        char sort = 'S';
        char sense = 'N';
        int n = 1;
        int lda = 1;
        int ldvs = 1;
        int sdim = -1;
        int lwork = 4;
        int info = -1;
        int bwork[1] = {0};
        double _Complex a[1] = {3.0 + (4.0 * _Complex_I)};
        double _Complex w[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex vs[1] = {0.0 + (0.0 * _Complex_I)};
        double rconde[1] = {-1.0};
        double rcondv[1] = {-1.0};
        double _Complex work[4] = {0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                   0.0 + (0.0 * _Complex_I)};
        double rwork[1] = {0.0};

        FB_ZGEESX(&jobvs, &sort, select_negative_real_z, &sense, &n, a, &lda, &sdim, w, vs, &ldvs, rconde, rcondv, work,
                  &lwork, rwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "zgeesx_ rejected 1x1 fallback succeeds");
        ASSERT_EQ_INT(sdim, 0, "zgeesx_ reports no selected eigenvalues");
        ASSERT_EQ_DBL(creal(w[0]), 3.0, 1.0E-12, "zgeesx_ preserves rejected eigenvalue real part");
        ASSERT_EQ_DBL(cimag(w[0]), 4.0, 1.0E-12, "zgeesx_ preserves rejected eigenvalue imaginary part");
        ASSERT_EQ_DBL(creal(vs[0]), 1.0, 1.0E-12, "zgeesx_ keeps identity Schur vector real part");
        ASSERT_EQ_DBL(cimag(vs[0]), 0.0, 1.0E-12, "zgeesx_ keeps identity Schur vector imaginary part");
    }
}

int main(void) {
    srand(42);
    test_zgeesx_basic();
    print_test_summary("zgeesx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
