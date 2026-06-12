#include "../test_common.h"
#include <blas_reference.h>

#define FB_CGEESX cgeesx_

typedef int (*cgeesx_sel_t)(const float _Complex *);

static int select_positive_real_c(const float _Complex *w) {
    return crealf(*w) > 0.0F;
}

static int select_negative_real_c(const float _Complex *w) {
    return crealf(*w) < 0.0F;
}

static void test_cgeesx_basic(void) {
    TEST_SUITE("cgeesx_ basic");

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
        float _Complex a[1] = {2.0F + (0.5F * _Complex_I)};
        float _Complex w[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex vs[1] = {0.0F + (0.0F * _Complex_I)};
        float rconde[1] = {0.0F};
        float rcondv[1] = {0.0F};
        float _Complex work[2] = {0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I)};
        float rwork[1] = {0.0F};

        FB_CGEESX(&jobvs, &sort, NULL, &sense, &n, a, &lda, &sdim, w, vs, &ldvs, rconde, rcondv, work, &lwork, rwork,
                  bwork, &info);

        ASSERT_EQ_INT(info, 0, "cgeesx_ workspace query succeeds");
        ASSERT_TRUE(crealf(work[0]) >= 1.0F, "cgeesx_ reports workspace");
        ASSERT_EQ_FLT(cimagf(work[0]), 0.0F, 1.0E-6F, "cgeesx_ workspace query keeps imaginary part zero");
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
        float _Complex a[1] = {2.0F + (0.5F * _Complex_I)};
        float _Complex w[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex vs[1] = {0.0F + (0.0F * _Complex_I)};
        float rconde[1] = {0.0F};
        float rcondv[1] = {0.0F};
        float _Complex work[4] = {0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                                  0.0F + (0.0F * _Complex_I)};
        float rwork[1] = {0.0F};

        FB_CGEESX(&jobvs, &sort, NULL, &sense, &n, a, &lda, &sdim, w, vs, &ldvs, rconde, rcondv, work, &lwork, rwork,
                  bwork, &info);

        ASSERT_EQ_INT(info, -3, "cgeesx_ rejects sorting without a select callback");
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
        float _Complex a[1] = {2.0F + (0.5F * _Complex_I)};
        float _Complex w[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex vs[1] = {0.0F + (0.0F * _Complex_I)};
        float rconde[1] = {0.0F};
        float rcondv[1] = {0.0F};
        float _Complex work[4] = {0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                                  0.0F + (0.0F * _Complex_I)};
        float rwork[1] = {0.0F};

        FB_CGEESX(&jobvs, &sort, NULL, &sense, &n, a, &lda, &sdim, w, vs, &ldvs, rconde, rcondv, work, &lwork, rwork,
                  bwork, &info);

        ASSERT_EQ_INT(info, -4, "cgeesx_ rejects condition estimates when sorting is disabled");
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
        float _Complex a[1] = {7.0F + (2.0F * _Complex_I)};
        float _Complex w[1] = {9.0F + (1.0F * _Complex_I)};
        float _Complex vs[1] = {5.0F + (3.0F * _Complex_I)};
        float rconde[1] = {-1.0F};
        float rcondv[1] = {-1.0F};
        float _Complex work[1] = {-1.0F + (-1.0F * _Complex_I)};
        float rwork[1] = {0.0F};

        FB_CGEESX(&jobvs, &sort, NULL, &sense, &n, a, &lda, &sdim, w, vs, &ldvs, rconde, rcondv, work, &lwork, rwork,
                  bwork, &info);

        ASSERT_EQ_INT(info, 0, "cgeesx_ n=0 quick return succeeds");
        ASSERT_EQ_INT(sdim, 0, "cgeesx_ n=0 quick return clears sdim");
        ASSERT_EQ_FLT(crealf(work[0]), 1.0F, 1.0E-6F, "cgeesx_ n=0 quick return reports minimal workspace");
        ASSERT_EQ_FLT(cimagf(work[0]), 0.0F, 1.0E-6F, "cgeesx_ n=0 quick return clears workspace imaginary part");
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
        float _Complex a[1] = {3.0F + (4.0F * _Complex_I)};
        float _Complex w[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex vs[1] = {0.0F + (0.0F * _Complex_I)};
        float rconde[1] = {0.0F};
        float rcondv[1] = {0.0F};
        float _Complex work[4] = {0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                                  0.0F + (0.0F * _Complex_I)};
        float rwork[1] = {0.0F};

        FB_CGEESX(&jobvs, &sort, select_positive_real_c, &sense, &n, a, &lda, &sdim, w, vs, &ldvs, rconde, rcondv, work,
                  &lwork, rwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "cgeesx_ selected 1x1 fallback succeeds");
        ASSERT_EQ_INT(sdim, 1, "cgeesx_ counts selected eigenvalues");
        ASSERT_EQ_FLT(crealf(w[0]), 3.0F, 1.0E-6F, "cgeesx_ returns eigenvalue real part");
        ASSERT_EQ_FLT(cimagf(w[0]), 4.0F, 1.0E-6F, "cgeesx_ returns eigenvalue imaginary part");
        ASSERT_EQ_FLT(crealf(a[0]), 3.0F, 1.0E-6F, "cgeesx_ stores Schur form real part in A");
        ASSERT_EQ_FLT(cimagf(a[0]), 4.0F, 1.0E-6F, "cgeesx_ stores Schur form imaginary part in A");
        ASSERT_EQ_FLT(crealf(vs[0]), 1.0F, 1.0E-6F, "cgeesx_ returns identity Schur vector real part");
        ASSERT_EQ_FLT(cimagf(vs[0]), 0.0F, 1.0E-6F, "cgeesx_ returns identity Schur vector imaginary part");
        ASSERT_EQ_FLT(rconde[0], 1.0F, 1.0E-6F, "cgeesx_ sets reciprocal condition estimate");
        ASSERT_EQ_FLT(rcondv[0], 1.0F, 1.0E-6F, "cgeesx_ sets invariant-subspace estimate");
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
        float _Complex a[1] = {3.0F + (4.0F * _Complex_I)};
        float _Complex w[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex vs[1] = {0.0F + (0.0F * _Complex_I)};
        float rconde[1] = {-1.0F};
        float rcondv[1] = {-1.0F};
        float _Complex work[4] = {0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                                  0.0F + (0.0F * _Complex_I)};
        float rwork[1] = {0.0F};

        FB_CGEESX(&jobvs, &sort, select_negative_real_c, &sense, &n, a, &lda, &sdim, w, vs, &ldvs, rconde, rcondv, work,
                  &lwork, rwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "cgeesx_ rejected 1x1 fallback succeeds");
        ASSERT_EQ_INT(sdim, 0, "cgeesx_ reports no selected eigenvalues");
        ASSERT_EQ_FLT(crealf(w[0]), 3.0F, 1.0E-6F, "cgeesx_ preserves rejected eigenvalue real part");
        ASSERT_EQ_FLT(cimagf(w[0]), 4.0F, 1.0E-6F, "cgeesx_ preserves rejected eigenvalue imaginary part");
        ASSERT_EQ_FLT(crealf(vs[0]), 1.0F, 1.0E-6F, "cgeesx_ keeps identity Schur vector real part");
        ASSERT_EQ_FLT(cimagf(vs[0]), 0.0F, 1.0E-6F, "cgeesx_ keeps identity Schur vector imaginary part");
    }
}

int main(void) {
    srand(42);
    test_cgeesx_basic();
    print_test_summary("cgeesx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
