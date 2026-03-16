/* Test for sormhr_ - apply Hessenberg reduction orthogonal matrix (single) */
#include "../test_common.h"
#include <stdlib.h>

extern void sormhr_(const char *side, const char *trans, const int *m, const int *n, const int *ilo, const int *ihi,
                    const float *a, const int *lda, const float *tau, float *c, const int *ldc, float *work,
                    const int *lwork, int *info);

static void test_sormhr_input_validation(void) {
    TEST_SUITE("sormhr_ input validation");
    TEST_CASE("m < 0 gives info < 0");
    {
        const char side = 'L';
        const char trans = 'N';
        const int m = -1;
        const int n = 1;
        const int ilo = 1;
        const int ihi = 0;
        const int lda = 1;
        const int ldc = 1;
        const int lwork = 4;
        int info = 0;
        float a[1] = {1.0f};
        float tau[1] = {0.0f};
        float c[1] = {1.0f};
        float work[4];
        sormhr_(&side, &trans, &m, &n, &ilo, &ihi, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_TRUE(info < 0, "sormhr_: m=-1 gives info < 0");
    }
}

static void test_sormhr_workspace_query(void) {
    TEST_SUITE("sormhr_ workspace query");
    TEST_CASE("lwork=-1 returns info=0 and optimal work size");
    {
        const char side = 'L';
        const char trans = 'N';
        const int m = 4;
        const int n = 4;
        const int ilo = 1;
        const int ihi = 4;
        const int lda = 4;
        const int ldc = 4;
        const int lwork = -1;
        int info = 0;
        float a[16] = {0.0f};
        float tau[3] = {0.0f, 0.0f, 0.0f};
        float c[16] = {0.0f};
        float work_q[1];
        sormhr_(&side, &trans, &m, &n, &ilo, &ihi, a, &lda, tau, c, &ldc, work_q, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sormhr_: workspace query returns info=0");
        ASSERT_TRUE(work_q[0] >= 1.0f, "sormhr_: workspace query returns positive work size");
    }
}

static void test_sormhr_identity(void) {
    TEST_SUITE("sormhr_ identity transformation");
    TEST_CASE("Apply zero-tau Q (ihi < ilo) -> C unchanged");
    {
        /* With ihi < ilo (no reflections), C should be unchanged */
        const char side = 'L';
        const char trans = 'N';
        const int m = 2;
        const int n = 2;
        const int ilo = 2;
        const int ihi = 1; /* ihi < ilo -> no reflections applied */
        const int lda = 2;
        const int ldc = 2;
        const int lwork = -1;
        int info = 0;
        float a[4] = {1.0f, 0.0f, 0.0f, 1.0f};
        float tau[1] = {0.0f};
        float c[4] = {3.0f, 0.0f, 0.0f, 5.0f};
        float work_q[1];
        sormhr_(&side, &trans, &m, &n, &ilo, &ihi, a, &lda, tau, c, &ldc, work_q, &lwork, &info);
        int opt = (int)work_q[0];
        if (opt < 1) {
            opt = 1;
        }
        float *work = (float *)malloc((size_t)opt * sizeof(float));
        sormhr_(&side, &trans, &m, &n, &ilo, &ihi, a, &lda, tau, c, &ldc, work, &opt, &info);
        free(work);
        ASSERT_EQ_INT(info, 0, "sormhr_: identity case returns info=0");
        ASSERT_EQ_FLT(c[0], 3.0f, 1e-5f, "sormhr_: C[0,0] = 3.0 (unchanged)");
        ASSERT_EQ_FLT(c[3], 5.0f, 1e-5f, "sormhr_: C[1,1] = 5.0 (unchanged)");
    }
}

int main(void) {
    srand(42);
    test_sormhr_input_validation();
    test_sormhr_workspace_query();
    test_sormhr_identity();
    print_test_summary("sormhr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
