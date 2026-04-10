/* Deterministic tests for sggqrf_. */
#include "../test_common.h"

#include <math.h>

extern void sggqrf_(int *n, int *m, int *p, float *a, int *lda, float *taua, float *b, int *ldb, float *taub,
                    float *work, int *lwork, int *info);

static void test_sggqrf_basic(void) {
    TEST_SUITE("sggqrf_ basic");

    TEST_CASE("Rejects negative n");
    {
        int n = -1;
        int m = 1;
        int p = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = 1;
        int info = 0;
        float a[1] = {0.0F};
        float taua[1] = {0.0F};
        float b[1] = {0.0F};
        float taub[1] = {0.0F};
        float work[1] = {0.0F};

        sggqrf_(&n, &m, &p, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "sggqrf_ rejects negative n");
    }

    TEST_CASE("Rejects lda smaller than n");
    {
        int n = 2;
        int m = 1;
        int p = 1;
        int lda = 1;
        int ldb = 2;
        int lwork = 4;
        int info = 0;
        float a[2] = {0.0F, 0.0F};
        float taua[1] = {0.0F};
        float b[2] = {0.0F, 0.0F};
        float taub[1] = {0.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        sggqrf_(&n, &m, &p, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, -5, "sggqrf_ rejects lda < n");
    }

    TEST_CASE("Workspace query returns positive size");
    {
        int n = 1;
        int m = 1;
        int p = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = -1;
        int info = -1;
        float a[1] = {0.0F};
        float taua[1] = {0.0F};
        float b[1] = {0.0F};
        float taub[1] = {0.0F};
        float work[1] = {0.0F};

        sggqrf_(&n, &m, &p, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sggqrf_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 1.0F, "sggqrf_ workspace query returns positive size");
    }

    TEST_CASE("Scalar coupled factorization preserves magnitudes");
    {
        int n = 1;
        int m = 1;
        int p = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = 8;
        int info = -1;
        float a[1] = {2.0F};
        float taua[1] = {0.0F};
        float b[1] = {3.0F};
        float taub[1] = {0.0F};
        float work[8] = {0.0F};

        sggqrf_(&n, &m, &p, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sggqrf_ factors 1x1 pair");
        ASSERT_EQ_FLT(fabsf(a[0]), 2.0F, 1.0e-6F, "sggqrf_ preserves |A(1,1)|");
        ASSERT_EQ_FLT(fabsf(b[0]), 3.0F, 1.0e-6F, "sggqrf_ preserves |B(1,1)|");
    }
}

int main(void) {
    srand(42);
    test_sggqrf_basic();
    print_test_summary("sggqrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
