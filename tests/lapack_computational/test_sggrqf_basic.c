/* Deterministic tests for sggrqf_. */
#include "../test_common.h"

#include <math.h>

extern void sggrqf_(int *m, int *p, int *n, float *a, int *lda, float *taua, float *b, int *ldb, float *taub,
                    float *work, int *lwork, int *info);

static void test_sggrqf_basic(void) {
    TEST_SUITE("sggrqf_ basic");

    TEST_CASE("Rejects negative m");
    {
        int m = -1;
        int p = 1;
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = 1;
        int info = 0;
        float a[1] = {0.0F};
        float taua[1] = {0.0F};
        float b[1] = {0.0F};
        float taub[1] = {0.0F};
        float work[1] = {0.0F};

        sggrqf_(&m, &p, &n, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "sggrqf_ rejects negative m");
    }

    TEST_CASE("Rejects ldb smaller than p");
    {
        int m = 1;
        int p = 2;
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = 4;
        int info = 0;
        float a[1] = {0.0F};
        float taua[1] = {0.0F};
        float b[2] = {0.0F, 0.0F};
        float taub[1] = {0.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        sggrqf_(&m, &p, &n, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, -8, "sggrqf_ rejects ldb < p");
    }

    TEST_CASE("Workspace query returns positive size");
    {
        int m = 1;
        int p = 1;
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = -1;
        int info = -1;
        float a[1] = {0.0F};
        float taua[1] = {0.0F};
        float b[1] = {0.0F};
        float taub[1] = {0.0F};
        float work[1] = {0.0F};

        sggrqf_(&m, &p, &n, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sggrqf_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 1.0F, "sggrqf_ workspace query returns positive size");
    }

    TEST_CASE("Scalar coupled factorization preserves magnitudes");
    {
        int m = 1;
        int p = 1;
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = 8;
        int info = -1;
        float a[1] = {2.0F};
        float taua[1] = {0.0F};
        float b[1] = {3.0F};
        float taub[1] = {0.0F};
        float work[8] = {0.0F};

        sggrqf_(&m, &p, &n, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sggrqf_ factors 1x1 pair");
        ASSERT_EQ_FLT(fabsf(a[0]), 2.0F, 1.0e-6F, "sggrqf_ preserves |A(1,1)|");
        ASSERT_EQ_FLT(fabsf(b[0]), 3.0F, 1.0e-6F, "sggrqf_ preserves |B(1,1)|");
    }
}

int main(void) {
    srand(42);
    test_sggrqf_basic();
    print_test_summary("sggrqf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}