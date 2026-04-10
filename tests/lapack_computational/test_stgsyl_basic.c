/* Deterministic tests for stgsyl_. */
#include "../test_common.h"

extern void stgsyl_(char *trans, int *ijob, int *m, int *n, const float *a, int *lda, const float *b, int *ldb,
                    float *c, int *ldc, const float *d, int *ldd, const float *e, int *lde, float *f, int *ldf,
                    float *scale, float *dif, float *work, int *lwork, int *iwork, int *info);

static void test_stgsyl_basic(void) {
    TEST_SUITE("stgsyl_ basic");

    TEST_CASE("Rejects negative m");
    {
        char trans = 'N';
        int ijob = 0;
        int m = -1;
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldc = 1;
        int ldd = 1;
        int lde = 1;
        int ldf = 1;
        int lwork = 1;
        int info = 0;
        int iwork[1] = {0};
        float a[1] = {1.0F};
        float b[1] = {2.0F};
        float c[1] = {8.0F};
        float d[1] = {3.0F};
        float e[1] = {4.0F};
        float f[1] = {18.0F};
        float work[1] = {0.0F};
        float scale = -1.0F;
        float dif = -1.0F;

        stgsyl_(&trans, &ijob, &m, &n, a, &lda, b, &ldb, c, &ldc, d, &ldd, e, &lde, f, &ldf, &scale, &dif, work, &lwork,
                iwork, &info);
        ASSERT_EQ_INT(-3, info, "stgsyl_ rejects negative m");
    }

    TEST_CASE("Returns defaults for empty problem");
    {
        char trans = 'N';
        int ijob = 0;
        int m = 0;
        int n = 0;
        int lda = 1;
        int ldb = 1;
        int ldc = 1;
        int ldd = 1;
        int lde = 1;
        int ldf = 1;
        int lwork = 1;
        int info = -1;
        int iwork[1] = {0};
        float a[1] = {0.0F};
        float b[1] = {0.0F};
        float c[1] = {0.0F};
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float f[1] = {0.0F};
        float work[1] = {0.0F};
        float scale = -1.0F;
        float dif = -1.0F;

        stgsyl_(&trans, &ijob, &m, &n, a, &lda, b, &ldb, c, &ldc, d, &ldd, e, &lde, f, &ldf, &scale, &dif, work, &lwork,
                iwork, &info);
        ASSERT_EQ_INT(0, info, "stgsyl_ accepts empty problem");
        ASSERT_EQ_FLT(1.0F, scale, 1.0e-6F, "stgsyl_ returns scale=1 for empty problem");
        ASSERT_EQ_FLT(0.0F, dif, 1.0e-6F, "stgsyl_ returns dif=0 for empty problem");
    }

    TEST_CASE("Solves 1x1 coupled system");
    {
        char trans = 'N';
        int ijob = 0;
        int m = 1;
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldc = 1;
        int ldd = 1;
        int lde = 1;
        int ldf = 1;
        int lwork = 1;
        int info = -1;
        int iwork[1] = {0};
        float a[1] = {1.0F};
        float b[1] = {2.0F};
        float c[1] = {8.0F};
        float d[1] = {3.0F};
        float e[1] = {4.0F};
        float f[1] = {18.0F};
        float work[1] = {0.0F};
        float scale = 0.0F;
        float dif = 1.0F;

        stgsyl_(&trans, &ijob, &m, &n, a, &lda, b, &ldb, c, &ldc, d, &ldd, e, &lde, f, &ldf, &scale, &dif, work, &lwork,
                iwork, &info);
        ASSERT_EQ_INT(0, info, "stgsyl_ solves 1x1 system");
        ASSERT_EQ_FLT(1.0F, scale, 1.0e-6F, "stgsyl_ returns scale=1 on success");
        ASSERT_EQ_FLT(0.0F, dif, 1.0e-6F, "stgsyl_ leaves dif at zero");
        ASSERT_EQ_FLT(2.0F, c[0], 1.0e-6F, "stgsyl_ computes R");
        ASSERT_EQ_FLT(3.0F, f[0], 1.0e-6F, "stgsyl_ computes L");
    }

    TEST_CASE("Reports singular 1x1 system");
    {
        char trans = 'N';
        int ijob = 0;
        int m = 1;
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldc = 1;
        int ldd = 1;
        int lde = 1;
        int ldf = 1;
        int lwork = 1;
        int info = -1;
        int iwork[1] = {0};
        float a[1] = {1.0F};
        float b[1] = {2.0F};
        float c[1] = {5.0F};
        float d[1] = {2.0F};
        float e[1] = {4.0F};
        float f[1] = {6.0F};
        float work[1] = {0.0F};
        float scale = 1.0F;
        float dif = 0.0F;

        stgsyl_(&trans, &ijob, &m, &n, a, &lda, b, &ldb, c, &ldc, d, &ldd, e, &lde, f, &ldf, &scale, &dif, work, &lwork,
                iwork, &info);
        ASSERT_EQ_INT(1, info, "stgsyl_ reports singular coupled system");
        ASSERT_EQ_FLT(0.5F, scale, 1.0e-6F, "stgsyl_ reduces scale on singular system");
        ASSERT_EQ_FLT(0.0F, dif, 1.0e-6F, "stgsyl_ keeps dif at zero on singular system");
    }
}

int main(void) {
    srand(42);
    test_stgsyl_basic();
    print_test_summary("stgsyl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
