/* Deterministic tests for ctgsy2_. */
#include "../test_common.h"

extern void ctgsy2_(char *trans, int *ijob, int *m, int *n, const float _Complex *a, int *lda, const float _Complex *b,
                    int *ldb, float _Complex *c, int *ldc, const float _Complex *d, int *ldd, const float _Complex *e,
                    int *lde, float _Complex *f, int *ldf, float *scale, float *rdsum, float *rdscal, int *iwork,
                    int *pq, int *info);

static void test_ctgsy2_basic(void) {
    TEST_SUITE("ctgsy2_ basic");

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
        int pq = 0;
        int info = 0;
        int iwork[1] = {0};
        float _Complex a[1] = {1.0F};
        float _Complex b[1] = {2.0F};
        float _Complex c[1] = {8.0F};
        float _Complex d[1] = {3.0F};
        float _Complex e[1] = {4.0F};
        float _Complex f[1] = {18.0F};
        float scale = -1.0F;
        float rdsum = -1.0F;
        float rdscal = -1.0F;

        ctgsy2_(&trans, &ijob, &m, &n, a, &lda, b, &ldb, c, &ldc, d, &ldd, e, &lde, f, &ldf, &scale, &rdsum, &rdscal,
                iwork, &pq, &info);
        ASSERT_EQ_INT(-3, info, "ctgsy2_ rejects negative m");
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
        int pq = -1;
        int info = -1;
        int iwork[1] = {0};
        float _Complex a[1] = {0.0F};
        float _Complex b[1] = {0.0F};
        float _Complex c[1] = {0.0F};
        float _Complex d[1] = {0.0F};
        float _Complex e[1] = {0.0F};
        float _Complex f[1] = {0.0F};
        float scale = -1.0F;
        float rdsum = -1.0F;
        float rdscal = -1.0F;

        ctgsy2_(&trans, &ijob, &m, &n, a, &lda, b, &ldb, c, &ldc, d, &ldd, e, &lde, f, &ldf, &scale, &rdsum, &rdscal,
                iwork, &pq, &info);
        ASSERT_EQ_INT(0, info, "ctgsy2_ accepts empty problem");
        ASSERT_EQ_FLT(1.0F, scale, 1.0e-6F, "ctgsy2_ returns scale=1 for empty problem");
        ASSERT_EQ_FLT(0.0F, rdsum, 1.0e-6F, "ctgsy2_ returns rdsum=0 for empty problem");
        ASSERT_EQ_FLT(1.0F, rdscal, 1.0e-6F, "ctgsy2_ returns rdscal=1 for empty problem");
        ASSERT_EQ_INT(0, pq, "ctgsy2_ returns pq=0 for empty problem");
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
        int pq = -1;
        int info = -1;
        int iwork[1] = {0};
        float _Complex a[1] = {1.0F};
        float _Complex b[1] = {2.0F};
        float _Complex c[1] = {8.0F};
        float _Complex d[1] = {3.0F};
        float _Complex e[1] = {4.0F};
        float _Complex f[1] = {18.0F};
        float scale = 0.0F;
        float rdsum = 0.0F;
        float rdscal = 0.0F;

        ctgsy2_(&trans, &ijob, &m, &n, a, &lda, b, &ldb, c, &ldc, d, &ldd, e, &lde, f, &ldf, &scale, &rdsum, &rdscal,
                iwork, &pq, &info);
        ASSERT_EQ_INT(0, info, "ctgsy2_ solves 1x1 system");
        ASSERT_EQ_FLT(1.0F, scale, 1.0e-6F, "ctgsy2_ returns scale=1 on success");
        ASSERT_EQ_FLT(2.0F, __real__ c[0], 1.0e-6F, "ctgsy2_ computes real part of R");
        ASSERT_EQ_FLT(0.0F, __imag__ c[0], 1.0e-6F, "ctgsy2_ keeps imaginary part of R at zero");
        ASSERT_EQ_FLT(3.0F, __real__ f[0], 1.0e-6F, "ctgsy2_ computes real part of L");
        ASSERT_EQ_FLT(0.0F, __imag__ f[0], 1.0e-6F, "ctgsy2_ keeps imaginary part of L at zero");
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
        int pq = -1;
        int info = -1;
        int iwork[1] = {0};
        float _Complex a[1] = {1.0F};
        float _Complex b[1] = {2.0F};
        float _Complex c[1] = {5.0F};
        float _Complex d[1] = {2.0F};
        float _Complex e[1] = {4.0F};
        float _Complex f[1] = {6.0F};
        float scale = 1.0F;
        float rdsum = 0.0F;
        float rdscal = 0.0F;

        ctgsy2_(&trans, &ijob, &m, &n, a, &lda, b, &ldb, c, &ldc, d, &ldd, e, &lde, f, &ldf, &scale, &rdsum, &rdscal,
                iwork, &pq, &info);
        ASSERT_EQ_INT(1, info, "ctgsy2_ reports singular coupled system");
        ASSERT_EQ_FLT(0.5F, scale, 1.0e-6F, "ctgsy2_ reduces scale on singular system");
    }
}

int main(void) {
    srand(42);
    test_ctgsy2_basic();
    print_test_summary("ctgsy2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
