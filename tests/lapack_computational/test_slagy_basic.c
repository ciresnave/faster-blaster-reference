/* Test for slagy_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slagy_(const char *uplo, int *n, float *a, int *lda, int *kd, float *af, int *ldaf, int *ipiv, float *w, float *b, int *ldb, int *info);

static void test_slagy_basic(void) {
    TEST_SUITE("slagy_ basic");

    TEST_CASE("invalid sizes report the documented argument indices");
    {
        char uplo = 'U';
        int n = -1;
        int lda = 1;
        int kd = 0;
        int ldaf = 1;
        int ipiv[1] = {0};
        int ldb = 1;
        int info = 0;
        float a[1] = {1.0F};
        float af[1] = {2.0F};
        float w[1] = {3.0F};
        float b[1] = {4.0F};

        slagy_(&uplo, &n, a, &lda, &kd, af, &ldaf, ipiv, w, b, &ldb, &info);
        ASSERT_EQ_INT(-2, info, "slagy_ negative n info");

        n = 2;
        lda = 1;
        info = 0;
        slagy_(&uplo, &n, a, &lda, &kd, af, &ldaf, ipiv, w, b, &ldb, &info);
        ASSERT_EQ_INT(-4, info, "slagy_ short lda info");

        lda = 2;
        ldaf = 1;
        info = 0;
        slagy_(&uplo, &n, a, &lda, &kd, af, &ldaf, ipiv, w, b, &ldb, &info);
        ASSERT_EQ_INT(-7, info, "slagy_ short ldaf info");
    }

    TEST_CASE("n=0 quick return preserves output buffers");
    {
        char uplo = 'L';
        int n = 0;
        int lda = 1;
        int kd = 9;
        int ldaf = 1;
        int ipiv[1] = {55};
        int ldb = 1;
        int info = -1;
        float a[1] = {1.0F};
        float af[1] = {2.0F};
        float w[1] = {3.0F};
        float b[1] = {4.0F};

        slagy_(&uplo, &n, a, &lda, &kd, af, &ldaf, ipiv, w, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "slagy_ n=0 info");
        ASSERT_EQ_FLT(af[0], 2.0F, 0.0F, "slagy_ n=0 preserves AF");
        ASSERT_EQ_INT(55, ipiv[0], "slagy_ n=0 preserves ipiv");
        ASSERT_EQ_FLT(w[0], 3.0F, 0.0F, "slagy_ n=0 preserves W");
        ASSERT_EQ_FLT(b[0], 4.0F, 0.0F, "slagy_ n=0 preserves B");
    }

    TEST_CASE("valid input copies A into AF and initializes pivot indices");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int kd = 1;
        int ldaf = 2;
        int ipiv[2] = {-1, -1};
        int ldb = 2;
        int info = -1;
        float a[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float af[4] = {9.0F, 9.0F, 9.0F, 9.0F};
        float w[2] = {7.0F, 8.0F};
        float b[2] = {5.0F, 6.0F};

        slagy_(&uplo, &n, a, &lda, &kd, af, &ldaf, ipiv, w, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "slagy_ valid info");
        ASSERT_EQ_FLT(af[0], 1.0F, 0.0F, "slagy_ copies AF(0,0)");
        ASSERT_EQ_FLT(af[1], 2.0F, 0.0F, "slagy_ copies AF(1,0)");
        ASSERT_EQ_FLT(af[2], 3.0F, 0.0F, "slagy_ copies AF(0,1)");
        ASSERT_EQ_FLT(af[3], 4.0F, 0.0F, "slagy_ copies AF(1,1)");
        ASSERT_EQ_INT(1, ipiv[0], "slagy_ initializes ipiv[0]");
        ASSERT_EQ_INT(2, ipiv[1], "slagy_ initializes ipiv[1]");
        ASSERT_EQ_FLT(w[0], 7.0F, 0.0F, "slagy_ leaves W unchanged");
        ASSERT_EQ_FLT(b[0], 5.0F, 0.0F, "slagy_ leaves B unchanged");
    }
}

int main(void) {
    srand(42);
    test_slagy_basic();
    print_test_summary("slagy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
