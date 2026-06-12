/* Test for dlagy_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlagy_(const char *uplo, int *n, double *a, int *lda, int *kd, double *af, int *ldaf, int *ipiv, double *w, double *b, int *ldb, int *info);

static void test_dlagy_basic(void) {
    TEST_SUITE("dlagy_ basic");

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
        double a[1] = {1.0};
        double af[1] = {2.0};
        double w[1] = {3.0};
        double b[1] = {4.0};

        dlagy_(&uplo, &n, a, &lda, &kd, af, &ldaf, ipiv, w, b, &ldb, &info);
        ASSERT_EQ_INT(-2, info, "dlagy_ negative n info");

        n = 2;
        lda = 1;
        info = 0;
        dlagy_(&uplo, &n, a, &lda, &kd, af, &ldaf, ipiv, w, b, &ldb, &info);
        ASSERT_EQ_INT(-4, info, "dlagy_ short lda info");

        lda = 2;
        ldaf = 1;
        info = 0;
        dlagy_(&uplo, &n, a, &lda, &kd, af, &ldaf, ipiv, w, b, &ldb, &info);
        ASSERT_EQ_INT(-7, info, "dlagy_ short ldaf info");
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
        double a[1] = {1.0};
        double af[1] = {2.0};
        double w[1] = {3.0};
        double b[1] = {4.0};

        dlagy_(&uplo, &n, a, &lda, &kd, af, &ldaf, ipiv, w, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "dlagy_ n=0 info");
        ASSERT_EQ_DBL(af[0], 2.0, 0.0, "dlagy_ n=0 preserves AF");
        ASSERT_EQ_INT(55, ipiv[0], "dlagy_ n=0 preserves ipiv");
        ASSERT_EQ_DBL(w[0], 3.0, 0.0, "dlagy_ n=0 preserves W");
        ASSERT_EQ_DBL(b[0], 4.0, 0.0, "dlagy_ n=0 preserves B");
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
        double a[4] = {1.0, 2.0, 3.0, 4.0};
        double af[4] = {9.0, 9.0, 9.0, 9.0};
        double w[2] = {7.0, 8.0};
        double b[2] = {5.0, 6.0};

        dlagy_(&uplo, &n, a, &lda, &kd, af, &ldaf, ipiv, w, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "dlagy_ valid info");
        ASSERT_EQ_DBL(af[0], 1.0, 0.0, "dlagy_ copies AF(0,0)");
        ASSERT_EQ_DBL(af[1], 2.0, 0.0, "dlagy_ copies AF(1,0)");
        ASSERT_EQ_DBL(af[2], 3.0, 0.0, "dlagy_ copies AF(0,1)");
        ASSERT_EQ_DBL(af[3], 4.0, 0.0, "dlagy_ copies AF(1,1)");
        ASSERT_EQ_INT(1, ipiv[0], "dlagy_ initializes ipiv[0]");
        ASSERT_EQ_INT(2, ipiv[1], "dlagy_ initializes ipiv[1]");
        ASSERT_EQ_DBL(w[0], 7.0, 0.0, "dlagy_ leaves W unchanged");
        ASSERT_EQ_DBL(b[0], 5.0, 0.0, "dlagy_ leaves B unchanged");
    }
}

int main(void) {
    srand(42);
    test_dlagy_basic();
    print_test_summary("dlagy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
