/* Focused tests for slascl_ */
#include "../test_common.h"

extern void slascl_(char *type, int *kl, int *ku, float *cfrom, float *cto, int *m, int *n, float *a, int *lda,
                    int *info);

static void test_slascl_basic(void) {
    TEST_SUITE("slascl_ basic");

    TEST_CASE("General matrix scales every element");
    {
        char type = 'G';
        int kl = 0;
        int ku = 0;
        float cfrom = 2.0F;
        float cto = 6.0F;
        int m = 2;
        int n = 2;
        int lda = 2;
        int info = -1;
        float a[4] = {1.0F, 2.0F, 3.0F, 4.0F};

        slascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "general info");
        ASSERT_EQ_FLT(a[0], 3.0F, 1.0e-6F, "general a[0]");
        ASSERT_EQ_FLT(a[1], 6.0F, 1.0e-6F, "general a[1]");
        ASSERT_EQ_FLT(a[2], 9.0F, 1.0e-6F, "general a[2]");
        ASSERT_EQ_FLT(a[3], 12.0F, 1.0e-6F, "general a[3]");
    }

    TEST_CASE("Upper triangular scales only stored upper entries");
    {
        char type = 'U';
        int kl = 0;
        int ku = 0;
        float cfrom = 2.0F;
        float cto = 6.0F;
        int m = 2;
        int n = 2;
        int lda = 2;
        int info = -1;
        float a[4] = {1.0F, 2.0F, 3.0F, 4.0F};

        slascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "upper info");
        ASSERT_EQ_FLT(a[0], 3.0F, 1.0e-6F, "upper a11");
        ASSERT_EQ_FLT(a[1], 2.0F, 1.0e-6F, "upper a21 untouched");
        ASSERT_EQ_FLT(a[2], 9.0F, 1.0e-6F, "upper a12");
        ASSERT_EQ_FLT(a[3], 12.0F, 1.0e-6F, "upper a22");
    }

    TEST_CASE("Lower symmetric band storage scales only active band entries");
    {
        char type = 'B';
        int kl = 1;
        int ku = 1;
        float cfrom = 2.0F;
        float cto = 6.0F;
        int m = 4;
        int n = 4;
        int lda = 2;
        int info = -1;
        float a[8] = {1.0F, 10.0F, 2.0F, 20.0F, 3.0F, 30.0F, 4.0F, 40.0F};

        slascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "band info");
        ASSERT_EQ_FLT(a[0], 3.0F, 1.0e-6F, "band col0 diag");
        ASSERT_EQ_FLT(a[1], 30.0F, 1.0e-6F, "band col0 subdiag");
        ASSERT_EQ_FLT(a[6], 12.0F, 1.0e-6F, "band col3 diag");
        ASSERT_EQ_FLT(a[7], 40.0F, 1.0e-6F, "band col3 unused entry untouched");
    }

    TEST_CASE("Zero cfrom reports LAPACK argument error");
    {
        char type = 'G';
        int kl = 0;
        int ku = 0;
        float cfrom = 0.0F;
        float cto = 6.0F;
        int m = 1;
        int n = 1;
        int lda = 1;
        int info = 0;
        float a[1] = {5.0F};

        slascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, -4, "zero cfrom info");
        ASSERT_EQ_FLT(a[0], 5.0F, 1.0e-6F, "zero cfrom leaves data unchanged");
    }

    TEST_CASE("Quick return with zero rows leaves data unchanged");
    {
        char type = 'G';
        int kl = 0;
        int ku = 0;
        float cfrom = 2.0F;
        float cto = 6.0F;
        int m = 0;
        int n = 2;
        int lda = 1;
        int info = -1;
        float a[2] = {7.0F, 9.0F};

        slascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "quick return info");
        ASSERT_EQ_FLT(a[0], 7.0F, 1.0e-6F, "quick return a[0]");
        ASSERT_EQ_FLT(a[1], 9.0F, 1.0e-6F, "quick return a[1]");
    }
}

int main(void) {
    srand(42);
    test_slascl_basic();
    print_test_summary("slascl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
