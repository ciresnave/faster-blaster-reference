/* Focused tests for clascl_ */
#include "../test_common.h"

extern void clascl_(char *type, int *kl, int *ku, float *cfrom, float *cto, int *m, int *n, float _Complex *a, int *lda,
                    int *info);

static float _Complex mkc(float real_part, float imag_part) {
    float _Complex value = 0.0F;
    __real__(value) = real_part;
    __imag__(value) = imag_part;
    return value;
}

static void test_clascl_basic(void) {
    TEST_SUITE("clascl_ basic");

    TEST_CASE("General matrix scales complex entries by a real factor");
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
        float _Complex a[4] = {mkc(1.0F, 2.0F), mkc(3.0F, 4.0F), mkc(5.0F, 6.0F), mkc(7.0F, 8.0F)};

        clascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "general info");
        ASSERT_EQ_FLT(__real__(a[0]), 3.0F, 1.0e-6F, "general a[0] real");
        ASSERT_EQ_FLT(__imag__(a[0]), 6.0F, 1.0e-6F, "general a[0] imag");
        ASSERT_EQ_FLT(__real__(a[3]), 21.0F, 1.0e-6F, "general a[3] real");
        ASSERT_EQ_FLT(__imag__(a[3]), 24.0F, 1.0e-6F, "general a[3] imag");
    }

    TEST_CASE("Upper triangular scales only upper complex entries");
    {
        char type = 'U';
        int kl = 0;
        int ku = 0;
        float cfrom = 1.0F;
        float cto = 2.0F;
        int m = 2;
        int n = 2;
        int lda = 2;
        int info = -1;
        float _Complex a[4] = {mkc(1.0F, 1.0F), mkc(2.0F, 2.0F), mkc(3.0F, 3.0F), mkc(4.0F, 4.0F)};

        clascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "upper info");
        ASSERT_EQ_FLT(__real__(a[0]), 2.0F, 1.0e-6F, "upper a11 real");
        ASSERT_EQ_FLT(__imag__(a[0]), 2.0F, 1.0e-6F, "upper a11 imag");
        ASSERT_EQ_FLT(__real__(a[1]), 2.0F, 1.0e-6F, "upper a21 untouched real");
        ASSERT_EQ_FLT(__imag__(a[1]), 2.0F, 1.0e-6F, "upper a21 untouched imag");
        ASSERT_EQ_FLT(__real__(a[2]), 6.0F, 1.0e-6F, "upper a12 real");
        ASSERT_EQ_FLT(__imag__(a[2]), 6.0F, 1.0e-6F, "upper a12 imag");
        ASSERT_EQ_FLT(__real__(a[3]), 8.0F, 1.0e-6F, "upper a22 real");
        ASSERT_EQ_FLT(__imag__(a[3]), 8.0F, 1.0e-6F, "upper a22 imag");
    }

    TEST_CASE("Zero cfrom reports LAPACK argument error");
    {
        char type = 'G';
        int kl = 0;
        int ku = 0;
        float cfrom = 0.0F;
        float cto = 2.0F;
        int m = 1;
        int n = 1;
        int lda = 1;
        int info = 0;
        float _Complex a[1] = {mkc(5.0F, -1.0F)};

        clascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, -4, "zero cfrom info");
        ASSERT_EQ_FLT(__real__(a[0]), 5.0F, 1.0e-6F, "zero cfrom leaves real unchanged");
        ASSERT_EQ_FLT(__imag__(a[0]), -1.0F, 1.0e-6F, "zero cfrom leaves imag unchanged");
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
        float _Complex a[2] = {mkc(7.0F, 1.0F), mkc(9.0F, -2.0F)};

        clascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "quick return info");
        ASSERT_EQ_FLT(__real__(a[0]), 7.0F, 1.0e-6F, "quick return a[0] real");
        ASSERT_EQ_FLT(__imag__(a[1]), -2.0F, 1.0e-6F, "quick return a[1] imag");
    }
}

int main(void) {
    srand(42);
    test_clascl_basic();
    print_test_summary("clascl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
