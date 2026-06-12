/* Deterministic tests for ctr2sy_. */
#include "../test_common.h"

extern void ctr2sy_(char *uplo, char *diag, int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb);

static float _Complex make_cf(float real_part, float imag_part) {
    return __builtin_complex(real_part, imag_part);
}

static void test_ctr2sy_basic(void) {
    TEST_SUITE("ctr2sy_ basic");

    TEST_CASE("Copies upper triangle symmetrically without conjugation");
    {
        char uplo = 'U';
        char diag = 'N';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        float _Complex a[4] = {make_cf(1.0F, 2.0F), make_cf(9.0F, 9.0F), make_cf(3.0F, -4.0F), make_cf(5.0F, 6.0F)};
        float _Complex b[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        ctr2sy_(&uplo, &diag, &n, a, &lda, b, &ldb);

        ASSERT_EQ_FLT(__real__ b[0], 1.0F, 1.0E-6F, "ctr2sy upper (0,0) real");
        ASSERT_EQ_FLT(__imag__ b[0], 2.0F, 1.0E-6F, "ctr2sy upper (0,0) imag");
        ASSERT_EQ_FLT(__real__ b[1], 3.0F, 1.0E-6F, "ctr2sy upper mirrored lower real");
        ASSERT_EQ_FLT(__imag__ b[1], -4.0F, 1.0E-6F, "ctr2sy upper mirrored lower imag");
        ASSERT_EQ_FLT(__real__ b[2], 3.0F, 1.0E-6F, "ctr2sy upper stored upper real");
        ASSERT_EQ_FLT(__imag__ b[2], -4.0F, 1.0E-6F, "ctr2sy upper stored upper imag");
        ASSERT_EQ_FLT(__real__ b[3], 5.0F, 1.0E-6F, "ctr2sy upper (1,1) real");
        ASSERT_EQ_FLT(__imag__ b[3], 6.0F, 1.0E-6F, "ctr2sy upper (1,1) imag");
    }

    TEST_CASE("Unit diagonal overrides the complex diagonal entries");
    {
        char uplo = 'L';
        char diag = 'U';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        float _Complex a[4] = {make_cf(7.0F, 1.0F), make_cf(-2.0F, 5.0F), make_cf(8.0F, 3.0F), make_cf(9.0F, -4.0F)};
        float _Complex b[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        ctr2sy_(&uplo, &diag, &n, a, &lda, b, &ldb);

        ASSERT_EQ_FLT(__real__ b[0], 1.0F, 1.0E-6F, "ctr2sy unit diag (0,0) real");
        ASSERT_EQ_FLT(__imag__ b[0], 0.0F, 1.0E-6F, "ctr2sy unit diag (0,0) imag");
        ASSERT_EQ_FLT(__real__ b[1], -2.0F, 1.0E-6F, "ctr2sy lower stored value real");
        ASSERT_EQ_FLT(__imag__ b[1], 5.0F, 1.0E-6F, "ctr2sy lower stored value imag");
        ASSERT_EQ_FLT(__real__ b[2], -2.0F, 1.0E-6F, "ctr2sy lower mirrored value real");
        ASSERT_EQ_FLT(__imag__ b[2], 5.0F, 1.0E-6F, "ctr2sy lower mirrored value imag");
        ASSERT_EQ_FLT(__real__ b[3], 1.0F, 1.0E-6F, "ctr2sy unit diag (1,1) real");
        ASSERT_EQ_FLT(__imag__ b[3], 0.0F, 1.0E-6F, "ctr2sy unit diag (1,1) imag");
    }
}

int main(void) {
    srand(42);
    test_ctr2sy_basic();
    print_test_summary("ctr2sy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
