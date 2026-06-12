/* Deterministic tests for ztr2sy_. */
#include "../test_common.h"

extern void ztr2sy_(char *uplo, char *diag, int *n, double _Complex *a, int *lda, double _Complex *b, int *ldb);

static double _Complex make_zc(double real_part, double imag_part) {
    return __builtin_complex(real_part, imag_part);
}

static void test_ztr2sy_basic(void) {
    TEST_SUITE("ztr2sy_ basic");

    TEST_CASE("Copies upper triangle symmetrically without conjugation");
    {
        char uplo = 'U';
        char diag = 'N';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        double _Complex a[4] = {make_zc(1.0, 2.0), make_zc(9.0, 9.0), make_zc(3.0, -4.0), make_zc(5.0, 6.0)};
        double _Complex b[4] = {0.0, 0.0, 0.0, 0.0};

        ztr2sy_(&uplo, &diag, &n, a, &lda, b, &ldb);

        ASSERT_EQ_DBL(__real__ b[0], 1.0, 1.0E-12, "ztr2sy upper (0,0) real");
        ASSERT_EQ_DBL(__imag__ b[0], 2.0, 1.0E-12, "ztr2sy upper (0,0) imag");
        ASSERT_EQ_DBL(__real__ b[1], 3.0, 1.0E-12, "ztr2sy upper mirrored lower real");
        ASSERT_EQ_DBL(__imag__ b[1], -4.0, 1.0E-12, "ztr2sy upper mirrored lower imag");
        ASSERT_EQ_DBL(__real__ b[2], 3.0, 1.0E-12, "ztr2sy upper stored upper real");
        ASSERT_EQ_DBL(__imag__ b[2], -4.0, 1.0E-12, "ztr2sy upper stored upper imag");
        ASSERT_EQ_DBL(__real__ b[3], 5.0, 1.0E-12, "ztr2sy upper (1,1) real");
        ASSERT_EQ_DBL(__imag__ b[3], 6.0, 1.0E-12, "ztr2sy upper (1,1) imag");
    }

    TEST_CASE("Unit diagonal overrides the complex diagonal entries");
    {
        char uplo = 'L';
        char diag = 'U';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        double _Complex a[4] = {make_zc(7.0, 1.0), make_zc(-2.0, 5.0), make_zc(8.0, 3.0), make_zc(9.0, -4.0)};
        double _Complex b[4] = {0.0, 0.0, 0.0, 0.0};

        ztr2sy_(&uplo, &diag, &n, a, &lda, b, &ldb);

        ASSERT_EQ_DBL(__real__ b[0], 1.0, 1.0E-12, "ztr2sy unit diag (0,0) real");
        ASSERT_EQ_DBL(__imag__ b[0], 0.0, 1.0E-12, "ztr2sy unit diag (0,0) imag");
        ASSERT_EQ_DBL(__real__ b[1], -2.0, 1.0E-12, "ztr2sy lower stored value real");
        ASSERT_EQ_DBL(__imag__ b[1], 5.0, 1.0E-12, "ztr2sy lower stored value imag");
        ASSERT_EQ_DBL(__real__ b[2], -2.0, 1.0E-12, "ztr2sy lower mirrored value real");
        ASSERT_EQ_DBL(__imag__ b[2], 5.0, 1.0E-12, "ztr2sy lower mirrored value imag");
        ASSERT_EQ_DBL(__real__ b[3], 1.0, 1.0E-12, "ztr2sy unit diag (1,1) real");
        ASSERT_EQ_DBL(__imag__ b[3], 0.0, 1.0E-12, "ztr2sy unit diag (1,1) imag");
    }
}

int main(void) {
    srand(42);
    test_ztr2sy_basic();
    print_test_summary("ztr2sy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
