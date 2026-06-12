/* Deterministic tests for zlaqhb_. */
#include "../test_common.h"
#include <blas_reference.h>

static void assert_complex_eq(double _Complex actual, double expected_real, double expected_imag, double tol,
                              const char *label) {
    ASSERT_EQ_DBL(__real__ actual, expected_real, tol, label);
    ASSERT_EQ_DBL(__imag__ actual, expected_imag, tol, label);
}

static void test_zlaqhb_basic(void) {
    TEST_SUITE("zlaqhb_ basic");

    TEST_CASE("well-scaled matrix is left unchanged");
    {
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        int ldab = 3;
        double _Complex ab[6] = {cset(9.0, 9.0), cset(2.0, 1.0),  cset(-1.0, 2.0),
                                 cset(1.0, 7.0), cset(2.0, -6.0), cset(-3.0, 4.0)};
        double s[3] = {2.0, 3.0, 5.0};
        double scond = 0.5;
        double amax = 1.0;
        char equed = '?';

        zlaqhb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT(equed, 'N', "zlaqhb_ no-scale equed");
        assert_complex_eq(ab[0], 9.0, 9.0, 0.0, "zlaqhb_ no-scale ab[0]");
        assert_complex_eq(ab[1], 2.0, 1.0, 0.0, "zlaqhb_ no-scale ab[1]");
        assert_complex_eq(ab[2], -1.0, 2.0, 0.0, "zlaqhb_ no-scale ab[2]");
        assert_complex_eq(ab[3], 1.0, 7.0, 0.0, "zlaqhb_ no-scale ab[3]");
        assert_complex_eq(ab[4], 2.0, -6.0, 0.0, "zlaqhb_ no-scale ab[4]");
        assert_complex_eq(ab[5], -3.0, 4.0, 0.0, "zlaqhb_ no-scale ab[5]");
    }

    TEST_CASE("upper-band storage is scaled and diagonal is made real");
    {
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        int ldab = 3;
        double _Complex ab[6] = {cset(99.0, 77.0), cset(2.0, 1.0),  cset(-1.0, 2.0),
                                 cset(1.0, 7.0),   cset(2.0, -6.0), cset(-3.0, 4.0)};
        double s[3] = {2.0, 3.0, 5.0};
        double scond = 0.05;
        double amax = 1.0;
        char equed = '?';

        zlaqhb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT(equed, 'Y', "zlaqhb_ upper equed");
        assert_complex_eq(ab[0], 99.0, 77.0, 0.0, "zlaqhb_ upper unused slot");
        assert_complex_eq(ab[1], 12.0, 6.0, 1.0e-12, "zlaqhb_ upper A01");
        assert_complex_eq(ab[2], -15.0, 30.0, 1.0e-12, "zlaqhb_ upper A12");
        assert_complex_eq(ab[3], 4.0, 0.0, 1.0e-12, "zlaqhb_ upper A00");
        assert_complex_eq(ab[4], 18.0, 0.0, 1.0e-12, "zlaqhb_ upper A11");
        assert_complex_eq(ab[5], -75.0, 0.0, 1.0e-12, "zlaqhb_ upper A22");
    }

    TEST_CASE("lower-band storage is scaled and diagonal is made real");
    {
        char uplo = 'L';
        int n = 3;
        int kd = 1;
        int ldab = 3;
        double _Complex ab[6] = {cset(1.0, 7.0), cset(2.0, -6.0), cset(-3.0, 4.0),
                                 cset(2.0, 1.0), cset(-1.0, 2.0), cset(99.0, 77.0)};
        double s[3] = {2.0, 3.0, 5.0};
        double scond = 0.05;
        double amax = 1.0;
        char equed = '?';

        zlaqhb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT(equed, 'Y', "zlaqhb_ lower equed");
        assert_complex_eq(ab[0], 4.0, 0.0, 1.0e-12, "zlaqhb_ lower A00");
        assert_complex_eq(ab[1], 18.0, 0.0, 1.0e-12, "zlaqhb_ lower A11");
        assert_complex_eq(ab[2], -75.0, 0.0, 1.0e-12, "zlaqhb_ lower A22");
        assert_complex_eq(ab[3], 12.0, 6.0, 1.0e-12, "zlaqhb_ lower A10");
        assert_complex_eq(ab[4], -15.0, 30.0, 1.0e-12, "zlaqhb_ lower A21");
        assert_complex_eq(ab[5], 99.0, 77.0, 0.0, "zlaqhb_ lower unused slot");
    }
}

int main(void) {
    srand(42);
    test_zlaqhb_basic();
    print_test_summary("zlaqhb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
