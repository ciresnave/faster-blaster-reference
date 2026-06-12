/* Deterministic tests for claqhb_. */
#include "../test_common.h"
#include <blas_reference.h>

static void assert_complexf_eq(float _Complex actual, float expected_real, float expected_imag, float tol,
                               const char *label) {
    ASSERT_EQ_FLT(__real__ actual, expected_real, tol, label);
    ASSERT_EQ_FLT(__imag__ actual, expected_imag, tol, label);
}

static void test_claqhb_basic(void) {
    TEST_SUITE("claqhb_ basic");

    TEST_CASE("well-scaled matrix is left unchanged");
    {
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        int ldab = 3;
        float _Complex ab[6] = {csetf(9.0F, 9.0F), csetf(2.0F, 1.0F),  csetf(-1.0F, 2.0F),
                                csetf(1.0F, 7.0F), csetf(2.0F, -6.0F), csetf(-3.0F, 4.0F)};
        float s[3] = {2.0F, 3.0F, 5.0F};
        float scond = 0.5F;
        float amax = 1.0F;
        char equed = '?';

        claqhb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT(equed, 'N', "claqhb_ no-scale equed");
        assert_complexf_eq(ab[0], 9.0F, 9.0F, 0.0F, "claqhb_ no-scale ab[0]");
        assert_complexf_eq(ab[1], 2.0F, 1.0F, 0.0F, "claqhb_ no-scale ab[1]");
        assert_complexf_eq(ab[2], -1.0F, 2.0F, 0.0F, "claqhb_ no-scale ab[2]");
        assert_complexf_eq(ab[3], 1.0F, 7.0F, 0.0F, "claqhb_ no-scale ab[3]");
        assert_complexf_eq(ab[4], 2.0F, -6.0F, 0.0F, "claqhb_ no-scale ab[4]");
        assert_complexf_eq(ab[5], -3.0F, 4.0F, 0.0F, "claqhb_ no-scale ab[5]");
    }

    TEST_CASE("upper-band storage is scaled and diagonal is made real");
    {
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        int ldab = 3;
        float _Complex ab[6] = {csetf(99.0F, 77.0F), csetf(2.0F, 1.0F),  csetf(-1.0F, 2.0F),
                                csetf(1.0F, 7.0F),   csetf(2.0F, -6.0F), csetf(-3.0F, 4.0F)};
        float s[3] = {2.0F, 3.0F, 5.0F};
        float scond = 0.05F;
        float amax = 1.0F;
        char equed = '?';

        claqhb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT(equed, 'Y', "claqhb_ upper equed");
        assert_complexf_eq(ab[0], 99.0F, 77.0F, 0.0F, "claqhb_ upper unused slot");
        assert_complexf_eq(ab[1], 12.0F, 6.0F, 1.0e-6F, "claqhb_ upper A01");
        assert_complexf_eq(ab[2], -15.0F, 30.0F, 1.0e-6F, "claqhb_ upper A12");
        assert_complexf_eq(ab[3], 4.0F, 0.0F, 1.0e-6F, "claqhb_ upper A00");
        assert_complexf_eq(ab[4], 18.0F, 0.0F, 1.0e-6F, "claqhb_ upper A11");
        assert_complexf_eq(ab[5], -75.0F, 0.0F, 1.0e-6F, "claqhb_ upper A22");
    }

    TEST_CASE("lower-band storage is scaled and diagonal is made real");
    {
        char uplo = 'L';
        int n = 3;
        int kd = 1;
        int ldab = 3;
        float _Complex ab[6] = {csetf(1.0F, 7.0F), csetf(2.0F, -6.0F), csetf(-3.0F, 4.0F),
                                csetf(2.0F, 1.0F), csetf(-1.0F, 2.0F), csetf(99.0F, 77.0F)};
        float s[3] = {2.0F, 3.0F, 5.0F};
        float scond = 0.05F;
        float amax = 1.0F;
        char equed = '?';

        claqhb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT(equed, 'Y', "claqhb_ lower equed");
        assert_complexf_eq(ab[0], 4.0F, 0.0F, 1.0e-6F, "claqhb_ lower A00");
        assert_complexf_eq(ab[1], 18.0F, 0.0F, 1.0e-6F, "claqhb_ lower A11");
        assert_complexf_eq(ab[2], -75.0F, 0.0F, 1.0e-6F, "claqhb_ lower A22");
        assert_complexf_eq(ab[3], 12.0F, 6.0F, 1.0e-6F, "claqhb_ lower A10");
        assert_complexf_eq(ab[4], -15.0F, 30.0F, 1.0e-6F, "claqhb_ lower A21");
        assert_complexf_eq(ab[5], 99.0F, 77.0F, 0.0F, "claqhb_ lower unused slot");
    }
}

int main(void) {
    srand(42);
    test_claqhb_basic();
    print_test_summary("claqhb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
