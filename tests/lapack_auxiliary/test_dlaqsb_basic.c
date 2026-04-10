/* Focused tests for dlaqsb_ */
#include "../test_common.h"

extern void dlaqsb_(char *uplo, int *n, int *kd, double *ab, int *ldab, double *s, double *scond, double *amax,
                    char *equed);

static void test_dlaqsb_basic(void) {
    TEST_SUITE("dlaqsb_ basic");

    TEST_CASE("Upper-band storage scales in place");
    {
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        int ldab = 2;
        double ab[6] = {0.0, 1.0, 7.0, 2.0, 11.0, 3.0};
        double s[3] = {2.0, 3.0, 5.0};
        double scond = 0.05;
        double amax = 11.0;
        char equed = '?';

        dlaqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "dlaqsb upper equed");
        ASSERT_EQ_DBL(ab[1], 4.0, 1.0e-12, "dlaqsb upper a00");
        ASSERT_EQ_DBL(ab[2], 42.0, 1.0e-12, "dlaqsb upper a01");
        ASSERT_EQ_DBL(ab[3], 18.0, 1.0e-12, "dlaqsb upper a11");
        ASSERT_EQ_DBL(ab[4], 165.0, 1.0e-12, "dlaqsb upper a12");
        ASSERT_EQ_DBL(ab[5], 75.0, 1.0e-12, "dlaqsb upper a22");
    }

    TEST_CASE("Lower-band storage scales in place");
    {
        char uplo = 'L';
        int n = 3;
        int kd = 1;
        int ldab = 2;
        double ab[6] = {1.0, 7.0, 2.0, 11.0, 3.0, 0.0};
        double s[3] = {2.0, 3.0, 5.0};
        double scond = 0.05;
        double amax = 11.0;
        char equed = '?';

        dlaqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "dlaqsb lower equed");
        ASSERT_EQ_DBL(ab[0], 4.0, 1.0e-12, "dlaqsb lower a00");
        ASSERT_EQ_DBL(ab[1], 42.0, 1.0e-12, "dlaqsb lower a10");
        ASSERT_EQ_DBL(ab[2], 18.0, 1.0e-12, "dlaqsb lower a11");
        ASSERT_EQ_DBL(ab[3], 165.0, 1.0e-12, "dlaqsb lower a21");
        ASSERT_EQ_DBL(ab[4], 75.0, 1.0e-12, "dlaqsb lower a22");
    }

    TEST_CASE("No equilibration when scond and amax are in range");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        double ab[4] = {0.0, 1.0, 7.0, 2.0};
        double s[2] = {2.0, 3.0};
        double scond = 0.5;
        double amax = 7.0;
        char equed = '?';

        dlaqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "dlaqsb no-op equed");
        ASSERT_EQ_DBL(ab[1], 1.0, 1.0e-12, "dlaqsb no-op diag0");
        ASSERT_EQ_DBL(ab[2], 7.0, 1.0e-12, "dlaqsb no-op offdiag");
        ASSERT_EQ_DBL(ab[3], 2.0, 1.0e-12, "dlaqsb no-op diag1");
    }

    TEST_CASE("Amax outside safe range still equilibrates");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        double ab[4] = {0.0, 1.0, 7.0, 2.0};
        double s[2] = {2.0, 3.0};
        double scond = 1.0;
        double amax = 0.0;
        char equed = '?';

        dlaqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "dlaqsb amax equed");
        ASSERT_EQ_DBL(ab[1], 4.0, 1.0e-12, "dlaqsb amax diag0");
        ASSERT_EQ_DBL(ab[2], 42.0, 1.0e-12, "dlaqsb amax offdiag");
        ASSERT_EQ_DBL(ab[3], 18.0, 1.0e-12, "dlaqsb amax diag1");
    }

    TEST_CASE("Quick return leaves storage unchanged");
    {
        char uplo = 'U';
        int n = 0;
        int kd = 1;
        int ldab = 2;
        double ab[1] = {9.0};
        double s[1] = {2.0};
        double scond = 0.01;
        double amax = 9.0;
        char equed = '?';

        dlaqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "dlaqsb quick return equed");
        ASSERT_EQ_DBL(ab[0], 9.0, 1.0e-12, "dlaqsb quick return value");
    }
}

int main(void) {
    srand(42);
    test_dlaqsb_basic();
    print_test_summary("dlaqsb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
