/* Focused tests for dlaqsp_ */
#include "../test_common.h"

extern void dlaqsp_(char *uplo, int *n, double *ap, double *s, double *scond, double *amax, char *equed);

static void test_dlaqsp_basic(void) {
    TEST_SUITE("dlaqsp_ basic");

    TEST_CASE("Upper packed storage scales in place");
    {
        char uplo = 'U';
        int n = 3;
        double ap[6] = {1.0, 7.0, 2.0, 11.0, 13.0, 3.0};
        double s[3] = {2.0, 3.0, 5.0};
        double scond = 0.05;
        double amax = 13.0;
        char equed = '?';

        dlaqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "dlaqsp upper equed");
        ASSERT_EQ_DBL(ap[0], 4.0, 1.0e-12, "dlaqsp upper a00");
        ASSERT_EQ_DBL(ap[1], 42.0, 1.0e-12, "dlaqsp upper a01");
        ASSERT_EQ_DBL(ap[2], 18.0, 1.0e-12, "dlaqsp upper a11");
        ASSERT_EQ_DBL(ap[3], 110.0, 1.0e-12, "dlaqsp upper a02");
        ASSERT_EQ_DBL(ap[4], 195.0, 1.0e-12, "dlaqsp upper a12");
        ASSERT_EQ_DBL(ap[5], 75.0, 1.0e-12, "dlaqsp upper a22");
    }

    TEST_CASE("Lower packed storage scales in place");
    {
        char uplo = 'L';
        int n = 3;
        double ap[6] = {1.0, 7.0, 11.0, 2.0, 13.0, 3.0};
        double s[3] = {2.0, 3.0, 5.0};
        double scond = 0.05;
        double amax = 13.0;
        char equed = '?';

        dlaqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "dlaqsp lower equed");
        ASSERT_EQ_DBL(ap[0], 4.0, 1.0e-12, "dlaqsp lower a00");
        ASSERT_EQ_DBL(ap[1], 42.0, 1.0e-12, "dlaqsp lower a10");
        ASSERT_EQ_DBL(ap[2], 110.0, 1.0e-12, "dlaqsp lower a20");
        ASSERT_EQ_DBL(ap[3], 18.0, 1.0e-12, "dlaqsp lower a11");
        ASSERT_EQ_DBL(ap[4], 195.0, 1.0e-12, "dlaqsp lower a21");
        ASSERT_EQ_DBL(ap[5], 75.0, 1.0e-12, "dlaqsp lower a22");
    }

    TEST_CASE("No equilibration when scond and amax are in range");
    {
        char uplo = 'U';
        int n = 2;
        double ap[3] = {1.0, 7.0, 2.0};
        double s[2] = {2.0, 3.0};
        double scond = 0.5;
        double amax = 7.0;
        char equed = '?';

        dlaqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "dlaqsp no-op equed");
        ASSERT_EQ_DBL(ap[1], 7.0, 1.0e-12, "dlaqsp no-op offdiag");
    }

    TEST_CASE("Amax outside safe range still equilibrates");
    {
        char uplo = 'U';
        int n = 2;
        double ap[3] = {1.0, 7.0, 2.0};
        double s[2] = {2.0, 3.0};
        double scond = 1.0;
        double amax = 0.0;
        char equed = '?';

        dlaqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "dlaqsp amax equed");
        ASSERT_EQ_DBL(ap[1], 42.0, 1.0e-12, "dlaqsp amax offdiag");
    }

    TEST_CASE("Quick return leaves storage unchanged");
    {
        char uplo = 'U';
        int n = 0;
        double ap[1] = {9.0};
        double s[1] = {2.0};
        double scond = 0.01;
        double amax = 9.0;
        char equed = '?';

        dlaqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "dlaqsp quick return equed");
        ASSERT_EQ_DBL(ap[0], 9.0, 1.0e-12, "dlaqsp quick return value");
    }
}

int main(void) {
    srand(42);
    test_dlaqsp_basic();
    print_test_summary("dlaqsp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
