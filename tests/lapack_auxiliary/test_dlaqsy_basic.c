/* Focused tests for dlaqsy_ */
#include "../test_common.h"

extern void dlaqsy_(char *uplo, int *n, double *a, int *lda, double *s, double *scond, double *amax, char *equed);

static void test_dlaqsy_basic(void) {
    TEST_SUITE("dlaqsy_ basic");

    TEST_CASE("Upper storage scales only the stored triangle");
    {
        char uplo = 'U';
        int n = 3;
        int lda = 3;
        double a[9] = {1.0, -9.0, -8.0, 7.0, 2.0, -7.0, 11.0, 13.0, 3.0};
        double s[3] = {2.0, 3.0, 5.0};
        double scond = 0.05;
        double amax = 13.0;
        char equed = '?';

        dlaqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "dlaqsy upper equed");
        ASSERT_EQ_DBL(a[0], 4.0, 1.0e-12, "dlaqsy upper a00");
        ASSERT_EQ_DBL(a[3], 42.0, 1.0e-12, "dlaqsy upper a01");
        ASSERT_EQ_DBL(a[4], 18.0, 1.0e-12, "dlaqsy upper a11");
        ASSERT_EQ_DBL(a[6], 110.0, 1.0e-12, "dlaqsy upper a02");
        ASSERT_EQ_DBL(a[7], 195.0, 1.0e-12, "dlaqsy upper a12");
        ASSERT_EQ_DBL(a[8], 75.0, 1.0e-12, "dlaqsy upper a22");
        ASSERT_EQ_DBL(a[1], -9.0, 1.0e-12, "dlaqsy upper leaves lower entry");
    }

    TEST_CASE("Lower storage scales only the stored triangle");
    {
        char uplo = 'L';
        int n = 3;
        int lda = 3;
        double a[9] = {1.0, 7.0, 11.0, -9.0, 2.0, 13.0, -8.0, -7.0, 3.0};
        double s[3] = {2.0, 3.0, 5.0};
        double scond = 0.05;
        double amax = 13.0;
        char equed = '?';

        dlaqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "dlaqsy lower equed");
        ASSERT_EQ_DBL(a[0], 4.0, 1.0e-12, "dlaqsy lower a00");
        ASSERT_EQ_DBL(a[1], 42.0, 1.0e-12, "dlaqsy lower a10");
        ASSERT_EQ_DBL(a[2], 110.0, 1.0e-12, "dlaqsy lower a20");
        ASSERT_EQ_DBL(a[4], 18.0, 1.0e-12, "dlaqsy lower a11");
        ASSERT_EQ_DBL(a[5], 195.0, 1.0e-12, "dlaqsy lower a21");
        ASSERT_EQ_DBL(a[8], 75.0, 1.0e-12, "dlaqsy lower a22");
        ASSERT_EQ_DBL(a[3], -9.0, 1.0e-12, "dlaqsy lower leaves upper entry");
    }

    TEST_CASE("No equilibration when scond and amax are in range");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        double a[4] = {1.0, -3.0, 7.0, 2.0};
        double s[2] = {2.0, 3.0};
        double scond = 0.5;
        double amax = 7.0;
        char equed = '?';

        dlaqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "dlaqsy no-op equed");
        ASSERT_EQ_DBL(a[2], 7.0, 1.0e-12, "dlaqsy no-op value");
    }

    TEST_CASE("Amax outside safe range still equilibrates");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        double a[4] = {1.0, -3.0, 7.0, 2.0};
        double s[2] = {2.0, 3.0};
        double scond = 1.0;
        double amax = 0.0;
        char equed = '?';

        dlaqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "dlaqsy amax equed");
        ASSERT_EQ_DBL(a[2], 42.0, 1.0e-12, "dlaqsy amax value");
    }

    TEST_CASE("Quick return leaves matrix unchanged");
    {
        char uplo = 'U';
        int n = 0;
        int lda = 1;
        double a[1] = {9.0};
        double s[1] = {2.0};
        double scond = 0.01;
        double amax = 9.0;
        char equed = '?';

        dlaqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "dlaqsy quick return equed");
        ASSERT_EQ_DBL(a[0], 9.0, 1.0e-12, "dlaqsy quick return value");
    }
}

int main(void) {
    srand(42);
    test_dlaqsy_basic();
    print_test_summary("dlaqsy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
