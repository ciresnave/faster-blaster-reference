/* Test for dlaqhb_ - smoke test */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_dlaqhb_basic(void) {
    TEST_SUITE("dlaqhb_ basic");

    TEST_CASE("n=0 still sets scalar outputs to the default no-equilibration state");
    {
        char uplo = 'U';
        int n = 0;
        int kd = 9;
        double ab[1] = {7.0};
        int ldab = 1;
        double s[1] = {5.0};
        double scond = -1.0;
        double amax = -1.0;
        char equed = 'X';

        dlaqhb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_DBL(s[0], 5.0, 0.0, "dlaqhb_ n=0 preserves s storage");
        ASSERT_EQ_DBL(scond, 1.0, 0.0, "dlaqhb_ n=0 scond");
        ASSERT_EQ_DBL(amax, 0.0, 0.0, "dlaqhb_ n=0 amax");
        ASSERT_TRUE(equed == 'N', "dlaqhb_ n=0 equed");
    }

    TEST_CASE("valid input sets unit scaling and scans the full stored rectangle for amax");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 0;
        double ab[6] = {1.0, -2.0, 9.0, 3.0, -4.0, 5.0};
        int ldab = 3;
        double s[2] = {7.0, 8.0};
        double scond = -1.0;
        double amax = -1.0;
        char equed = 'X';

        dlaqhb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_DBL(s[0], 1.0, 0.0, "dlaqhb_ sets s[0]");
        ASSERT_EQ_DBL(s[1], 1.0, 0.0, "dlaqhb_ sets s[1]");
        ASSERT_EQ_DBL(scond, 1.0, 0.0, "dlaqhb_ valid scond");
        ASSERT_EQ_DBL(amax, 9.0, 0.0, "dlaqhb_ valid amax");
        ASSERT_TRUE(equed == 'N', "dlaqhb_ valid equed");
    }
}

int main(void) {
    srand(42);
    test_dlaqhb_basic();
    print_test_summary("dlaqhb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
