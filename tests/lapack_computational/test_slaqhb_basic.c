/* Test for slaqhb_ - smoke test */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_slaqhb_basic(void) {
    TEST_SUITE("slaqhb_ basic");

    TEST_CASE("n=0 still sets scalar outputs to the default no-equilibration state");
    {
        char uplo = 'U';
        int n = 0;
        int kd = 9;
        float ab[1] = {7.0F};
        int ldab = 1;
        float s[1] = {5.0F};
        float scond = -1.0F;
        float amax = -1.0F;
        char equed = 'X';

        slaqhb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_FLT(s[0], 5.0F, 0.0F, "slaqhb_ n=0 preserves s storage");
        ASSERT_EQ_FLT(scond, 1.0F, 0.0F, "slaqhb_ n=0 scond");
        ASSERT_EQ_FLT(amax, 0.0F, 0.0F, "slaqhb_ n=0 amax");
        ASSERT_TRUE(equed == 'N', "slaqhb_ n=0 equed");
    }

    TEST_CASE("valid input sets unit scaling and scans the full stored rectangle for amax");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 0;
        float ab[6] = {1.0F, -2.0F, 9.0F, 3.0F, -4.0F, 5.0F};
        int ldab = 3;
        float s[2] = {7.0F, 8.0F};
        float scond = -1.0F;
        float amax = -1.0F;
        char equed = 'X';

        slaqhb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_FLT(s[0], 1.0F, 0.0F, "slaqhb_ sets s[0]");
        ASSERT_EQ_FLT(s[1], 1.0F, 0.0F, "slaqhb_ sets s[1]");
        ASSERT_EQ_FLT(scond, 1.0F, 0.0F, "slaqhb_ valid scond");
        ASSERT_EQ_FLT(amax, 9.0F, 0.0F, "slaqhb_ valid amax");
        ASSERT_TRUE(equed == 'N', "slaqhb_ valid equed");
    }
}

int main(void) {
    srand(42);
    test_slaqhb_basic();
    print_test_summary("slaqhb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
