/* Tests for dlatb5_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlatb5_(char *path, int *imat, int *n, char *type, int *kl, int *ku, double *anorm, int *mode,
                    double *cndnum, char *dist);

static double expected_small_double(void) {
    return 0.25 * (DBL_MIN / DBL_EPSILON);
}

static void test_dlatb5_basic(void) {
    TEST_SUITE("dlatb5_ basic");

    TEST_CASE("Sets positive-definite diagonal defaults for IMAT=1");
    {
        char path[4] = "DPO";
        int imat = 1;
        int n = 4;
        char type = '?';
        int kl = -1;
        int ku = -1;
        double anorm = -1.0;
        int mode = -1;
        double cndnum = -1.0;
        char dist = '?';

        dlatb5_(path, &imat, &n, &type, &kl, &ku, &anorm, &mode, &cndnum, &dist);

        ASSERT_EQ_INT(type, 'P', "dlatb5 type for DPO");
        ASSERT_EQ_INT(kl, 0, "dlatb5 kl for IMAT=1");
        ASSERT_EQ_INT(ku, 0, "dlatb5 ku for IMAT=1");
        ASSERT_EQ_DBL(anorm, 1.0, 0.0, "dlatb5 anorm default");
        ASSERT_EQ_INT(mode, 3, "dlatb5 mode default");
        ASSERT_EQ_DBL(cndnum, 2.0, 0.0, "dlatb5 cndnum default");
        ASSERT_EQ_INT(dist, 'S', "dlatb5 dist default");
    }

    TEST_CASE("IMAT=3 selects MODE=2 and the fixed condition number");
    {
        char path[4] = "DSY";
        int imat = 3;
        int n = 4;
        char type = '?';
        int kl = -1;
        int ku = -1;
        double anorm = -1.0;
        int mode = -1;
        double cndnum = -1.0;
        char dist = '?';

        dlatb5_(path, &imat, &n, &type, &kl, &ku, &anorm, &mode, &cndnum, &dist);

        ASSERT_EQ_INT(type, 'S', "dlatb5 type for DSY");
        ASSERT_EQ_INT(kl, 3, "dlatb5 full bandwidth lower");
        ASSERT_EQ_INT(ku, 3, "dlatb5 full bandwidth upper");
        ASSERT_EQ_INT(mode, 2, "dlatb5 mode for IMAT=3");
        ASSERT_EQ_DBL(cndnum, 1.0e12, 0.0, "dlatb5 cndnum for IMAT=3");
        ASSERT_EQ_DBL(anorm, 1.0, 0.0, "dlatb5 anorm remains one");
    }

    TEST_CASE("IMAT=8 uses the scaled small norm and N<=1 forces CNDNUM=1");
    {
        char path[4] = "DSY";
        int imat = 8;
        int n = 1;
        char type = '?';
        int kl = -1;
        int ku = -1;
        double anorm = -1.0;
        int mode = -1;
        double cndnum = -1.0;
        char dist = '?';

        dlatb5_(path, &imat, &n, &type, &kl, &ku, &anorm, &mode, &cndnum, &dist);

        ASSERT_EQ_INT(type, 'S', "dlatb5 type preserved for N<=1");
        ASSERT_EQ_INT(kl, 0, "dlatb5 kl collapses for N=1");
        ASSERT_EQ_INT(ku, 0, "dlatb5 ku collapses for N=1");
        ASSERT_EQ_DBL(anorm, expected_small_double(), 0.0, "dlatb5 small anorm branch");
        ASSERT_EQ_INT(mode, 3, "dlatb5 mode stays default for IMAT=8");
        ASSERT_EQ_DBL(cndnum, 1.0, 0.0, "dlatb5 N<=1 forces unit cndnum");
        ASSERT_EQ_INT(dist, 'S', "dlatb5 dist remains symmetric random");
    }
}

int main(void) {
    srand(42);
    test_dlatb5_basic();
    print_test_summary("dlatb5_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
