/* Tests for slatb5_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slatb5_(char *path, int *imat, int *n, char *type, int *kl, int *ku, float *anorm, int *mode, float *cndnum,
                    char *dist);

static float expected_small_float(void) {
    return 0.25F * (FLT_MIN / FLT_EPSILON);
}

static void test_slatb5_basic(void) {
    TEST_SUITE("slatb5_ basic");

    TEST_CASE("Sets positive-definite diagonal defaults for IMAT=1");
    {
        char path[4] = "SPO";
        int imat = 1;
        int n = 4;
        char type = '?';
        int kl = -1;
        int ku = -1;
        float anorm = -1.0F;
        int mode = -1;
        float cndnum = -1.0F;
        char dist = '?';

        slatb5_(path, &imat, &n, &type, &kl, &ku, &anorm, &mode, &cndnum, &dist);

        ASSERT_EQ_INT(type, 'P', "slatb5 type for SPO");
        ASSERT_EQ_INT(kl, 0, "slatb5 kl for IMAT=1");
        ASSERT_EQ_INT(ku, 0, "slatb5 ku for IMAT=1");
        ASSERT_EQ_FLT(anorm, 1.0F, 0.0F, "slatb5 anorm default");
        ASSERT_EQ_INT(mode, 3, "slatb5 mode default");
        ASSERT_EQ_FLT(cndnum, 2.0F, 0.0F, "slatb5 cndnum default");
        ASSERT_EQ_INT(dist, 'S', "slatb5 dist default");
    }

    TEST_CASE("IMAT=3 selects MODE=2 and the fixed condition number");
    {
        char path[4] = "SSY";
        int imat = 3;
        int n = 4;
        char type = '?';
        int kl = -1;
        int ku = -1;
        float anorm = -1.0F;
        int mode = -1;
        float cndnum = -1.0F;
        char dist = '?';

        slatb5_(path, &imat, &n, &type, &kl, &ku, &anorm, &mode, &cndnum, &dist);

        ASSERT_EQ_INT(type, 'S', "slatb5 type for SSY");
        ASSERT_EQ_INT(kl, 3, "slatb5 full bandwidth lower");
        ASSERT_EQ_INT(ku, 3, "slatb5 full bandwidth upper");
        ASSERT_EQ_INT(mode, 2, "slatb5 mode for IMAT=3");
        ASSERT_EQ_FLT(cndnum, 1.0e4F, 0.0F, "slatb5 cndnum for IMAT=3");
        ASSERT_EQ_FLT(anorm, 1.0F, 0.0F, "slatb5 anorm remains one");
    }

    TEST_CASE("IMAT=8 uses the scaled small norm and N<=1 forces CNDNUM=1");
    {
        char path[4] = "SSY";
        int imat = 8;
        int n = 1;
        char type = '?';
        int kl = -1;
        int ku = -1;
        float anorm = -1.0F;
        int mode = -1;
        float cndnum = -1.0F;
        char dist = '?';

        slatb5_(path, &imat, &n, &type, &kl, &ku, &anorm, &mode, &cndnum, &dist);

        ASSERT_EQ_INT(type, 'S', "slatb5 type preserved for N<=1");
        ASSERT_EQ_INT(kl, 0, "slatb5 kl collapses for N=1");
        ASSERT_EQ_INT(ku, 0, "slatb5 ku collapses for N=1");
        ASSERT_EQ_FLT(anorm, expected_small_float(), 0.0F, "slatb5 small anorm branch");
        ASSERT_EQ_INT(mode, 3, "slatb5 mode stays default for IMAT=8");
        ASSERT_EQ_FLT(cndnum, 1.0F, 0.0F, "slatb5 N<=1 forces unit cndnum");
        ASSERT_EQ_INT(dist, 'S', "slatb5 dist remains symmetric random");
    }
}

int main(void) {
    srand(42);
    test_slatb5_basic();
    print_test_summary("slatb5_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
