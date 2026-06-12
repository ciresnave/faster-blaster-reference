/* Tests for slatb4_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slatb4_(char *path, int *imat, int *m, int *n, char *type, int *kl, int *ku, float *anorm, int *mode,
                    float *cndnum, char *dist);

static float expected_badc2_float(void) {
    return 0.1F / FLT_EPSILON;
}

static float expected_small_float(void) {
    return 0.25F * (FLT_MIN / FLT_EPSILON);
}

static void test_slatb4_basic(void) {
    TEST_SUITE("slatb4_ basic");

    TEST_CASE("QR path sets upper-band general matrix defaults");
    {
        char path[4] = "SQR";
        int imat = 2;
        int m = 3;
        int n = 5;
        char type = '?';
        int kl = -1;
        int ku = -1;
        float anorm = -1.0F;
        int mode = -1;
        float cndnum = -1.0F;
        char dist = '?';

        slatb4_(path, &imat, &m, &n, &type, &kl, &ku, &anorm, &mode, &cndnum, &dist);

        ASSERT_EQ_INT(type, 'N', "slatb4 QR type");
        ASSERT_EQ_INT(kl, 0, "slatb4 QR kl");
        ASSERT_EQ_INT(ku, 4, "slatb4 QR ku");
        ASSERT_EQ_FLT(anorm, 1.0F, 0.0F, "slatb4 QR anorm");
        ASSERT_EQ_INT(mode, 3, "slatb4 QR mode");
        ASSERT_EQ_FLT(cndnum, 2.0F, 0.0F, "slatb4 QR cndnum");
        ASSERT_EQ_INT(dist, 'S', "slatb4 QR dist");
    }

    TEST_CASE("QK path IMAT=17 uses the bad condition number and MODE=2");
    {
        char path[4] = "SQK";
        int imat = 17;
        int m = 3;
        int n = 4;
        char type = '?';
        int kl = -1;
        int ku = -1;
        float anorm = -1.0F;
        int mode = -1;
        float cndnum = -1.0F;
        char dist = '?';

        slatb4_(path, &imat, &m, &n, &type, &kl, &ku, &anorm, &mode, &cndnum, &dist);

        ASSERT_EQ_INT(type, 'N', "slatb4 QK type");
        ASSERT_EQ_INT(kl, 2, "slatb4 QK kl");
        ASSERT_EQ_INT(ku, 3, "slatb4 QK ku");
        ASSERT_EQ_FLT(anorm, 1.0F, 0.0F, "slatb4 QK anorm");
        ASSERT_EQ_INT(mode, 2, "slatb4 QK mode");
        ASSERT_EQ_FLT(cndnum, expected_badc2_float(), 0.0F, "slatb4 QK cndnum");
        ASSERT_EQ_INT(dist, 'S', "slatb4 QK dist");
    }

    TEST_CASE("Negative TR IMAT selects lower triangular bandwidth");
    {
        char path[4] = "STR";
        int imat = -2;
        int m = 4;
        int n = 4;
        char type = '?';
        int kl = -1;
        int ku = -1;
        float anorm = -1.0F;
        int mode = -1;
        float cndnum = -1.0F;
        char dist = '?';

        slatb4_(path, &imat, &m, &n, &type, &kl, &ku, &anorm, &mode, &cndnum, &dist);

        ASSERT_EQ_INT(type, 'N', "slatb4 TR type");
        ASSERT_EQ_INT(kl, 3, "slatb4 TR lower bandwidth");
        ASSERT_EQ_INT(ku, 0, "slatb4 TR upper bandwidth");
        ASSERT_EQ_FLT(anorm, 1.0F, 0.0F, "slatb4 TR anorm");
        ASSERT_EQ_INT(mode, 3, "slatb4 TR mode");
        ASSERT_EQ_FLT(cndnum, 2.0F, 0.0F, "slatb4 TR cndnum");
    }

    TEST_CASE("GE IMAT=10 uses small norm and N<=1 forces unit cndnum");
    {
        char path[4] = "SGE";
        int imat = 10;
        int m = 2;
        int n = 1;
        char type = '?';
        int kl = -1;
        int ku = -1;
        float anorm = -1.0F;
        int mode = -1;
        float cndnum = -1.0F;
        char dist = '?';

        slatb4_(path, &imat, &m, &n, &type, &kl, &ku, &anorm, &mode, &cndnum, &dist);

        ASSERT_EQ_INT(type, 'N', "slatb4 GE type");
        ASSERT_EQ_INT(kl, 1, "slatb4 GE kl");
        ASSERT_EQ_INT(ku, 0, "slatb4 GE ku");
        ASSERT_EQ_FLT(anorm, expected_small_float(), 0.0F, "slatb4 GE small anorm");
        ASSERT_EQ_INT(mode, 3, "slatb4 GE mode");
        ASSERT_EQ_FLT(cndnum, 1.0F, 0.0F, "slatb4 GE N<=1 cndnum");
        ASSERT_EQ_INT(dist, 'S', "slatb4 GE dist");
    }
}

int main(void) {
    srand(42);
    test_slatb4_basic();
    print_test_summary("slatb4_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
