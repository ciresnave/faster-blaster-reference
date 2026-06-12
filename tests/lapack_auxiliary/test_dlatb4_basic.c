/* Tests for dlatb4_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlatb4_(char *path, int *imat, int *m, int *n, char *type, int *kl, int *ku, double *anorm, int *mode,
                    double *cndnum, char *dist);

static double expected_badc2_double(void) {
    return 0.1 / DBL_EPSILON;
}

static double expected_small_double(void) {
    return 0.25 * (DBL_MIN / DBL_EPSILON);
}

static void test_dlatb4_basic(void) {
    TEST_SUITE("dlatb4_ basic");

    TEST_CASE("QR path sets upper-band general matrix defaults");
    {
        char path[4] = "DQR";
        int imat = 2;
        int m = 3;
        int n = 5;
        char type = '?';
        int kl = -1;
        int ku = -1;
        double anorm = -1.0;
        int mode = -1;
        double cndnum = -1.0;
        char dist = '?';

        dlatb4_(path, &imat, &m, &n, &type, &kl, &ku, &anorm, &mode, &cndnum, &dist);

        ASSERT_EQ_INT(type, 'N', "dlatb4 QR type");
        ASSERT_EQ_INT(kl, 0, "dlatb4 QR kl");
        ASSERT_EQ_INT(ku, 4, "dlatb4 QR ku");
        ASSERT_EQ_DBL(anorm, 1.0, 0.0, "dlatb4 QR anorm");
        ASSERT_EQ_INT(mode, 3, "dlatb4 QR mode");
        ASSERT_EQ_DBL(cndnum, 2.0, 0.0, "dlatb4 QR cndnum");
        ASSERT_EQ_INT(dist, 'S', "dlatb4 QR dist");
    }

    TEST_CASE("QK path IMAT=17 uses the bad condition number and MODE=2");
    {
        char path[4] = "DQK";
        int imat = 17;
        int m = 3;
        int n = 4;
        char type = '?';
        int kl = -1;
        int ku = -1;
        double anorm = -1.0;
        int mode = -1;
        double cndnum = -1.0;
        char dist = '?';

        dlatb4_(path, &imat, &m, &n, &type, &kl, &ku, &anorm, &mode, &cndnum, &dist);

        ASSERT_EQ_INT(type, 'N', "dlatb4 QK type");
        ASSERT_EQ_INT(kl, 2, "dlatb4 QK kl");
        ASSERT_EQ_INT(ku, 3, "dlatb4 QK ku");
        ASSERT_EQ_DBL(anorm, 1.0, 0.0, "dlatb4 QK anorm");
        ASSERT_EQ_INT(mode, 2, "dlatb4 QK mode");
        ASSERT_EQ_DBL(cndnum, expected_badc2_double(), 0.0, "dlatb4 QK cndnum");
        ASSERT_EQ_INT(dist, 'S', "dlatb4 QK dist");
    }

    TEST_CASE("Negative TR IMAT selects lower triangular bandwidth");
    {
        char path[4] = "DTR";
        int imat = -2;
        int m = 4;
        int n = 4;
        char type = '?';
        int kl = -1;
        int ku = -1;
        double anorm = -1.0;
        int mode = -1;
        double cndnum = -1.0;
        char dist = '?';

        dlatb4_(path, &imat, &m, &n, &type, &kl, &ku, &anorm, &mode, &cndnum, &dist);

        ASSERT_EQ_INT(type, 'N', "dlatb4 TR type");
        ASSERT_EQ_INT(kl, 3, "dlatb4 TR lower bandwidth");
        ASSERT_EQ_INT(ku, 0, "dlatb4 TR upper bandwidth");
        ASSERT_EQ_DBL(anorm, 1.0, 0.0, "dlatb4 TR anorm");
        ASSERT_EQ_INT(mode, 3, "dlatb4 TR mode");
        ASSERT_EQ_DBL(cndnum, 2.0, 0.0, "dlatb4 TR cndnum");
    }

    TEST_CASE("GE IMAT=10 uses small norm and N<=1 forces unit cndnum");
    {
        char path[4] = "DGE";
        int imat = 10;
        int m = 2;
        int n = 1;
        char type = '?';
        int kl = -1;
        int ku = -1;
        double anorm = -1.0;
        int mode = -1;
        double cndnum = -1.0;
        char dist = '?';

        dlatb4_(path, &imat, &m, &n, &type, &kl, &ku, &anorm, &mode, &cndnum, &dist);

        ASSERT_EQ_INT(type, 'N', "dlatb4 GE type");
        ASSERT_EQ_INT(kl, 1, "dlatb4 GE kl");
        ASSERT_EQ_INT(ku, 0, "dlatb4 GE ku");
        ASSERT_EQ_DBL(anorm, expected_small_double(), 0.0, "dlatb4 GE small anorm");
        ASSERT_EQ_INT(mode, 3, "dlatb4 GE mode");
        ASSERT_EQ_DBL(cndnum, 1.0, 0.0, "dlatb4 GE N<=1 cndnum");
        ASSERT_EQ_INT(dist, 'S', "dlatb4 GE dist");
    }
}

int main(void) {
    srand(42);
    test_dlatb4_basic();
    print_test_summary("dlatb4_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
