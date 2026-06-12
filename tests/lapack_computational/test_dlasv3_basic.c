/* Test for dlasv3_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlasv3_(double *f, double *g, double *h, double *sv1, double *sv2, double *ssmin, double *ssmax, double *snr, double *thr, int *info);

static void test_dlasv3_basic(void) {
    TEST_SUITE("dlasv3_ basic");

    TEST_CASE("zero matrix returns zero singular values and identity rotation");
    {
        double f = 0.0;
        double g = 0.0;
        double h = 0.0;
        double sv1 = -1.0;
        double sv2 = -1.0;
        double ssmin = -1.0;
        double ssmax = -1.0;
        double snr = -1.0;
        double thr = -1.0;
        int info = -1;

        dlasv3_(&f, &g, &h, &sv1, &sv2, &ssmin, &ssmax, &snr, &thr, &info);

        ASSERT_EQ_INT(0, info, "dlasv3_ zero matrix info");
        ASSERT_EQ_DBL(sv1, 0.0, 0.0, "dlasv3_ zero matrix sv1");
        ASSERT_EQ_DBL(sv2, 0.0, 0.0, "dlasv3_ zero matrix sv2");
        ASSERT_EQ_DBL(ssmin, 0.0, 0.0, "dlasv3_ zero matrix ssmin");
        ASSERT_EQ_DBL(ssmax, 0.0, 0.0, "dlasv3_ zero matrix ssmax");
        ASSERT_EQ_DBL(snr, 1.0, 0.0, "dlasv3_ zero matrix snr");
        ASSERT_EQ_DBL(thr, 0.0, 0.0, "dlasv3_ zero matrix thr");
    }

    TEST_CASE("diagonal case returns the two absolute diagonal values");
    {
        double f = 3.0;
        double g = 4.0;
        double h = 0.0;
        double sv1 = -1.0;
        double sv2 = -1.0;
        double ssmin = -1.0;
        double ssmax = -1.0;
        double snr = -1.0;
        double thr = -1.0;
        int info = -1;

        dlasv3_(&f, &g, &h, &sv1, &sv2, &ssmin, &ssmax, &snr, &thr, &info);

        ASSERT_EQ_INT(0, info, "dlasv3_ diagonal case info");
        ASSERT_EQ_DBL(ssmax, 4.0, 1.0E-12, "dlasv3_ diagonal case ssmax");
        ASSERT_EQ_DBL(ssmin, 3.0, 1.0E-12, "dlasv3_ diagonal case ssmin");
        ASSERT_EQ_DBL(sv1, 4.0, 1.0E-12, "dlasv3_ diagonal case sv1");
        ASSERT_EQ_DBL(sv2, 3.0, 1.0E-12, "dlasv3_ diagonal case sv2");
        ASSERT_EQ_DBL(snr, 1.0, 0.0, "dlasv3_ diagonal case snr");
        ASSERT_EQ_DBL(thr, 0.0, 0.0, "dlasv3_ diagonal case thr");
    }

    TEST_CASE("off-diagonal case computes a nontrivial rotation and singular values");
    {
        double f = 3.0;
        double g = 0.0;
        double h = 4.0;
        double sv1 = -1.0;
        double sv2 = -1.0;
        double ssmin = -1.0;
        double ssmax = -1.0;
        double snr = -1.0;
        double thr = -1.0;
        int info = -1;

        dlasv3_(&f, &g, &h, &sv1, &sv2, &ssmin, &ssmax, &snr, &thr, &info);

        ASSERT_EQ_INT(0, info, "dlasv3_ off-diagonal case info");
        ASSERT_EQ_DBL(ssmax, 5.0, 1.0E-12, "dlasv3_ off-diagonal case ssmax");
        ASSERT_EQ_DBL(ssmin, 0.0, 1.0E-12, "dlasv3_ off-diagonal case ssmin");
        ASSERT_EQ_DBL(sv1, 5.0, 1.0E-12, "dlasv3_ off-diagonal case sv1");
        ASSERT_EQ_DBL(sv2, 0.0, 1.0E-12, "dlasv3_ off-diagonal case sv2");
        ASSERT_EQ_DBL(snr, 1.0, 1.0E-12, "dlasv3_ off-diagonal case snr");
        ASSERT_EQ_DBL(thr, -0.9272952180016122, 1.0E-12, "dlasv3_ off-diagonal case thr");
    }
}

int main(void) {
    srand(42);
    test_dlasv3_basic();
    print_test_summary("dlasv3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
