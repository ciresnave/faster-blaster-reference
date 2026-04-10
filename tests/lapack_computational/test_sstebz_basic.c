/* Tests for sstebz_ */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void sstebz_(const char *range, const char *order, const int *n, const float *vl, const float *vu, const int *il, const int *iu, const float *abstol, const float *d, const float *e, int *m, int *nsplit, float *w, int *iblock, int *isplit, float *work, int *iwork, int *info);

static void assert_spectrum_float(const float *actual, const float *expected, int count, float tol, const char *label) {
    char message[128];

    for (int i = 0; i < count; i++) {
        snprintf(message, sizeof(message), "%s eigenvalue %d", label, i);
        ASSERT_EQ_FLT(actual[i], expected[i], tol, message);
    }
}

static void assert_int_values(const int *actual, const int *expected, int count, const char *label) {
    char message[128];

    for (int i = 0; i < count; i++) {
        snprintf(message, sizeof(message), "%s value %d", label, i);
        ASSERT_EQ_INT(actual[i], expected[i], message);
    }
}

static void test_sstebz_basic(void) {
    TEST_SUITE("sstebz_ basic");

    TEST_CASE("Negative n returns argument error");
    {
        const char range = 'A';
        const char order = 'E';
        const int n = -1;
        const float vl = 0.0F;
        const float vu = 0.0F;
        const int il = 1;
        const int iu = 1;
        const float abstol = 0.0F;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        int m = 7;
        int nsplit = 7;
        float w[1] = {0.0F};
        int iblock[1] = {0};
        int isplit[1] = {0};
        float work[4] = {0.0F};
        int iwork[4] = {0};
        int info = 0;

        sstebz_(&range, &order, &n, &vl, &vu, &il, &iu, &abstol, d, e, &m, &nsplit, w, iblock, isplit, work, iwork,
                &info);
        ASSERT_EQ_INT(info, -3, "sstebz_ rejects negative n");
    }

    TEST_CASE("Invalid range returns argument error");
    {
        const char range = 'N';
        const char order = 'E';
        const int n = 1;
        const float vl = 0.0F;
        const float vu = 0.0F;
        const int il = 1;
        const int iu = 1;
        const float abstol = 0.0F;
        float d[1] = {2.0F};
        float e[1] = {0.0F};
        int m = 0;
        int nsplit = 0;
        float w[1] = {0.0F};
        int iblock[1] = {0};
        int isplit[1] = {0};
        float work[4] = {0.0F};
        int iwork[4] = {0};
        int info = 0;

        sstebz_(&range, &order, &n, &vl, &vu, &il, &iu, &abstol, d, e, &m, &nsplit, w, iblock, isplit, work, iwork,
                &info);
        ASSERT_EQ_INT(info, -1, "sstebz_ rejects invalid range");
    }

    TEST_CASE("n=0 quick return leaves empty result");
    {
        const char range = 'A';
        const char order = 'E';
        const int n = 0;
        const float vl = 0.0F;
        const float vu = 0.0F;
        const int il = 1;
        const int iu = 1;
        const float abstol = 0.0F;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        int m = 3;
        int nsplit = 4;
        float w[1] = {0.0F};
        int iblock[1] = {0};
        int isplit[1] = {0};
        float work[4] = {0.0F};
        int iwork[4] = {0};
        int info = 0;

        sstebz_(&range, &order, &n, &vl, &vu, &il, &iu, &abstol, d, e, &m, &nsplit, w, iblock, isplit, work, iwork,
                &info);
        ASSERT_EQ_INT(info, 0, "sstebz_ n=0 info");
        ASSERT_EQ_INT(m, 0, "sstebz_ n=0 eigenvalue count");
        ASSERT_EQ_INT(nsplit, 0, "sstebz_ n=0 split count");
    }

    TEST_CASE("All eigenvalues are returned in ascending order");
    {
        const char range = 'A';
        const char order = 'E';
        const int n = 2;
        const float vl = 0.0F;
        const float vu = 0.0F;
        const int il = 1;
        const int iu = 2;
        const float abstol = 0.0F;
        float d[2] = {2.0F, 3.0F};
        float e[1] = {1.0F};
        int m = 0;
        int nsplit = 0;
        float w[2] = {0.0F, 0.0F};
        int iblock[2] = {0, 0};
        int isplit[2] = {0, 0};
        float work[8] = {0.0F};
        int iwork[8] = {0};
        int info = 0;
        const float root5 = sqrtf(5.0F);
        const float expected[2] = {0.5F * (5.0F - root5), 0.5F * (5.0F + root5)};
        const int expected_blocks[2] = {1, 1};

        sstebz_(&range, &order, &n, &vl, &vu, &il, &iu, &abstol, d, e, &m, &nsplit, w, iblock, isplit, work, iwork,
                &info);
        ASSERT_EQ_INT(info, 0, "sstebz_ full range info");
        ASSERT_EQ_INT(m, 2, "sstebz_ full range count");
        ASSERT_EQ_INT(nsplit, 1, "sstebz_ full range split count");
        ASSERT_EQ_INT(isplit[0], 2, "sstebz_ full range split index");
        assert_spectrum_float(w, expected, 2, 1.0E-4F, "sstebz_ full range");
        assert_int_values(iblock, expected_blocks, 2, "sstebz_ full range block");
    }

    TEST_CASE("Interval selection returns only eigenvalues inside (vl, vu]");
    {
        const char range = 'V';
        const char order = 'E';
        const int n = 3;
        const float vl = 1.0F;
        const float vu = 3.0F;
        const int il = 1;
        const int iu = 3;
        const float abstol = 0.0F;
        float d[3] = {2.0F, 2.0F, 2.0F};
        float e[2] = {1.0F, 1.0F};
        int m = 0;
        int nsplit = 0;
        float w[3] = {0.0F, 0.0F, 0.0F};
        int iblock[3] = {0, 0, 0};
        int isplit[3] = {0, 0, 0};
        float work[12] = {0.0F};
        int iwork[12] = {0};
        int info = 0;

        sstebz_(&range, &order, &n, &vl, &vu, &il, &iu, &abstol, d, e, &m, &nsplit, w, iblock, isplit, work, iwork,
                &info);
        ASSERT_EQ_INT(info, 0, "sstebz_ interval info");
        ASSERT_EQ_INT(m, 1, "sstebz_ interval count");
        ASSERT_EQ_FLT(w[0], 2.0F, 1.0E-4F, "sstebz_ interval eigenvalue");
        ASSERT_EQ_INT(iblock[0], 1, "sstebz_ interval block");
    }

    TEST_CASE("Index selection returns the requested global slice");
    {
        const char range = 'I';
        const char order = 'E';
        const int n = 4;
        const float vl = 0.0F;
        const float vu = 0.0F;
        const int il = 2;
        const int iu = 3;
        const float abstol = 0.0F;
        float d[4] = {4.0F, 1.0F, 3.0F, 2.0F};
        float e[3] = {0.0F, 0.0F, 0.0F};
        int m = 0;
        int nsplit = 0;
        float w[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int iblock[4] = {0, 0, 0, 0};
        int isplit[4] = {0, 0, 0, 0};
        float work[16] = {0.0F};
        int iwork[16] = {0};
        int info = 0;
        const float expected[2] = {2.0F, 3.0F};
        const int expected_splits[4] = {1, 2, 3, 4};

        sstebz_(&range, &order, &n, &vl, &vu, &il, &iu, &abstol, d, e, &m, &nsplit, w, iblock, isplit, work, iwork,
                &info);
        ASSERT_EQ_INT(info, 0, "sstebz_ index info");
        ASSERT_EQ_INT(m, 2, "sstebz_ index count");
        ASSERT_EQ_INT(nsplit, 4, "sstebz_ index split count");
        assert_spectrum_float(w, expected, 2, 1.0E-5F, "sstebz_ index");
        assert_int_values(isplit, expected_splits, 4, "sstebz_ index split");
    }

    TEST_CASE("Block ordering groups split blocks before sorting globally");
    {
        const char range = 'A';
        const char order = 'B';
        const int n = 4;
        const float vl = 0.0F;
        const float vu = 0.0F;
        const int il = 1;
        const int iu = 4;
        const float abstol = 0.0F;
        float d[4] = {2.0F, 1.0F, 10.0F, 20.0F};
        float e[3] = {1.0F, 0.0F, 0.0F};
        int m = 0;
        int nsplit = 0;
        float w[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int iblock[4] = {0, 0, 0, 0};
        int isplit[4] = {0, 0, 0, 0};
        float work[16] = {0.0F};
        int iwork[16] = {0};
        int info = 0;
        const float root5 = sqrtf(5.0F);
        const float expected[4] = {0.5F * (3.0F - root5), 0.5F * (3.0F + root5), 10.0F, 20.0F};
        const int expected_blocks[4] = {1, 1, 2, 3};
        const int expected_splits[3] = {2, 3, 4};

        sstebz_(&range, &order, &n, &vl, &vu, &il, &iu, &abstol, d, e, &m, &nsplit, w, iblock, isplit, work, iwork,
                &info);
        ASSERT_EQ_INT(info, 0, "sstebz_ block order info");
        ASSERT_EQ_INT(m, 4, "sstebz_ block order count");
        ASSERT_EQ_INT(nsplit, 3, "sstebz_ block order split count");
        assert_spectrum_float(w, expected, 4, 1.0E-4F, "sstebz_ block order");
        assert_int_values(iblock, expected_blocks, 4, "sstebz_ block ids");
        assert_int_values(isplit, expected_splits, 3, "sstebz_ block splits");
    }
}

int main(void) {
    srand(42);
    test_sstebz_basic();
    print_test_summary("sstebz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
