/* Deterministic tests for ctgsna_. */
#include "../test_common.h"

extern void ctgsna_(char *job, char *howmny, int *select, int *n, const float _Complex *a, int *lda,
                    const float _Complex *b, int *ldb, const float _Complex *vl, int *ldvl, const float _Complex *vr,
                    int *ldvr, float *s, float *dif, int *mm, int *m, float _Complex *work, int *lwork, int *iwork,
                    int *info);

static void test_ctgsna_basic(void) {
    TEST_SUITE("ctgsna_ basic");

    TEST_CASE("Rejects negative n");
    {
        char job = 'B';
        char howmny = 'A';
        int select[1] = {1};
        int n = -1, lda = 1, ldb = 1, ldvl = 1, ldvr = 1, mm = 1, m = -1, lwork = 1, info = 0;
        float _Complex a[1] = {0.0F}, b[1] = {0.0F}, vl[1] = {0.0F}, vr[1] = {0.0F}, work[1] = {0.0F};
        float s[1] = {0.0F}, dif[1] = {0.0F};
        int iwork[1] = {0};
        ctgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);
        ASSERT_EQ_INT(-4, info, "ctgsna_ rejects negative n");
    }

    TEST_CASE("Returns m=0 for n=0");
    {
        char job = 'B';
        char howmny = 'A';
        int select[1] = {0};
        int n = 0, lda = 1, ldb = 1, ldvl = 1, ldvr = 1, mm = 1, m = -1, lwork = 1, info = -1;
        float _Complex a[1] = {0.0F}, b[1] = {0.0F}, vl[1] = {0.0F}, vr[1] = {0.0F}, work[1] = {0.0F};
        float s[1] = {0.0F}, dif[1] = {0.0F};
        int iwork[1] = {0};
        ctgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);
        ASSERT_EQ_INT(0, info, "ctgsna_ accepts n=0");
        ASSERT_EQ_INT(0, m, "ctgsna_ returns m=0 for n=0");
    }

    TEST_CASE("Counts all eigenpairs for HOWMNY='A'");
    {
        char job = 'B';
        char howmny = 'A';
        int select[3] = {0, 1, 0};
        int n = 3, lda = 3, ldb = 3, ldvl = 3, ldvr = 3, mm = 3, m = -1, lwork = 3, info = -1;
        float _Complex a[9] = {1.0F, 0.0F, 0.0F, 0.0F, 2.0F, 0.0F, 0.0F, 0.0F, 3.0F};
        float _Complex b[9] = {4.0F, 0.0F, 0.0F, 0.0F, 5.0F, 0.0F, 0.0F, 0.0F, 6.0F};
        float _Complex vl[9] = {1.0F, 0.0F, 0.0F, 0.0F, 1.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        float _Complex vr[9] = {1.0F, 0.0F, 0.0F, 0.0F, 1.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        float _Complex work[3] = {0.0F, 0.0F, 0.0F};
        float s[3] = {0.0F, 0.0F, 0.0F}, dif[3] = {0.0F, 0.0F, 0.0F};
        int iwork[3] = {0, 0, 0};
        ctgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);
        ASSERT_EQ_INT(0, info, "ctgsna_ accepts HOWMNY='A'");
        ASSERT_EQ_INT(3, m, "ctgsna_ counts all eigenpairs for HOWMNY='A'");
        ASSERT_EQ_FLT(1.0F, s[0], 1.0e-6F, "ctgsna_ sets s[0]");
        ASSERT_EQ_FLT(1.0F, s[2], 1.0e-6F, "ctgsna_ sets s[2]");
        ASSERT_EQ_FLT(1.0F, dif[1], 1.0e-6F, "ctgsna_ sets dif[1]");
    }

    TEST_CASE("Counts selected eigenpairs for HOWMNY='S'");
    {
        char job = 'B';
        char howmny = 'S';
        int select[3] = {1, 0, 1};
        int n = 3, lda = 3, ldb = 3, ldvl = 3, ldvr = 3, mm = 3, m = -1, lwork = 3, info = -1;
        float _Complex a[9] = {1.0F, 0.0F, 0.0F, 0.0F, 2.0F, 0.0F, 0.0F, 0.0F, 3.0F};
        float _Complex b[9] = {4.0F, 0.0F, 0.0F, 0.0F, 5.0F, 0.0F, 0.0F, 0.0F, 6.0F};
        float _Complex vl[9] = {1.0F, 0.0F, 0.0F, 0.0F, 1.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        float _Complex vr[9] = {1.0F, 0.0F, 0.0F, 0.0F, 1.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        float _Complex work[3] = {0.0F, 0.0F, 0.0F};
        float s[3] = {0.0F, 0.0F, 0.0F}, dif[3] = {0.0F, 0.0F, 0.0F};
        int iwork[3] = {0, 0, 0};
        ctgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);
        ASSERT_EQ_INT(0, info, "ctgsna_ accepts HOWMNY='S'");
        ASSERT_EQ_INT(2, m, "ctgsna_ counts selected eigenpairs");
        ASSERT_EQ_FLT(1.0F, s[0], 1.0e-6F, "ctgsna_ sets first selected reciprocal estimate");
        ASSERT_EQ_FLT(1.0F, s[1], 1.0e-6F, "ctgsna_ sets second selected reciprocal estimate");
        ASSERT_EQ_FLT(1.0F, dif[0], 1.0e-6F, "ctgsna_ sets first selected dif");
        ASSERT_EQ_FLT(1.0F, dif[1], 1.0e-6F, "ctgsna_ sets second selected dif");
    }
}

int main(void) {
    srand(42);
    test_ctgsna_basic();
    print_test_summary("ctgsna_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
