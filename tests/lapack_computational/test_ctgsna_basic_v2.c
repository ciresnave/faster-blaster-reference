/* Additional deterministic tests for ctgsna_. */
#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_complex_float(float real_part, float imag_part) {
    return real_part + imag_part * (__extension__ 1.0if);
}

static void test_ctgsna_selected_subset_nonunit_layout(void) {
    TEST_SUITE("ctgsna_ v2");
    TEST_CASE("Computes a selected subset in a non-unit stride layout");
    {
        char job = 'E';
        char howmny = 'S';
        int select[4] = {0, 1, 0, 1};
        int n = 4, lda = 5, ldb = 5, ldvl = 5, ldvr = 5, mm = 4, m = -1, lwork = 4, info = -1;
        float _Complex a[20] = {0.0F}, b[20] = {0.0F}, vl[20] = {0.0F}, vr[20] = {0.0F}, work[4] = {0.0F};
        float s[4] = {-3.0F, -4.0F, -5.0F, -6.0F}, dif[4] = {-7.0F, -8.0F, -9.0F, -10.0F};
        int iwork[4] = {0, 0, 0, 0};

        a[0] = make_complex_float(1.0F, 2.0F);
        a[6] = make_complex_float(2.0F, -1.0F);
        a[12] = make_complex_float(3.0F, 4.0F);
        a[18] = make_complex_float(4.0F, -3.0F);
        b[0] = make_complex_float(4.0F, -3.0F);
        b[6] = make_complex_float(0.0F, 5.0F);
        b[12] = make_complex_float(6.0F, -8.0F);
        b[18] = make_complex_float(8.0F, 6.0F);
        vl[1] = 1.0F;
        vl[8] = 1.0F;
        vr[1] = 1.0F;
        vr[8] = 1.0F;

        ctgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork,
                iwork, &info);

        ASSERT_EQ_INT(0, info, "ctgsna_ accepts padded leading dimensions");
        ASSERT_EQ_INT(2, m, "ctgsna_ counts the selected subset");
        ASSERT_EQ_FLT(5.4772256F, s[0], 1.0e-5F, "ctgsna_ computes the first selected reciprocal estimate");
        ASSERT_EQ_FLT(11.1803399F, s[1], 1.0e-5F, "ctgsna_ computes the second selected reciprocal estimate");
        ASSERT_EQ_FLT(-5.0F, s[2], 0.0F, "ctgsna_ leaves trailing subset outputs untouched");
        ASSERT_EQ_FLT(-7.0F, dif[0], 0.0F, "ctgsna_ leaves DIF untouched for JOB='E'");
        ASSERT_EQ_FLT(-8.0F, dif[1], 0.0F, "ctgsna_ leaves DIF untouched for JOB='E'");
        ASSERT_EQ_FLT(-9.0F, dif[2], 0.0F, "ctgsna_ leaves trailing dif outputs untouched");
    }
}

static void test_ctgsna_rejects_mm_smaller_than_selected_count(void) {
    TEST_CASE("Rejects MM smaller than the selected eigenpair count");
    {
        char job = 'E';
        char howmny = 'S';
        int select[4] = {1, 0, 1, 1};
        int n = 4, lda = 6, ldb = 6, ldvl = 6, ldvr = 6, mm = 2, m = -1, lwork = 4, info = -1;
        float _Complex a[24] = {0.0F}, b[24] = {0.0F}, vl[24] = {0.0F}, vr[24] = {0.0F}, work[4] = {0.0F};
        float s[4] = {-1.0F, -2.0F, -3.0F, -4.0F}, dif[4] = {-5.0F, -6.0F, -7.0F, -8.0F};
        int iwork[4] = {0, 0, 0, 0};

        a[0] = make_complex_float(1.0F, 2.0F);
        a[7] = make_complex_float(2.0F, -1.0F);
        a[14] = make_complex_float(3.0F, 4.0F);
        a[21] = make_complex_float(4.0F, -3.0F);
        b[0] = make_complex_float(4.0F, -3.0F);
        b[7] = make_complex_float(0.0F, 5.0F);
        b[14] = make_complex_float(6.0F, -8.0F);
        b[21] = make_complex_float(8.0F, 6.0F);

        ctgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork,
                iwork, &info);

        ASSERT_EQ_INT(-15, info, "ctgsna_ rejects MM smaller than the selected eigenpair count");
        ASSERT_EQ_INT(3, m, "ctgsna_ reports the full selected eigenpair count before rejecting MM");
    }
}

static void test_ctgsna_all_eigenpairs_nonunit_layout(void) {
    TEST_CASE("Computes all eigenpairs in a non-unit stride layout");
    {
        char job = 'E';
        char howmny = 'A';
        int select[4] = {0, 0, 0, 0};
        int n = 4, lda = 5, ldb = 5, ldvl = 5, ldvr = 5, mm = 4, m = -1, lwork = 4, info = -1;
        float _Complex a[20] = {0.0F}, b[20] = {0.0F}, vl[20] = {0.0F}, vr[20] = {0.0F}, work[4] = {0.0F};
        float s[4] = {0.0F, 0.0F, 0.0F, 0.0F}, dif[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int iwork[4] = {0, 0, 0, 0};

        a[0] = make_complex_float(1.0F, 2.0F);
        a[6] = make_complex_float(2.0F, -1.0F);
        a[12] = make_complex_float(3.0F, 4.0F);
        a[18] = make_complex_float(4.0F, -3.0F);
        b[0] = make_complex_float(4.0F, -3.0F);
        b[6] = make_complex_float(0.0F, 5.0F);
        b[12] = make_complex_float(6.0F, -8.0F);
        b[18] = make_complex_float(8.0F, 6.0F);
        vl[0] = 1.0F;
        vl[6] = 1.0F;
        vl[12] = 1.0F;
        vl[18] = 1.0F;
        vr[0] = 1.0F;
        vr[6] = 1.0F;
        vr[12] = 1.0F;
        vr[18] = 1.0F;

        ctgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork,
                iwork, &info);

        ASSERT_EQ_INT(0, info, "ctgsna_ accepts HOWMNY='A' with padded layouts");
        ASSERT_EQ_INT(4, m, "ctgsna_ counts all eigenpairs with padded layouts");
        ASSERT_EQ_FLT(11.1803399F, s[3], 1.0e-5F, "ctgsna_ sets the final reciprocal estimate");
        ASSERT_EQ_FLT(11.1803399F, s[2], 1.0e-5F, "ctgsna_ sets an interior reciprocal estimate");
        ASSERT_EQ_FLT(0.0F, dif[2], 0.0F, "ctgsna_ leaves DIF untouched for JOB='E'");
    }
}

static void test_ctgsna_rejects_invalid_howmny(void) {
    TEST_CASE("Rejects invalid HOWMNY values");
    {
        char job = 'E';
        char howmny = 'B';
        int select[4] = {1, 0, 1, 0};
        int n = 4, lda = 4, ldb = 4, ldvl = 4, ldvr = 4, mm = 4, m = -1, lwork = 4, info = 0;
        float _Complex a[16] = {0.0F}, b[16] = {0.0F}, vl[16] = {0.0F}, vr[16] = {0.0F}, work[4] = {0.0F};
        float s[4] = {0.0F}, dif[4] = {0.0F};
        int iwork[4] = {0, 0, 0, 0};

        ctgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork,
                iwork, &info);

        ASSERT_EQ_INT(-2, info, "ctgsna_ rejects invalid HOWMNY values");
    }
}

int main(void) {
    srand(42);
    test_ctgsna_selected_subset_nonunit_layout();
    test_ctgsna_rejects_mm_smaller_than_selected_count();
    test_ctgsna_all_eigenpairs_nonunit_layout();
    test_ctgsna_rejects_invalid_howmny();
    print_test_summary("ctgsna_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}