/* Deterministic tests for ctgsna_. */
#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_complex_float(float real_part, float imag_part) {
    return real_part + imag_part * (__extension__ 1.0if);
}

static float complex_real_part(float _Complex value) {
    return __real__ value;
}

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

    TEST_CASE("Reports the documented workspace query size");
    {
        char job = 'B';
        char howmny = 'A';
        int select[3] = {0, 1, 0};
        int n = 3, lda = 3, ldb = 3, ldvl = 3, ldvr = 3, mm = 3, m = -1, lwork = -1, info = -1;
        float _Complex a[9] = {make_complex_float(1.0F, 2.0F),  0.0F, 0.0F, 0.0F,
                               make_complex_float(2.0F, -1.0F), 0.0F, 0.0F, 0.0F,
                               make_complex_float(3.0F, 4.0F)};
        float _Complex b[9] = {make_complex_float(4.0F, -3.0F), 0.0F, 0.0F, 0.0F,
                               make_complex_float(0.0F, 5.0F),  0.0F, 0.0F, 0.0F,
                               make_complex_float(6.0F, -8.0F)};
        float _Complex vl[9] = {1.0F, 0.0F, 0.0F, 0.0F, 1.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        float _Complex vr[9] = {1.0F, 0.0F, 0.0F, 0.0F, 1.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        float _Complex work[3] = {0.0F, 0.0F, 0.0F};
        float s[3] = {0.0F, 0.0F, 0.0F}, dif[3] = {0.0F, 0.0F, 0.0F};
        int iwork[3] = {0, 0, 0};
        ctgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);
        ASSERT_EQ_INT(0, info, "ctgsna_ accepts workspace query");
        ASSERT_EQ_INT(3, m, "ctgsna_ reports m during workspace query");
        ASSERT_EQ_FLT(18.0F, complex_real_part(work[0]), 1.0e-6F,
                      "ctgsna_ returns the documented workspace query size");
    }

    TEST_CASE("Accepts JOB='V' with minimal eigenvector leading dimensions");
    {
        char job = 'V';
        char howmny = 'A';
        int select[3] = {0, 0, 0};
        int n = 3, lda = 3, ldb = 3, ldvl = 1, ldvr = 1, mm = 3, m = -1, lwork = 18, info = -1;
        float _Complex a[9] = {make_complex_float(1.0F, 2.0F),  0.0F, 0.0F, 0.0F,
                               make_complex_float(2.0F, -1.0F), 0.0F, 0.0F, 0.0F,
                               make_complex_float(3.0F, 4.0F)};
        float _Complex b[9] = {make_complex_float(4.0F, -3.0F), 0.0F, 0.0F, 0.0F,
                               make_complex_float(0.0F, 5.0F),  0.0F, 0.0F, 0.0F,
                               make_complex_float(6.0F, -8.0F)};
        float _Complex vl[1] = {0.0F};
        float _Complex vr[1] = {0.0F};
        float _Complex work[18] = {0.0F};
        float s[3] = {-1.0F, -1.0F, -1.0F}, dif[3] = {0.0F, 0.0F, 0.0F};
        int iwork[3] = {0, 0, 0};
        ctgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);
        ASSERT_EQ_INT(0, info, "ctgsna_ accepts minimal ldvl/ldvr for JOB='V'");
        ASSERT_EQ_INT(3, m, "ctgsna_ reports all eigenpairs for JOB='V'");
        ASSERT_EQ_FLT(1.0F, dif[0], 1.0e-6F, "ctgsna_ fills DIF for JOB='V'");
        ASSERT_EQ_FLT(-1.0F, s[0], 0.0F, "ctgsna_ leaves S untouched for JOB='V'");
    }

    TEST_CASE("Computes complex diagonal reciprocal eigenvalue condition numbers");
    {
        char job = 'E';
        char howmny = 'A';
        int select[3] = {0, 0, 0};
        int n = 3, lda = 3, ldb = 3, ldvl = 3, ldvr = 3, mm = 3, m = -1, lwork = 3, info = -1;
        float _Complex a[9] = {make_complex_float(1.0F, 2.0F),  0.0F, 0.0F, 0.0F,
                               make_complex_float(2.0F, -1.0F), 0.0F, 0.0F, 0.0F,
                               make_complex_float(3.0F, 4.0F)};
        float _Complex b[9] = {make_complex_float(4.0F, -3.0F), 0.0F, 0.0F, 0.0F,
                               make_complex_float(0.0F, 5.0F),  0.0F, 0.0F, 0.0F,
                               make_complex_float(6.0F, -8.0F)};
        float _Complex vl[9] = {1.0F, 0.0F, 0.0F, 0.0F, 1.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        float _Complex vr[9] = {1.0F, 0.0F, 0.0F, 0.0F, 1.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        float _Complex work[3] = {0.0F};
        float s[3] = {0.0F, 0.0F, 0.0F};
        float dif[3] = {-2.0F, -3.0F, -4.0F};
        int iwork[3] = {0, 0, 0};

        ctgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);

        ASSERT_EQ_INT(0, info, "ctgsna_ accepts complex diagonal pencils");
        ASSERT_EQ_INT(3, m, "ctgsna_ reports all complex eigenpairs");
        ASSERT_EQ_FLT(5.4772256F, s[0], 1.0e-5F, "ctgsna_ computes the first complex reciprocal condition number");
        ASSERT_EQ_FLT(5.4772256F, s[1], 1.0e-5F, "ctgsna_ computes the second complex reciprocal condition number");
        ASSERT_EQ_FLT(11.1803399F, s[2], 1.0e-5F, "ctgsna_ computes the third complex reciprocal condition number");
        ASSERT_EQ_FLT(-2.0F, dif[0], 0.0F, "ctgsna_ leaves DIF untouched for JOB='E'");
    }

    TEST_CASE("Computes selected complex condition numbers from consecutive eigenvector columns");
    {
        char job = 'E';
        char howmny = 'S';
        int select[3] = {1, 0, 1};
        int n = 3, lda = 3, ldb = 3, ldvl = 3, ldvr = 3, mm = 2, m = -1, lwork = 3, info = -1;
        float _Complex a[9] = {make_complex_float(1.0F, 2.0F),  0.0F, 0.0F, 0.0F,
                               make_complex_float(2.0F, -1.0F), 0.0F, 0.0F, 0.0F,
                               make_complex_float(3.0F, 4.0F)};
        float _Complex b[9] = {make_complex_float(4.0F, -3.0F), 0.0F, 0.0F, 0.0F,
                               make_complex_float(0.0F, 5.0F),  0.0F, 0.0F, 0.0F,
                               make_complex_float(6.0F, -8.0F)};
        float _Complex vl[6] = {1.0F, 0.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        float _Complex vr[6] = {1.0F, 0.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        float _Complex work[3] = {0.0F};
        float s[2] = {0.0F, 0.0F};
        float dif[2] = {-1.0F, -1.0F};
        int iwork[3] = {0, 0, 0};

        ctgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);

        ASSERT_EQ_INT(0, info, "ctgsna_ accepts selected complex eigenpairs");
        ASSERT_EQ_INT(2, m, "ctgsna_ counts selected complex eigenpairs");
        ASSERT_EQ_FLT(5.4772256F, s[0], 1.0e-5F, "ctgsna_ computes the first selected complex eigenpair");
        ASSERT_EQ_FLT(11.1803399F, s[1], 1.0e-5F, "ctgsna_ computes the second selected complex eigenpair");
        ASSERT_EQ_FLT(-1.0F, dif[0], 0.0F, "ctgsna_ leaves DIF untouched for selected JOB='E'");
    }

    TEST_CASE("Computes exact N=1 complex DIF");
    {
        char job = 'V';
        char howmny = 'A';
        int select[1] = {1};
        int n = 1, lda = 1, ldb = 1, ldvl = 1, ldvr = 1, mm = 1, m = -1, lwork = 2, info = -1;
        float _Complex a[1] = {make_complex_float(3.0F, 4.0F)};
        float _Complex b[1] = {make_complex_float(12.0F, 0.0F)};
        float _Complex vl[1] = {0.0F};
        float _Complex vr[1] = {0.0F};
        float _Complex work[2] = {0.0F};
        float s[1] = {-1.0F};
        float dif[1] = {0.0F};
        int iwork[3] = {0, 0, 0};

        ctgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);

        ASSERT_EQ_INT(0, info, "ctgsna_ accepts N=1 complex DIF queries");
        ASSERT_EQ_INT(1, m, "ctgsna_ reports the single complex eigenpair");
        ASSERT_EQ_FLT(13.0F, dif[0], 1.0e-6F, "ctgsna_ computes exact N=1 complex DIF");
        ASSERT_EQ_FLT(-1.0F, s[0], 0.0F, "ctgsna_ leaves S untouched for JOB='V'");
    }
}

int main(void) {
    srand(42);
    test_ctgsna_basic();
    print_test_summary("ctgsna_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
