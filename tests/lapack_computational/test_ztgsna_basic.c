/* Deterministic tests for ztgsna_. */
#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_complex_double(double real_part, double imag_part) {
    return real_part + imag_part * (__extension__ 1.0i);
}

static double complex_real_part(double _Complex value) {
    return __real__ value;
}

static void test_ztgsna_basic(void) {
    TEST_SUITE("ztgsna_ basic");

    TEST_CASE("Rejects negative n");
    {
        char job = 'B';
        char howmny = 'A';
        int select[1] = {1};
        int n = -1, lda = 1, ldb = 1, ldvl = 1, ldvr = 1, mm = 1, m = -1, lwork = 1, info = 0;
        double _Complex a[1] = {0.0}, b[1] = {0.0}, vl[1] = {0.0}, vr[1] = {0.0}, work[1] = {0.0};
        double s[1] = {0.0}, dif[1] = {0.0};
        int iwork[1] = {0};
        ztgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);
        ASSERT_EQ_INT(-4, info, "ztgsna_ rejects negative n");
    }

    TEST_CASE("Returns m=0 for n=0");
    {
        char job = 'B';
        char howmny = 'A';
        int select[1] = {0};
        int n = 0, lda = 1, ldb = 1, ldvl = 1, ldvr = 1, mm = 1, m = -1, lwork = 1, info = -1;
        double _Complex a[1] = {0.0}, b[1] = {0.0}, vl[1] = {0.0}, vr[1] = {0.0}, work[1] = {0.0};
        double s[1] = {0.0}, dif[1] = {0.0};
        int iwork[1] = {0};
        ztgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);
        ASSERT_EQ_INT(0, info, "ztgsna_ accepts n=0");
        ASSERT_EQ_INT(0, m, "ztgsna_ returns m=0 for n=0");
    }

    TEST_CASE("Reports the documented workspace query size");
    {
        char job = 'B';
        char howmny = 'A';
        int select[3] = {0, 1, 0};
        int n = 3, lda = 3, ldb = 3, ldvl = 3, ldvr = 3, mm = 3, m = -1, lwork = -1, info = -1;
        double _Complex a[9] = {make_complex_double(1.0, 2.0),  0.0, 0.0, 0.0,
                                make_complex_double(2.0, -1.0), 0.0, 0.0, 0.0,
                                make_complex_double(3.0, 4.0)};
        double _Complex b[9] = {make_complex_double(4.0, -3.0), 0.0, 0.0, 0.0,
                                make_complex_double(0.0, 5.0),  0.0, 0.0, 0.0,
                                make_complex_double(6.0, -8.0)};
        double _Complex vl[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
        double _Complex vr[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
        double _Complex work[3] = {0.0, 0.0, 0.0};
        double s[3] = {0.0, 0.0, 0.0}, dif[3] = {0.0, 0.0, 0.0};
        int iwork[3] = {0, 0, 0};
        ztgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);
        ASSERT_EQ_INT(0, info, "ztgsna_ accepts workspace query");
        ASSERT_EQ_INT(3, m, "ztgsna_ reports m during workspace query");
        ASSERT_EQ_DBL(18.0, complex_real_part(work[0]), 1.0e-12, "ztgsna_ returns the documented workspace query size");
    }

    TEST_CASE("Accepts JOB='V' with minimal eigenvector leading dimensions");
    {
        char job = 'V';
        char howmny = 'A';
        int select[3] = {0, 0, 0};
        int n = 3, lda = 3, ldb = 3, ldvl = 1, ldvr = 1, mm = 3, m = -1, lwork = 18, info = -1;
        double _Complex a[9] = {make_complex_double(1.0, 2.0),  0.0, 0.0, 0.0,
                                make_complex_double(2.0, -1.0), 0.0, 0.0, 0.0,
                                make_complex_double(3.0, 4.0)};
        double _Complex b[9] = {make_complex_double(4.0, -3.0), 0.0, 0.0, 0.0,
                                make_complex_double(0.0, 5.0),  0.0, 0.0, 0.0,
                                make_complex_double(6.0, -8.0)};
        double _Complex vl[1] = {0.0};
        double _Complex vr[1] = {0.0};
        double _Complex work[18] = {0.0};
        double s[3] = {-1.0, -1.0, -1.0}, dif[3] = {0.0, 0.0, 0.0};
        int iwork[3] = {0, 0, 0};
        ztgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);
        ASSERT_EQ_INT(0, info, "ztgsna_ accepts minimal ldvl/ldvr for JOB='V'");
        ASSERT_EQ_INT(3, m, "ztgsna_ reports all eigenpairs for JOB='V'");
        ASSERT_EQ_DBL(1.0, dif[0], 1.0e-12, "ztgsna_ fills DIF for JOB='V'");
        ASSERT_EQ_DBL(-1.0, s[0], 0.0, "ztgsna_ leaves S untouched for JOB='V'");
    }

    TEST_CASE("Computes complex diagonal reciprocal eigenvalue condition numbers");
    {
        char job = 'E';
        char howmny = 'A';
        int select[3] = {0, 0, 0};
        int n = 3, lda = 3, ldb = 3, ldvl = 3, ldvr = 3, mm = 3, m = -1, lwork = 3, info = -1;
        double _Complex a[9] = {make_complex_double(1.0, 2.0),  0.0, 0.0, 0.0,
                                make_complex_double(2.0, -1.0), 0.0, 0.0, 0.0,
                                make_complex_double(3.0, 4.0)};
        double _Complex b[9] = {make_complex_double(4.0, -3.0), 0.0, 0.0, 0.0,
                                make_complex_double(0.0, 5.0),  0.0, 0.0, 0.0,
                                make_complex_double(6.0, -8.0)};
        double _Complex vl[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
        double _Complex vr[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
        double _Complex work[3] = {0.0};
        double s[3] = {0.0, 0.0, 0.0};
        double dif[3] = {-2.0, -3.0, -4.0};
        int iwork[3] = {0, 0, 0};

        ztgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);

        ASSERT_EQ_INT(0, info, "ztgsna_ accepts complex diagonal pencils");
        ASSERT_EQ_INT(3, m, "ztgsna_ reports all complex eigenpairs");
        ASSERT_EQ_DBL(5.477225575051661, s[0], 1.0e-12,
                      "ztgsna_ computes the first complex reciprocal condition number");
        ASSERT_EQ_DBL(5.477225575051661, s[1], 1.0e-12,
                      "ztgsna_ computes the second complex reciprocal condition number");
        ASSERT_EQ_DBL(11.180339887498949, s[2], 1.0e-12,
                      "ztgsna_ computes the third complex reciprocal condition number");
        ASSERT_EQ_DBL(-2.0, dif[0], 0.0, "ztgsna_ leaves DIF untouched for JOB='E'");
    }

    TEST_CASE("Computes selected complex condition numbers from consecutive eigenvector columns");
    {
        char job = 'E';
        char howmny = 'S';
        int select[3] = {1, 0, 1};
        int n = 3, lda = 3, ldb = 3, ldvl = 3, ldvr = 3, mm = 2, m = -1, lwork = 3, info = -1;
        double _Complex a[9] = {make_complex_double(1.0, 2.0),  0.0, 0.0, 0.0,
                                make_complex_double(2.0, -1.0), 0.0, 0.0, 0.0,
                                make_complex_double(3.0, 4.0)};
        double _Complex b[9] = {make_complex_double(4.0, -3.0), 0.0, 0.0, 0.0,
                                make_complex_double(0.0, 5.0),  0.0, 0.0, 0.0,
                                make_complex_double(6.0, -8.0)};
        double _Complex vl[6] = {1.0, 0.0, 0.0, 0.0, 0.0, 1.0};
        double _Complex vr[6] = {1.0, 0.0, 0.0, 0.0, 0.0, 1.0};
        double _Complex work[3] = {0.0};
        double s[2] = {0.0, 0.0};
        double dif[2] = {-1.0, -1.0};
        int iwork[3] = {0, 0, 0};

        ztgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);

        ASSERT_EQ_INT(0, info, "ztgsna_ accepts selected complex eigenpairs");
        ASSERT_EQ_INT(2, m, "ztgsna_ counts selected complex eigenpairs");
        ASSERT_EQ_DBL(5.477225575051661, s[0], 1.0e-12, "ztgsna_ computes the first selected complex eigenpair");
        ASSERT_EQ_DBL(11.180339887498949, s[1], 1.0e-12, "ztgsna_ computes the second selected complex eigenpair");
        ASSERT_EQ_DBL(-1.0, dif[0], 0.0, "ztgsna_ leaves DIF untouched for selected JOB='E'");
    }

    TEST_CASE("Computes exact N=1 complex DIF");
    {
        char job = 'V';
        char howmny = 'A';
        int select[1] = {1};
        int n = 1, lda = 1, ldb = 1, ldvl = 1, ldvr = 1, mm = 1, m = -1, lwork = 2, info = -1;
        double _Complex a[1] = {make_complex_double(3.0, 4.0)};
        double _Complex b[1] = {make_complex_double(12.0, 0.0)};
        double _Complex vl[1] = {0.0};
        double _Complex vr[1] = {0.0};
        double _Complex work[2] = {0.0};
        double s[1] = {-1.0};
        double dif[1] = {0.0};
        int iwork[3] = {0, 0, 0};

        ztgsna_(&job, &howmny, select, &n, a, &lda, b, &ldb, vl, &ldvl, vr, &ldvr, s, dif, &mm, &m, work, &lwork, iwork,
                &info);

        ASSERT_EQ_INT(0, info, "ztgsna_ accepts N=1 complex DIF queries");
        ASSERT_EQ_INT(1, m, "ztgsna_ reports the single complex eigenpair");
        ASSERT_EQ_DBL(13.0, dif[0], 1.0e-12, "ztgsna_ computes exact N=1 complex DIF");
        ASSERT_EQ_DBL(-1.0, s[0], 0.0, "ztgsna_ leaves S untouched for JOB='V'");
    }
}

int main(void) {
    srand(42);
    test_ztgsna_basic();
    print_test_summary("ztgsna_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
