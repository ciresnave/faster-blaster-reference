#ifndef PBRFS_LABEL
#error "PBRFS_LABEL must be defined before including pbrfs_complex_test_template.h"
#endif

#ifndef PBRFS_COMPLEX_TYPE
#error "PBRFS_COMPLEX_TYPE must be defined before including pbrfs_complex_test_template.h"
#endif

#ifndef PBRFS_REAL_TYPE
#error "PBRFS_REAL_TYPE must be defined before including pbrfs_complex_test_template.h"
#endif

#ifndef PBRFS_CALL
#error "PBRFS_CALL must be defined before including pbrfs_complex_test_template.h"
#endif

#ifndef PBRFS_COMPLEX_FOUR
#error "PBRFS_COMPLEX_FOUR must be defined before including pbrfs_complex_test_template.h"
#endif

#ifndef PBRFS_COMPLEX_EIGHT
#error "PBRFS_COMPLEX_EIGHT must be defined before including pbrfs_complex_test_template.h"
#endif

#ifndef PBRFS_COMPLEX_TWO
#error "PBRFS_COMPLEX_TWO must be defined before including pbrfs_complex_test_template.h"
#endif

#ifndef PBRFS_COMPLEX_ZERO
#error "PBRFS_COMPLEX_ZERO must be defined before including pbrfs_complex_test_template.h"
#endif

#ifndef PBRFS_REAL_ZERO
#error "PBRFS_REAL_ZERO must be defined before including pbrfs_complex_test_template.h"
#endif

#ifndef PBRFS_REAL_NEG_ONE
#error "PBRFS_REAL_NEG_ONE must be defined before including pbrfs_complex_test_template.h"
#endif

#ifndef PBRFS_ASSERT_REAL_EQ
#error "PBRFS_ASSERT_REAL_EQ must be defined before including pbrfs_complex_test_template.h"
#endif

static void PBRFS_TEST_INVALID_UPLO(void) {
    char uplo = 'X';
    int n = 1;
    int kd = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldafb = 1;
    int ldb = 1;
    int ldx = 1;
    int info = 123;
    PBRFS_COMPLEX_TYPE ab[1] = {PBRFS_COMPLEX_FOUR};
    PBRFS_COMPLEX_TYPE afb[1] = {PBRFS_COMPLEX_FOUR};
    PBRFS_COMPLEX_TYPE b[1] = {PBRFS_COMPLEX_EIGHT};
    PBRFS_COMPLEX_TYPE x[1] = {PBRFS_COMPLEX_TWO};
    PBRFS_REAL_TYPE ferr[1] = {PBRFS_REAL_NEG_ONE};
    PBRFS_REAL_TYPE berr[1] = {PBRFS_REAL_NEG_ONE};
    PBRFS_COMPLEX_TYPE work[1] = {PBRFS_COMPLEX_ZERO};
    PBRFS_REAL_TYPE rwork[1] = {PBRFS_REAL_ZERO};

    TEST_CASE(PBRFS_LABEL ": invalid uplo sets info=-1");
    PBRFS_CALL(&uplo, &n, &kd, &nrhs, ab, &ldab, afb, &ldafb, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(info, -1, PBRFS_LABEL " invalid uplo info");
}

static void PBRFS_TEST_NEGATIVE_N(void) {
    char uplo = 'L';
    int n = -1;
    int kd = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldafb = 1;
    int ldb = 1;
    int ldx = 1;
    int info = 123;
    PBRFS_COMPLEX_TYPE ab[1] = {PBRFS_COMPLEX_FOUR};
    PBRFS_COMPLEX_TYPE afb[1] = {PBRFS_COMPLEX_FOUR};
    PBRFS_COMPLEX_TYPE b[1] = {PBRFS_COMPLEX_EIGHT};
    PBRFS_COMPLEX_TYPE x[1] = {PBRFS_COMPLEX_TWO};
    PBRFS_REAL_TYPE ferr[1] = {PBRFS_REAL_NEG_ONE};
    PBRFS_REAL_TYPE berr[1] = {PBRFS_REAL_NEG_ONE};
    PBRFS_COMPLEX_TYPE work[1] = {PBRFS_COMPLEX_ZERO};
    PBRFS_REAL_TYPE rwork[1] = {PBRFS_REAL_ZERO};

    TEST_CASE(PBRFS_LABEL ": negative n sets info=-2");
    PBRFS_CALL(&uplo, &n, &kd, &nrhs, ab, &ldab, afb, &ldafb, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(info, -2, PBRFS_LABEL " negative n info");
}

static void PBRFS_TEST_INVALID_LDAB(void) {
    char uplo = 'L';
    int n = 2;
    int kd = 1;
    int nrhs = 1;
    int ldab = 1;
    int ldafb = 2;
    int ldb = 2;
    int ldx = 2;
    int info = 123;
    PBRFS_COMPLEX_TYPE ab[2] = {PBRFS_COMPLEX_FOUR, PBRFS_COMPLEX_ZERO};
    PBRFS_COMPLEX_TYPE afb[4] = {PBRFS_COMPLEX_FOUR, PBRFS_COMPLEX_ZERO, PBRFS_COMPLEX_ZERO, PBRFS_COMPLEX_FOUR};
    PBRFS_COMPLEX_TYPE b[2] = {PBRFS_COMPLEX_TWO, PBRFS_COMPLEX_TWO};
    PBRFS_COMPLEX_TYPE x[2] = {PBRFS_COMPLEX_TWO, PBRFS_COMPLEX_TWO};
    PBRFS_REAL_TYPE ferr[1] = {PBRFS_REAL_NEG_ONE};
    PBRFS_REAL_TYPE berr[1] = {PBRFS_REAL_NEG_ONE};
    PBRFS_COMPLEX_TYPE work[4] = {PBRFS_COMPLEX_ZERO, PBRFS_COMPLEX_ZERO, PBRFS_COMPLEX_ZERO, PBRFS_COMPLEX_ZERO};
    PBRFS_REAL_TYPE rwork[2] = {PBRFS_REAL_ZERO, PBRFS_REAL_ZERO};

    TEST_CASE(PBRFS_LABEL ": invalid ldab sets info=-6");
    PBRFS_CALL(&uplo, &n, &kd, &nrhs, ab, &ldab, afb, &ldafb, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(info, -6, PBRFS_LABEL " invalid ldab info");
}

static void PBRFS_TEST_ZERO_NRHS_QUICK_RETURN(void) {
    char uplo = 'L';
    int n = 1;
    int kd = 0;
    int nrhs = 0;
    int ldab = 1;
    int ldafb = 1;
    int ldb = 1;
    int ldx = 1;
    int info = -77;
    PBRFS_COMPLEX_TYPE ab[1] = {PBRFS_COMPLEX_FOUR};
    PBRFS_COMPLEX_TYPE afb[1] = {PBRFS_COMPLEX_FOUR};
    PBRFS_COMPLEX_TYPE b[1] = {PBRFS_COMPLEX_EIGHT};
    PBRFS_COMPLEX_TYPE x[1] = {PBRFS_COMPLEX_TWO};
    PBRFS_REAL_TYPE ferr[1] = {PBRFS_REAL_NEG_ONE};
    PBRFS_REAL_TYPE berr[1] = {PBRFS_REAL_NEG_ONE};
    PBRFS_COMPLEX_TYPE work[1] = {PBRFS_COMPLEX_ZERO};
    PBRFS_REAL_TYPE rwork[1] = {PBRFS_REAL_ZERO};

    TEST_CASE(PBRFS_LABEL ": nrhs=0 quick return preserves outputs");
    PBRFS_CALL(&uplo, &n, &kd, &nrhs, ab, &ldab, afb, &ldafb, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(info, 0, PBRFS_LABEL " nrhs=0 info");
    PBRFS_ASSERT_REAL_EQ(ferr[0], PBRFS_REAL_NEG_ONE, PBRFS_LABEL " nrhs=0 ferr");
    PBRFS_ASSERT_REAL_EQ(berr[0], PBRFS_REAL_NEG_ONE, PBRFS_LABEL " nrhs=0 berr");
}

static void PBRFS_TEST_ONE_BY_ONE_ESTIMATES(void) {
    char uplo = 'L';
    int n = 1;
    int kd = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldafb = 1;
    int ldb = 1;
    int ldx = 1;
    int info = -1;
    PBRFS_COMPLEX_TYPE ab[1] = {PBRFS_COMPLEX_FOUR};
    PBRFS_COMPLEX_TYPE afb[1] = {PBRFS_COMPLEX_FOUR};
    PBRFS_COMPLEX_TYPE b[1] = {PBRFS_COMPLEX_EIGHT};
    PBRFS_COMPLEX_TYPE x[1] = {PBRFS_COMPLEX_TWO};
    PBRFS_REAL_TYPE ferr[1] = {PBRFS_REAL_NEG_ONE};
    PBRFS_REAL_TYPE berr[1] = {PBRFS_REAL_NEG_ONE};
    PBRFS_COMPLEX_TYPE work[1] = {PBRFS_COMPLEX_ZERO};
    PBRFS_REAL_TYPE rwork[1] = {PBRFS_REAL_ZERO};

    TEST_CASE(PBRFS_LABEL ": 1x1 diagonal refinement estimates");
    PBRFS_CALL(&uplo, &n, &kd, &nrhs, ab, &ldab, afb, &ldafb, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(info, 0, PBRFS_LABEL " numeric info");
    PBRFS_ASSERT_REAL_EQ(ferr[0], PBRFS_REAL_ZERO, PBRFS_LABEL " forward error");
    PBRFS_ASSERT_REAL_EQ(berr[0], PBRFS_REAL_ZERO, PBRFS_LABEL " backward error");
}

static void PBRFS_RUN_COMPLEX_TESTS(void) {
    TEST_SUITE(PBRFS_LABEL " basic");
    PBRFS_TEST_INVALID_UPLO();
    PBRFS_TEST_NEGATIVE_N();
    PBRFS_TEST_INVALID_LDAB();
    PBRFS_TEST_ZERO_NRHS_QUICK_RETURN();
    PBRFS_TEST_ONE_BY_ONE_ESTIMATES();
}
