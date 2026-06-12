#ifndef TBRFS_LABEL
#error "TBRFS_LABEL must be defined before including tbrfs_complex_test_template.h"
#endif

#ifndef TBRFS_COMPLEX_TYPE
#error "TBRFS_COMPLEX_TYPE must be defined before including tbrfs_complex_test_template.h"
#endif

#ifndef TBRFS_REAL_TYPE
#error "TBRFS_REAL_TYPE must be defined before including tbrfs_complex_test_template.h"
#endif

#ifndef TBRFS_CALL
#error "TBRFS_CALL must be defined before including tbrfs_complex_test_template.h"
#endif

#ifndef TBRFS_COMPLEX_ZERO
#error "TBRFS_COMPLEX_ZERO must be defined before including tbrfs_complex_test_template.h"
#endif

#ifndef TBRFS_COMPLEX_TWO
#error "TBRFS_COMPLEX_TWO must be defined before including tbrfs_complex_test_template.h"
#endif

#ifndef TBRFS_COMPLEX_FOUR
#error "TBRFS_COMPLEX_FOUR must be defined before including tbrfs_complex_test_template.h"
#endif

#ifndef TBRFS_REAL_ZERO
#error "TBRFS_REAL_ZERO must be defined before including tbrfs_complex_test_template.h"
#endif

#ifndef TBRFS_ASSERT_REAL_EQ
#error "TBRFS_ASSERT_REAL_EQ must be defined before including tbrfs_complex_test_template.h"
#endif

static void TBRFS_TEST_INVALID_UPLO(void) {
    char uplo = 'X';
    char trans = 'N';
    char diag = 'N';
    int n = 1;
    int kd = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldb = 1;
    int ldx = 1;
    int info = 123;
    TBRFS_COMPLEX_TYPE ab[1] = {TBRFS_COMPLEX_TWO};
    TBRFS_COMPLEX_TYPE b[1] = {TBRFS_COMPLEX_FOUR};
    TBRFS_COMPLEX_TYPE x[1] = {TBRFS_COMPLEX_TWO};
    TBRFS_COMPLEX_TYPE work[1] = {TBRFS_COMPLEX_ZERO};
    TBRFS_REAL_TYPE rwork[1] = {TBRFS_REAL_ZERO};
    TBRFS_REAL_TYPE ferr[1] = {4};
    TBRFS_REAL_TYPE berr[1] = {4};

    TEST_CASE(TBRFS_LABEL ": invalid uplo sets info=-1");
    TBRFS_CALL(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(info, -1, TBRFS_LABEL " invalid uplo info");
}

static void TBRFS_TEST_INVALID_TRANS(void) {
    char uplo = 'U';
    char trans = 'X';
    char diag = 'N';
    int n = 1;
    int kd = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldb = 1;
    int ldx = 1;
    int info = 123;
    TBRFS_COMPLEX_TYPE ab[1] = {TBRFS_COMPLEX_TWO};
    TBRFS_COMPLEX_TYPE b[1] = {TBRFS_COMPLEX_FOUR};
    TBRFS_COMPLEX_TYPE x[1] = {TBRFS_COMPLEX_TWO};
    TBRFS_COMPLEX_TYPE work[1] = {TBRFS_COMPLEX_ZERO};
    TBRFS_REAL_TYPE rwork[1] = {TBRFS_REAL_ZERO};
    TBRFS_REAL_TYPE ferr[1] = {4};
    TBRFS_REAL_TYPE berr[1] = {4};

    TEST_CASE(TBRFS_LABEL ": invalid trans sets info=-2");
    TBRFS_CALL(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(info, -2, TBRFS_LABEL " invalid trans info");
}

static void TBRFS_TEST_INVALID_DIAG(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'X';
    int n = 1;
    int kd = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldb = 1;
    int ldx = 1;
    int info = 123;
    TBRFS_COMPLEX_TYPE ab[1] = {TBRFS_COMPLEX_TWO};
    TBRFS_COMPLEX_TYPE b[1] = {TBRFS_COMPLEX_FOUR};
    TBRFS_COMPLEX_TYPE x[1] = {TBRFS_COMPLEX_TWO};
    TBRFS_COMPLEX_TYPE work[1] = {TBRFS_COMPLEX_ZERO};
    TBRFS_REAL_TYPE rwork[1] = {TBRFS_REAL_ZERO};
    TBRFS_REAL_TYPE ferr[1] = {4};
    TBRFS_REAL_TYPE berr[1] = {4};

    TEST_CASE(TBRFS_LABEL ": invalid diag sets info=-3");
    TBRFS_CALL(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(info, -3, TBRFS_LABEL " invalid diag info");
}

static void TBRFS_TEST_INVALID_N(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = -1;
    int kd = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldb = 1;
    int ldx = 1;
    int info = 123;
    TBRFS_COMPLEX_TYPE ab[1] = {TBRFS_COMPLEX_TWO};
    TBRFS_COMPLEX_TYPE b[1] = {TBRFS_COMPLEX_FOUR};
    TBRFS_COMPLEX_TYPE x[1] = {TBRFS_COMPLEX_TWO};
    TBRFS_COMPLEX_TYPE work[1] = {TBRFS_COMPLEX_ZERO};
    TBRFS_REAL_TYPE rwork[1] = {TBRFS_REAL_ZERO};
    TBRFS_REAL_TYPE ferr[1] = {4};
    TBRFS_REAL_TYPE berr[1] = {4};

    TEST_CASE(TBRFS_LABEL ": invalid n sets info=-4");
    TBRFS_CALL(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(info, -4, TBRFS_LABEL " invalid n info");
}

static void TBRFS_TEST_INVALID_KD(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 1;
    int kd = -1;
    int nrhs = 1;
    int ldab = 1;
    int ldb = 1;
    int ldx = 1;
    int info = 123;
    TBRFS_COMPLEX_TYPE ab[1] = {TBRFS_COMPLEX_TWO};
    TBRFS_COMPLEX_TYPE b[1] = {TBRFS_COMPLEX_FOUR};
    TBRFS_COMPLEX_TYPE x[1] = {TBRFS_COMPLEX_TWO};
    TBRFS_COMPLEX_TYPE work[1] = {TBRFS_COMPLEX_ZERO};
    TBRFS_REAL_TYPE rwork[1] = {TBRFS_REAL_ZERO};
    TBRFS_REAL_TYPE ferr[1] = {4};
    TBRFS_REAL_TYPE berr[1] = {4};

    TEST_CASE(TBRFS_LABEL ": invalid kd sets info=-5");
    TBRFS_CALL(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(info, -5, TBRFS_LABEL " invalid kd info");
}

static void TBRFS_TEST_INVALID_NRHS(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 1;
    int kd = 0;
    int nrhs = -1;
    int ldab = 1;
    int ldb = 1;
    int ldx = 1;
    int info = 123;
    TBRFS_COMPLEX_TYPE ab[1] = {TBRFS_COMPLEX_TWO};
    TBRFS_COMPLEX_TYPE b[1] = {TBRFS_COMPLEX_FOUR};
    TBRFS_COMPLEX_TYPE x[1] = {TBRFS_COMPLEX_TWO};
    TBRFS_COMPLEX_TYPE work[1] = {TBRFS_COMPLEX_ZERO};
    TBRFS_REAL_TYPE rwork[1] = {TBRFS_REAL_ZERO};
    TBRFS_REAL_TYPE ferr[1] = {4};
    TBRFS_REAL_TYPE berr[1] = {4};

    TEST_CASE(TBRFS_LABEL ": invalid nrhs sets info=-6");
    TBRFS_CALL(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(info, -6, TBRFS_LABEL " invalid nrhs info");
}

static void TBRFS_TEST_INVALID_LDAB(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 1;
    int kd = 1;
    int nrhs = 1;
    int ldab = 1;
    int ldb = 1;
    int ldx = 1;
    int info = 123;
    TBRFS_COMPLEX_TYPE ab[2] = {TBRFS_COMPLEX_ZERO, TBRFS_COMPLEX_TWO};
    TBRFS_COMPLEX_TYPE b[1] = {TBRFS_COMPLEX_FOUR};
    TBRFS_COMPLEX_TYPE x[1] = {TBRFS_COMPLEX_TWO};
    TBRFS_COMPLEX_TYPE work[1] = {TBRFS_COMPLEX_ZERO};
    TBRFS_REAL_TYPE rwork[1] = {TBRFS_REAL_ZERO};
    TBRFS_REAL_TYPE ferr[1] = {4};
    TBRFS_REAL_TYPE berr[1] = {4};

    TEST_CASE(TBRFS_LABEL ": invalid ldab sets info=-8");
    TBRFS_CALL(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(info, -8, TBRFS_LABEL " invalid ldab info");
}

static void TBRFS_TEST_INVALID_LDB(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 2;
    int kd = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldb = 1;
    int ldx = 2;
    int info = 123;
    TBRFS_COMPLEX_TYPE ab[2] = {TBRFS_COMPLEX_TWO, TBRFS_COMPLEX_TWO};
    TBRFS_COMPLEX_TYPE b[2] = {TBRFS_COMPLEX_FOUR, TBRFS_COMPLEX_FOUR};
    TBRFS_COMPLEX_TYPE x[2] = {TBRFS_COMPLEX_TWO, TBRFS_COMPLEX_TWO};
    TBRFS_COMPLEX_TYPE work[2] = {TBRFS_COMPLEX_ZERO, TBRFS_COMPLEX_ZERO};
    TBRFS_REAL_TYPE rwork[2] = {TBRFS_REAL_ZERO, TBRFS_REAL_ZERO};
    TBRFS_REAL_TYPE ferr[1] = {4};
    TBRFS_REAL_TYPE berr[1] = {4};

    TEST_CASE(TBRFS_LABEL ": invalid ldb sets info=-10");
    TBRFS_CALL(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(info, -10, TBRFS_LABEL " invalid ldb info");
}

static void TBRFS_TEST_INVALID_LDX(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 2;
    int kd = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldb = 2;
    int ldx = 1;
    int info = 123;
    TBRFS_COMPLEX_TYPE ab[2] = {TBRFS_COMPLEX_TWO, TBRFS_COMPLEX_TWO};
    TBRFS_COMPLEX_TYPE b[2] = {TBRFS_COMPLEX_FOUR, TBRFS_COMPLEX_FOUR};
    TBRFS_COMPLEX_TYPE x[2] = {TBRFS_COMPLEX_TWO, TBRFS_COMPLEX_TWO};
    TBRFS_COMPLEX_TYPE work[2] = {TBRFS_COMPLEX_ZERO, TBRFS_COMPLEX_ZERO};
    TBRFS_REAL_TYPE rwork[2] = {TBRFS_REAL_ZERO, TBRFS_REAL_ZERO};
    TBRFS_REAL_TYPE ferr[1] = {4};
    TBRFS_REAL_TYPE berr[1] = {4};

    TEST_CASE(TBRFS_LABEL ": invalid ldx sets info=-12");
    TBRFS_CALL(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(info, -12, TBRFS_LABEL " invalid ldx info");
}

static void TBRFS_TEST_ZERO_SIZE(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 0;
    int kd = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldb = 1;
    int ldx = 1;
    int info = -77;
    TBRFS_COMPLEX_TYPE ab[1] = {TBRFS_COMPLEX_TWO};
    TBRFS_COMPLEX_TYPE b[1] = {TBRFS_COMPLEX_FOUR};
    TBRFS_COMPLEX_TYPE x[1] = {TBRFS_COMPLEX_TWO};
    TBRFS_COMPLEX_TYPE work[1] = {TBRFS_COMPLEX_ZERO};
    TBRFS_REAL_TYPE rwork[1] = {TBRFS_REAL_ZERO};
    TBRFS_REAL_TYPE ferr[1] = {4};
    TBRFS_REAL_TYPE berr[1] = {4};

    TEST_CASE(TBRFS_LABEL ": n=0 quick return zeroes error bounds");
    TBRFS_CALL(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(info, 0, TBRFS_LABEL " n=0 info");
    TBRFS_ASSERT_REAL_EQ(ferr[0], TBRFS_REAL_ZERO, TBRFS_LABEL " n=0 ferr");
    TBRFS_ASSERT_REAL_EQ(berr[0], TBRFS_REAL_ZERO, TBRFS_LABEL " n=0 berr");
}

static void TBRFS_TEST_ONE_BY_ONE_EXACT_SOLUTION(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 1;
    int kd = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldb = 1;
    int ldx = 1;
    int info = -77;
    TBRFS_COMPLEX_TYPE ab[1] = {TBRFS_COMPLEX_TWO};
    TBRFS_COMPLEX_TYPE b[1] = {TBRFS_COMPLEX_FOUR};
    TBRFS_COMPLEX_TYPE x[1] = {TBRFS_COMPLEX_TWO};
    TBRFS_COMPLEX_TYPE work[1] = {TBRFS_COMPLEX_ZERO};
    TBRFS_REAL_TYPE rwork[1] = {TBRFS_REAL_ZERO};
    TBRFS_REAL_TYPE ferr[1] = {4};
    TBRFS_REAL_TYPE berr[1] = {4};

    TEST_CASE(TBRFS_LABEL ": exact 1x1 solution gives zero error bounds");
    TBRFS_CALL(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(info, 0, TBRFS_LABEL " 1x1 info");
    TBRFS_ASSERT_REAL_EQ(ferr[0], TBRFS_REAL_ZERO, TBRFS_LABEL " 1x1 ferr");
    TBRFS_ASSERT_REAL_EQ(berr[0], TBRFS_REAL_ZERO, TBRFS_LABEL " 1x1 berr");
}

static void TBRFS_TEST_SINGULAR_CORRECTION_SOLVE(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 1;
    int kd = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldb = 1;
    int ldx = 1;
    int info = -77;
    TBRFS_COMPLEX_TYPE ab[1] = {TBRFS_COMPLEX_ZERO};
    TBRFS_COMPLEX_TYPE b[1] = {(TBRFS_COMPLEX_TYPE)(1.0 + 0.0 * _Complex_I)};
    TBRFS_COMPLEX_TYPE x[1] = {TBRFS_COMPLEX_ZERO};
    TBRFS_COMPLEX_TYPE work[1] = {TBRFS_COMPLEX_ZERO};
    TBRFS_REAL_TYPE rwork[1] = {TBRFS_REAL_ZERO};
    TBRFS_REAL_TYPE ferr[1] = {4};
    TBRFS_REAL_TYPE berr[1] = {4};

    TEST_CASE(TBRFS_LABEL ": singular correction solve reports nested tbtrs info");
    TBRFS_CALL(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(info, 1, TBRFS_LABEL " singular correction solve info");
}

static void TBRFS_RUN_COMPLEX_TESTS(void) {
    TEST_SUITE(TBRFS_LABEL " basic");
    TBRFS_TEST_INVALID_UPLO();
    TBRFS_TEST_INVALID_TRANS();
    TBRFS_TEST_INVALID_DIAG();
    TBRFS_TEST_INVALID_N();
    TBRFS_TEST_INVALID_KD();
    TBRFS_TEST_INVALID_NRHS();
    TBRFS_TEST_INVALID_LDAB();
    TBRFS_TEST_INVALID_LDB();
    TBRFS_TEST_INVALID_LDX();
    TBRFS_TEST_ZERO_SIZE();
    TBRFS_TEST_ONE_BY_ONE_EXACT_SOLUTION();
    TBRFS_TEST_SINGULAR_CORRECTION_SOLVE();
}
