#ifndef TBCON_LABEL
#error "TBCON_LABEL must be defined before including tbcon_real_test_template.h"
#endif

#ifndef TBCON_SCALAR_TYPE
#error "TBCON_SCALAR_TYPE must be defined before including tbcon_real_test_template.h"
#endif

#ifndef TBCON_CALL
#error "TBCON_CALL must be defined before including tbcon_real_test_template.h"
#endif

#ifndef TBCON_ZERO
#error "TBCON_ZERO must be defined before including tbcon_real_test_template.h"
#endif

#ifndef TBCON_ONE
#error "TBCON_ONE must be defined before including tbcon_real_test_template.h"
#endif

#ifndef TBCON_TWO
#error "TBCON_TWO must be defined before including tbcon_real_test_template.h"
#endif

#ifndef TBCON_ASSERT_REAL_EQ
#error "TBCON_ASSERT_REAL_EQ must be defined before including tbcon_real_test_template.h"
#endif

static void TBCON_TEST_INVALID_NORM(void) {
    char norm = 'X';
    char uplo = 'U';
    char diag = 'N';
    int n = 1;
    int kd = 0;
    int ldab = 1;
    int iwork[1] = {0};
    int info = 123;
    TBCON_SCALAR_TYPE ab[1] = {TBCON_TWO};
    TBCON_SCALAR_TYPE rcond = TBCON_ZERO;
    TBCON_SCALAR_TYPE work[2] = {TBCON_ZERO, TBCON_ZERO};

    TEST_CASE(TBCON_LABEL ": invalid norm sets info=-1");
    TBCON_CALL(&norm, &uplo, &diag, &n, &kd, ab, &ldab, &rcond, work, iwork, &info);
    ASSERT_EQ_INT(info, -1, TBCON_LABEL " invalid norm info");
}

static void TBCON_TEST_INVALID_UPLO(void) {
    char norm = '1';
    char uplo = 'X';
    char diag = 'N';
    int n = 1;
    int kd = 0;
    int ldab = 1;
    int iwork[1] = {0};
    int info = 123;
    TBCON_SCALAR_TYPE ab[1] = {TBCON_TWO};
    TBCON_SCALAR_TYPE rcond = TBCON_ZERO;
    TBCON_SCALAR_TYPE work[2] = {TBCON_ZERO, TBCON_ZERO};

    TEST_CASE(TBCON_LABEL ": invalid uplo sets info=-2");
    TBCON_CALL(&norm, &uplo, &diag, &n, &kd, ab, &ldab, &rcond, work, iwork, &info);
    ASSERT_EQ_INT(info, -2, TBCON_LABEL " invalid uplo info");
}

static void TBCON_TEST_INVALID_DIAG(void) {
    char norm = '1';
    char uplo = 'U';
    char diag = 'X';
    int n = 1;
    int kd = 0;
    int ldab = 1;
    int iwork[1] = {0};
    int info = 123;
    TBCON_SCALAR_TYPE ab[1] = {TBCON_TWO};
    TBCON_SCALAR_TYPE rcond = TBCON_ZERO;
    TBCON_SCALAR_TYPE work[2] = {TBCON_ZERO, TBCON_ZERO};

    TEST_CASE(TBCON_LABEL ": invalid diag sets info=-3");
    TBCON_CALL(&norm, &uplo, &diag, &n, &kd, ab, &ldab, &rcond, work, iwork, &info);
    ASSERT_EQ_INT(info, -3, TBCON_LABEL " invalid diag info");
}

static void TBCON_TEST_INVALID_N(void) {
    char norm = '1';
    char uplo = 'U';
    char diag = 'N';
    int n = -1;
    int kd = 0;
    int ldab = 1;
    int iwork[1] = {0};
    int info = 123;
    TBCON_SCALAR_TYPE ab[1] = {TBCON_TWO};
    TBCON_SCALAR_TYPE rcond = TBCON_ZERO;
    TBCON_SCALAR_TYPE work[2] = {TBCON_ZERO, TBCON_ZERO};

    TEST_CASE(TBCON_LABEL ": invalid n sets info=-4");
    TBCON_CALL(&norm, &uplo, &diag, &n, &kd, ab, &ldab, &rcond, work, iwork, &info);
    ASSERT_EQ_INT(info, -4, TBCON_LABEL " invalid n info");
}

static void TBCON_TEST_INVALID_KD(void) {
    char norm = '1';
    char uplo = 'U';
    char diag = 'N';
    int n = 1;
    int kd = -1;
    int ldab = 1;
    int iwork[1] = {0};
    int info = 123;
    TBCON_SCALAR_TYPE ab[1] = {TBCON_TWO};
    TBCON_SCALAR_TYPE rcond = TBCON_ZERO;
    TBCON_SCALAR_TYPE work[2] = {TBCON_ZERO, TBCON_ZERO};

    TEST_CASE(TBCON_LABEL ": invalid kd sets info=-5");
    TBCON_CALL(&norm, &uplo, &diag, &n, &kd, ab, &ldab, &rcond, work, iwork, &info);
    ASSERT_EQ_INT(info, -5, TBCON_LABEL " invalid kd info");
}

static void TBCON_TEST_INVALID_LDAB(void) {
    char norm = '1';
    char uplo = 'U';
    char diag = 'N';
    int n = 1;
    int kd = 1;
    int ldab = 1;
    int iwork[1] = {0};
    int info = 123;
    TBCON_SCALAR_TYPE ab[2] = {TBCON_ZERO, TBCON_TWO};
    TBCON_SCALAR_TYPE rcond = TBCON_ZERO;
    TBCON_SCALAR_TYPE work[2] = {TBCON_ZERO, TBCON_ZERO};

    TEST_CASE(TBCON_LABEL ": invalid ldab sets info=-7");
    TBCON_CALL(&norm, &uplo, &diag, &n, &kd, ab, &ldab, &rcond, work, iwork, &info);
    ASSERT_EQ_INT(info, -7, TBCON_LABEL " invalid ldab info");
}

static void TBCON_TEST_ZERO_SIZE(void) {
    char norm = '1';
    char uplo = 'U';
    char diag = 'N';
    int n = 0;
    int kd = 0;
    int ldab = 1;
    int iwork[1] = {0};
    int info = -77;
    TBCON_SCALAR_TYPE ab[1] = {TBCON_TWO};
    TBCON_SCALAR_TYPE rcond = -TBCON_ONE;
    TBCON_SCALAR_TYPE work[2] = {TBCON_ZERO, TBCON_ZERO};

    TEST_CASE(TBCON_LABEL ": n=0 returns rcond=1");
    TBCON_CALL(&norm, &uplo, &diag, &n, &kd, ab, &ldab, &rcond, work, iwork, &info);
    ASSERT_EQ_INT(info, 0, TBCON_LABEL " n=0 info");
    TBCON_ASSERT_REAL_EQ(rcond, TBCON_ONE, TBCON_LABEL " n=0 rcond");
}

static void TBCON_TEST_SINGULAR_DIAGONAL(void) {
    char norm = '1';
    char uplo = 'U';
    char diag = 'N';
    int n = 1;
    int kd = 0;
    int ldab = 1;
    int iwork[1] = {0};
    int info = -77;
    TBCON_SCALAR_TYPE ab[1] = {TBCON_ZERO};
    TBCON_SCALAR_TYPE rcond = -TBCON_ONE;
    TBCON_SCALAR_TYPE work[2] = {TBCON_ZERO, TBCON_ZERO};

    TEST_CASE(TBCON_LABEL ": singular zero diagonal returns rcond=0");
    TBCON_CALL(&norm, &uplo, &diag, &n, &kd, ab, &ldab, &rcond, work, iwork, &info);
    ASSERT_EQ_INT(info, 0, TBCON_LABEL " singular info");
    TBCON_ASSERT_REAL_EQ(rcond, TBCON_ZERO, TBCON_LABEL " singular rcond");
}

static void TBCON_TEST_ONE_BY_ONE_RCOND(void) {
    char norm = '1';
    char uplo = 'U';
    char diag = 'N';
    int n = 1;
    int kd = 0;
    int ldab = 1;
    int iwork[1] = {0};
    int info = -77;
    TBCON_SCALAR_TYPE ab[1] = {TBCON_TWO};
    TBCON_SCALAR_TYPE rcond = TBCON_ZERO;
    TBCON_SCALAR_TYPE work[2] = {TBCON_ZERO, TBCON_ZERO};

    TEST_CASE(TBCON_LABEL ": 1x1 triangular band matrix reports rcond=1");
    TBCON_CALL(&norm, &uplo, &diag, &n, &kd, ab, &ldab, &rcond, work, iwork, &info);
    ASSERT_EQ_INT(info, 0, TBCON_LABEL " 1x1 info");
    TBCON_ASSERT_REAL_EQ(rcond, TBCON_ONE, TBCON_LABEL " 1x1 rcond");
}

static void TBCON_RUN_REAL_TESTS(void) {
    TEST_SUITE(TBCON_LABEL " basic");
    TBCON_TEST_INVALID_NORM();
    TBCON_TEST_INVALID_UPLO();
    TBCON_TEST_INVALID_DIAG();
    TBCON_TEST_INVALID_N();
    TBCON_TEST_INVALID_KD();
    TBCON_TEST_INVALID_LDAB();
    TBCON_TEST_ZERO_SIZE();
    TBCON_TEST_SINGULAR_DIAGONAL();
    TBCON_TEST_ONE_BY_ONE_RCOND();
}
