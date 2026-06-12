#if defined(TPCON_LABEL) && defined(TPCON_MATRIX_TYPE) && defined(TPCON_REAL_TYPE) && defined(TPCON_CALL) && defined(TPCON_COMPLEX_ZERO) && defined(TPCON_COMPLEX_FOUR) && defined(TPCON_REAL_ZERO) && defined(TPCON_REAL_ONE) && defined(TPCON_ASSERT_REAL_EQ)

static void TPCON_TEST_INVALID_NORM(void) {
    char norm = 'X';
    char uplo = 'U';
    char diag = 'N';
    int n = 1;
    int info = 123;
    TPCON_REAL_TYPE rwork[1] = {TPCON_REAL_ZERO};
    TPCON_MATRIX_TYPE ap[1] = {TPCON_COMPLEX_FOUR};
    TPCON_REAL_TYPE rcond = (TPCON_REAL_TYPE)-1;
    TPCON_MATRIX_TYPE work[1] = {TPCON_COMPLEX_ZERO};

    TEST_CASE(TPCON_LABEL ": invalid norm sets info=-1");
    TPCON_CALL(&norm, &uplo, &diag, &n, ap, &rcond, work, rwork, &info);
    ASSERT_EQ_INT(info, -1, TPCON_LABEL " invalid norm info");
}

static void TPCON_TEST_INVALID_UPLO(void) {
    char norm = '1';
    char uplo = 'X';
    char diag = 'N';
    int n = 1;
    int info = 123;
    TPCON_REAL_TYPE rwork[1] = {TPCON_REAL_ZERO};
    TPCON_MATRIX_TYPE ap[1] = {TPCON_COMPLEX_FOUR};
    TPCON_REAL_TYPE rcond = (TPCON_REAL_TYPE)-1;
    TPCON_MATRIX_TYPE work[1] = {TPCON_COMPLEX_ZERO};

    TEST_CASE(TPCON_LABEL ": invalid uplo sets info=-2");
    TPCON_CALL(&norm, &uplo, &diag, &n, ap, &rcond, work, rwork, &info);
    ASSERT_EQ_INT(info, -2, TPCON_LABEL " invalid uplo info");
}

static void TPCON_TEST_INVALID_DIAG(void) {
    char norm = '1';
    char uplo = 'U';
    char diag = 'X';
    int n = 1;
    int info = 123;
    TPCON_REAL_TYPE rwork[1] = {TPCON_REAL_ZERO};
    TPCON_MATRIX_TYPE ap[1] = {TPCON_COMPLEX_FOUR};
    TPCON_REAL_TYPE rcond = (TPCON_REAL_TYPE)-1;
    TPCON_MATRIX_TYPE work[1] = {TPCON_COMPLEX_ZERO};

    TEST_CASE(TPCON_LABEL ": invalid diag sets info=-3");
    TPCON_CALL(&norm, &uplo, &diag, &n, ap, &rcond, work, rwork, &info);
    ASSERT_EQ_INT(info, -3, TPCON_LABEL " invalid diag info");
}

static void TPCON_TEST_INVALID_N(void) {
    char norm = '1';
    char uplo = 'U';
    char diag = 'N';
    int n = -1;
    int info = 123;
    TPCON_REAL_TYPE rwork[1] = {TPCON_REAL_ZERO};
    TPCON_MATRIX_TYPE ap[1] = {TPCON_COMPLEX_FOUR};
    TPCON_REAL_TYPE rcond = (TPCON_REAL_TYPE)-1;
    TPCON_MATRIX_TYPE work[1] = {TPCON_COMPLEX_ZERO};

    TEST_CASE(TPCON_LABEL ": invalid n sets info=-4");
    TPCON_CALL(&norm, &uplo, &diag, &n, ap, &rcond, work, rwork, &info);
    ASSERT_EQ_INT(info, -4, TPCON_LABEL " invalid n info");
}

static void TPCON_TEST_ZERO_SIZE(void) {
    char norm = '1';
    char uplo = 'U';
    char diag = 'N';
    int n = 0;
    int info = -77;
    TPCON_REAL_TYPE rwork[1] = {TPCON_REAL_ZERO};
    TPCON_MATRIX_TYPE ap[1] = {TPCON_COMPLEX_FOUR};
    TPCON_REAL_TYPE rcond = (TPCON_REAL_TYPE)-1;
    TPCON_MATRIX_TYPE work[1] = {TPCON_COMPLEX_ZERO};

    TEST_CASE(TPCON_LABEL ": n=0 returns rcond=1");
    TPCON_CALL(&norm, &uplo, &diag, &n, ap, &rcond, work, rwork, &info);
    ASSERT_EQ_INT(info, 0, TPCON_LABEL " n=0 info");
    TPCON_ASSERT_REAL_EQ(rcond, TPCON_REAL_ONE, TPCON_LABEL " n=0 rcond");
}

static void TPCON_TEST_SINGULAR_DIAGONAL(void) {
    char norm = '1';
    char uplo = 'U';
    char diag = 'N';
    int n = 1;
    int info = -77;
    TPCON_REAL_TYPE rwork[1] = {TPCON_REAL_ZERO};
    TPCON_MATRIX_TYPE ap[1] = {TPCON_COMPLEX_ZERO};
    TPCON_REAL_TYPE rcond = (TPCON_REAL_TYPE)-1;
    TPCON_MATRIX_TYPE work[1] = {TPCON_COMPLEX_ZERO};

    TEST_CASE(TPCON_LABEL ": singular diagonal returns rcond=0");
    TPCON_CALL(&norm, &uplo, &diag, &n, ap, &rcond, work, rwork, &info);
    ASSERT_EQ_INT(info, 0, TPCON_LABEL " singular info");
    TPCON_ASSERT_REAL_EQ(rcond, TPCON_REAL_ZERO, TPCON_LABEL " singular rcond");
}

static void TPCON_TEST_EXACT_ONE_BY_ONE(void) {
    char norm = '1';
    char uplo = 'U';
    char diag = 'N';
    int n = 1;
    int info = -77;
    TPCON_REAL_TYPE rwork[1] = {TPCON_REAL_ZERO};
    TPCON_MATRIX_TYPE ap[1] = {TPCON_COMPLEX_FOUR};
    TPCON_REAL_TYPE rcond = (TPCON_REAL_TYPE)-1;
    TPCON_MATRIX_TYPE work[1] = {TPCON_COMPLEX_ZERO};

    TEST_CASE(TPCON_LABEL ": exact 1x1 packed triangular matrix returns rcond=1");
    TPCON_CALL(&norm, &uplo, &diag, &n, ap, &rcond, work, rwork, &info);
    ASSERT_EQ_INT(info, 0, TPCON_LABEL " 1x1 info");
    TPCON_ASSERT_REAL_EQ(rcond, TPCON_REAL_ONE, TPCON_LABEL " 1x1 rcond");
}

static void TPCON_TEST_EXACT_UPPER_TWO_BY_TWO_ONE_NORM(void) {
    char norm = '1';
    char uplo = 'U';
    char diag = 'N';
    int n = 2;
    int info = -77;
    TPCON_REAL_TYPE rwork[2] = {TPCON_REAL_ZERO, TPCON_REAL_ZERO};
    TPCON_MATRIX_TYPE ap[3] = {(TPCON_MATRIX_TYPE)2.0, (TPCON_MATRIX_TYPE)1.0, (TPCON_MATRIX_TYPE)2.0};
    TPCON_REAL_TYPE rcond = (TPCON_REAL_TYPE)-1;
    TPCON_MATRIX_TYPE work[2] = {TPCON_COMPLEX_ZERO, TPCON_COMPLEX_ZERO};

    TEST_CASE(TPCON_LABEL ": exact 2x2 upper packed 1-norm reciprocal condition");
    TPCON_CALL(&norm, &uplo, &diag, &n, ap, &rcond, work, rwork, &info);
    ASSERT_EQ_INT(info, 0, TPCON_LABEL " upper 2x2 1-norm info");
    TPCON_ASSERT_REAL_EQ(rcond, (TPCON_REAL_TYPE)(4.0 / 9.0), TPCON_LABEL " upper 2x2 1-norm rcond");
}

static void TPCON_TEST_EXACT_LOWER_TWO_BY_TWO_ONE_NORM(void) {
    char norm = '1';
    char uplo = 'L';
    char diag = 'N';
    int n = 2;
    int info = -77;
    TPCON_REAL_TYPE rwork[2] = {TPCON_REAL_ZERO, TPCON_REAL_ZERO};
    TPCON_MATRIX_TYPE ap[3] = {(TPCON_MATRIX_TYPE)2.0, (TPCON_MATRIX_TYPE)1.0, (TPCON_MATRIX_TYPE)2.0};
    TPCON_REAL_TYPE rcond = (TPCON_REAL_TYPE)-1;
    TPCON_MATRIX_TYPE work[2] = {TPCON_COMPLEX_ZERO, TPCON_COMPLEX_ZERO};

    TEST_CASE(TPCON_LABEL ": exact 2x2 lower packed 1-norm reciprocal condition");
    TPCON_CALL(&norm, &uplo, &diag, &n, ap, &rcond, work, rwork, &info);
    ASSERT_EQ_INT(info, 0, TPCON_LABEL " lower 2x2 1-norm info");
    TPCON_ASSERT_REAL_EQ(rcond, (TPCON_REAL_TYPE)(4.0 / 9.0), TPCON_LABEL " lower 2x2 1-norm rcond");
}

static void TPCON_TEST_EXACT_UPPER_THREE_BY_THREE_INFINITY_NORM(void) {
    char norm = 'I';
    char uplo = 'U';
    char diag = 'N';
    int n = 3;
    int info = -77;
    TPCON_REAL_TYPE rwork[3] = {TPCON_REAL_ZERO, TPCON_REAL_ZERO, TPCON_REAL_ZERO};
    TPCON_MATRIX_TYPE ap[6] = {
        (TPCON_MATRIX_TYPE)2.0,
        (TPCON_MATRIX_TYPE)1.0, (TPCON_MATRIX_TYPE)2.0,
        (TPCON_MATRIX_TYPE)1.0, TPCON_COMPLEX_ZERO, (TPCON_MATRIX_TYPE)1.0,
    };
    TPCON_REAL_TYPE rcond = (TPCON_REAL_TYPE)-1;
    TPCON_MATRIX_TYPE work[3] = {TPCON_COMPLEX_ZERO, TPCON_COMPLEX_ZERO, TPCON_COMPLEX_ZERO};

    TEST_CASE(TPCON_LABEL ": exact 3x3 upper packed infinity-norm reciprocal condition");
    TPCON_CALL(&norm, &uplo, &diag, &n, ap, &rcond, work, rwork, &info);
    ASSERT_EQ_INT(info, 0, TPCON_LABEL " upper 3x3 inf-norm info");
    TPCON_ASSERT_REAL_EQ(rcond, (TPCON_REAL_TYPE)0.2, TPCON_LABEL " upper 3x3 inf-norm rcond");
}

static void TPCON_RUN_COMPLEX_TESTS(void) {
    TEST_SUITE(TPCON_LABEL " basic");
    TPCON_TEST_INVALID_NORM();
    TPCON_TEST_INVALID_UPLO();
    TPCON_TEST_INVALID_DIAG();
    TPCON_TEST_INVALID_N();
    TPCON_TEST_ZERO_SIZE();
    TPCON_TEST_SINGULAR_DIAGONAL();
    TPCON_TEST_EXACT_ONE_BY_ONE();
    TPCON_TEST_EXACT_UPPER_TWO_BY_TWO_ONE_NORM();
    TPCON_TEST_EXACT_LOWER_TWO_BY_TWO_ONE_NORM();
    TPCON_TEST_EXACT_UPPER_THREE_BY_THREE_INFINITY_NORM();
}

#endif
