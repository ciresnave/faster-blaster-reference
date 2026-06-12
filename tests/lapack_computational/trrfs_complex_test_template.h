#if defined(TRRFS_LABEL) && defined(TRRFS_MATRIX_TYPE) && defined(TRRFS_REAL_TYPE) && defined(TRRFS_CALL) && defined(TRRFS_COMPLEX_ZERO) && defined(TRRFS_COMPLEX_ONE) && defined(TRRFS_COMPLEX_FOUR) && defined(TRRFS_REAL_ZERO) && defined(TRRFS_ASSERT_REAL_EQ)

static void TRRFS_TEST_INVALID_UPLO(void) {
    char uplo = 'X';
    char trans = 'N';
    char diag = 'N';
    int n = 1;
    int nrhs = 1;
    int lda = 1;
    int ldb = 1;
    int ldx = 1;
    int info = 123;
    TRRFS_REAL_TYPE rwork[1] = {TRRFS_REAL_ZERO};
    TRRFS_MATRIX_TYPE a[1] = {TRRFS_COMPLEX_FOUR};
    TRRFS_MATRIX_TYPE b[1] = {TRRFS_COMPLEX_FOUR};
    TRRFS_MATRIX_TYPE x[1] = {TRRFS_COMPLEX_ONE};
    TRRFS_REAL_TYPE ferr[1] = {(TRRFS_REAL_TYPE)-1};
    TRRFS_REAL_TYPE berr[1] = {(TRRFS_REAL_TYPE)-1};
    TRRFS_MATRIX_TYPE work[1] = {TRRFS_COMPLEX_ZERO};

    TEST_CASE(TRRFS_LABEL ": invalid uplo sets info=-1");
    TRRFS_CALL(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(info, -1, TRRFS_LABEL " invalid uplo info");
}

static void TRRFS_TEST_INVALID_TRANS(void) {
    char uplo = 'U';
    char trans = 'X';
    char diag = 'N';
    int n = 1;
    int nrhs = 1;
    int lda = 1;
    int ldb = 1;
    int ldx = 1;
    int info = 123;
    TRRFS_REAL_TYPE rwork[1] = {TRRFS_REAL_ZERO};
    TRRFS_MATRIX_TYPE a[1] = {TRRFS_COMPLEX_FOUR};
    TRRFS_MATRIX_TYPE b[1] = {TRRFS_COMPLEX_FOUR};
    TRRFS_MATRIX_TYPE x[1] = {TRRFS_COMPLEX_ONE};
    TRRFS_REAL_TYPE ferr[1] = {(TRRFS_REAL_TYPE)-1};
    TRRFS_REAL_TYPE berr[1] = {(TRRFS_REAL_TYPE)-1};
    TRRFS_MATRIX_TYPE work[1] = {TRRFS_COMPLEX_ZERO};

    TEST_CASE(TRRFS_LABEL ": invalid trans sets info=-2");
    TRRFS_CALL(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(info, -2, TRRFS_LABEL " invalid trans info");
}

static void TRRFS_TEST_INVALID_DIAG(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'X';
    int n = 1;
    int nrhs = 1;
    int lda = 1;
    int ldb = 1;
    int ldx = 1;
    int info = 123;
    TRRFS_REAL_TYPE rwork[1] = {TRRFS_REAL_ZERO};
    TRRFS_MATRIX_TYPE a[1] = {TRRFS_COMPLEX_FOUR};
    TRRFS_MATRIX_TYPE b[1] = {TRRFS_COMPLEX_FOUR};
    TRRFS_MATRIX_TYPE x[1] = {TRRFS_COMPLEX_ONE};
    TRRFS_REAL_TYPE ferr[1] = {(TRRFS_REAL_TYPE)-1};
    TRRFS_REAL_TYPE berr[1] = {(TRRFS_REAL_TYPE)-1};
    TRRFS_MATRIX_TYPE work[1] = {TRRFS_COMPLEX_ZERO};

    TEST_CASE(TRRFS_LABEL ": invalid diag sets info=-3");
    TRRFS_CALL(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(info, -3, TRRFS_LABEL " invalid diag info");
}

static void TRRFS_TEST_INVALID_N(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = -1;
    int nrhs = 1;
    int lda = 1;
    int ldb = 1;
    int ldx = 1;
    int info = 123;
    TRRFS_REAL_TYPE rwork[1] = {TRRFS_REAL_ZERO};
    TRRFS_MATRIX_TYPE a[1] = {TRRFS_COMPLEX_FOUR};
    TRRFS_MATRIX_TYPE b[1] = {TRRFS_COMPLEX_FOUR};
    TRRFS_MATRIX_TYPE x[1] = {TRRFS_COMPLEX_ONE};
    TRRFS_REAL_TYPE ferr[1] = {(TRRFS_REAL_TYPE)-1};
    TRRFS_REAL_TYPE berr[1] = {(TRRFS_REAL_TYPE)-1};
    TRRFS_MATRIX_TYPE work[1] = {TRRFS_COMPLEX_ZERO};

    TEST_CASE(TRRFS_LABEL ": invalid n sets info=-4");
    TRRFS_CALL(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(info, -4, TRRFS_LABEL " invalid n info");
}

static void TRRFS_TEST_INVALID_NRHS(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 1;
    int nrhs = -1;
    int lda = 1;
    int ldb = 1;
    int ldx = 1;
    int info = 123;
    TRRFS_REAL_TYPE rwork[1] = {TRRFS_REAL_ZERO};
    TRRFS_MATRIX_TYPE a[1] = {TRRFS_COMPLEX_FOUR};
    TRRFS_MATRIX_TYPE b[1] = {TRRFS_COMPLEX_FOUR};
    TRRFS_MATRIX_TYPE x[1] = {TRRFS_COMPLEX_ONE};
    TRRFS_REAL_TYPE ferr[1] = {(TRRFS_REAL_TYPE)-1};
    TRRFS_REAL_TYPE berr[1] = {(TRRFS_REAL_TYPE)-1};
    TRRFS_MATRIX_TYPE work[1] = {TRRFS_COMPLEX_ZERO};

    TEST_CASE(TRRFS_LABEL ": invalid nrhs sets info=-5");
    TRRFS_CALL(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(info, -5, TRRFS_LABEL " invalid nrhs info");
}

static void TRRFS_TEST_INVALID_LDA(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 2;
    int nrhs = 1;
    int lda = 1;
    int ldb = 2;
    int ldx = 2;
    int info = 123;
    TRRFS_REAL_TYPE rwork[2] = {TRRFS_REAL_ZERO, TRRFS_REAL_ZERO};
    TRRFS_MATRIX_TYPE a[2] = {TRRFS_COMPLEX_FOUR, TRRFS_COMPLEX_ZERO};
    TRRFS_MATRIX_TYPE b[2] = {TRRFS_COMPLEX_FOUR, TRRFS_COMPLEX_FOUR};
    TRRFS_MATRIX_TYPE x[2] = {TRRFS_COMPLEX_ONE, TRRFS_COMPLEX_ONE};
    TRRFS_REAL_TYPE ferr[1] = {(TRRFS_REAL_TYPE)-1};
    TRRFS_REAL_TYPE berr[1] = {(TRRFS_REAL_TYPE)-1};
    TRRFS_MATRIX_TYPE work[2] = {TRRFS_COMPLEX_ZERO, TRRFS_COMPLEX_ZERO};

    TEST_CASE(TRRFS_LABEL ": invalid lda sets info=-7");
    TRRFS_CALL(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(info, -7, TRRFS_LABEL " invalid lda info");
}

static void TRRFS_TEST_INVALID_LDB(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 2;
    int nrhs = 1;
    int lda = 2;
    int ldb = 1;
    int ldx = 2;
    int info = 123;
    TRRFS_REAL_TYPE rwork[2] = {TRRFS_REAL_ZERO, TRRFS_REAL_ZERO};
    TRRFS_MATRIX_TYPE a[4] = {TRRFS_COMPLEX_FOUR, TRRFS_COMPLEX_ZERO, TRRFS_COMPLEX_ZERO, TRRFS_COMPLEX_FOUR};
    TRRFS_MATRIX_TYPE b[2] = {TRRFS_COMPLEX_FOUR, TRRFS_COMPLEX_FOUR};
    TRRFS_MATRIX_TYPE x[2] = {TRRFS_COMPLEX_ONE, TRRFS_COMPLEX_ONE};
    TRRFS_REAL_TYPE ferr[1] = {(TRRFS_REAL_TYPE)-1};
    TRRFS_REAL_TYPE berr[1] = {(TRRFS_REAL_TYPE)-1};
    TRRFS_MATRIX_TYPE work[2] = {TRRFS_COMPLEX_ZERO, TRRFS_COMPLEX_ZERO};

    TEST_CASE(TRRFS_LABEL ": invalid ldb sets info=-9");
    TRRFS_CALL(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(info, -9, TRRFS_LABEL " invalid ldb info");
}

static void TRRFS_TEST_INVALID_LDX(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 2;
    int nrhs = 1;
    int lda = 2;
    int ldb = 2;
    int ldx = 1;
    int info = 123;
    TRRFS_REAL_TYPE rwork[2] = {TRRFS_REAL_ZERO, TRRFS_REAL_ZERO};
    TRRFS_MATRIX_TYPE a[4] = {TRRFS_COMPLEX_FOUR, TRRFS_COMPLEX_ZERO, TRRFS_COMPLEX_ZERO, TRRFS_COMPLEX_FOUR};
    TRRFS_MATRIX_TYPE b[2] = {TRRFS_COMPLEX_FOUR, TRRFS_COMPLEX_FOUR};
    TRRFS_MATRIX_TYPE x[2] = {TRRFS_COMPLEX_ONE, TRRFS_COMPLEX_ONE};
    TRRFS_REAL_TYPE ferr[1] = {(TRRFS_REAL_TYPE)-1};
    TRRFS_REAL_TYPE berr[1] = {(TRRFS_REAL_TYPE)-1};
    TRRFS_MATRIX_TYPE work[2] = {TRRFS_COMPLEX_ZERO, TRRFS_COMPLEX_ZERO};

    TEST_CASE(TRRFS_LABEL ": invalid ldx sets info=-11");
    TRRFS_CALL(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(info, -11, TRRFS_LABEL " invalid ldx info");
}

static void TRRFS_TEST_ZERO_SIZE(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 0;
    int nrhs = 1;
    int lda = 1;
    int ldb = 1;
    int ldx = 1;
    int info = -77;
    TRRFS_REAL_TYPE rwork[1] = {TRRFS_REAL_ZERO};
    TRRFS_MATRIX_TYPE a[1] = {TRRFS_COMPLEX_FOUR};
    TRRFS_MATRIX_TYPE b[1] = {TRRFS_COMPLEX_FOUR};
    TRRFS_MATRIX_TYPE x[1] = {TRRFS_COMPLEX_ONE};
    TRRFS_REAL_TYPE ferr[1] = {(TRRFS_REAL_TYPE)-1};
    TRRFS_REAL_TYPE berr[1] = {(TRRFS_REAL_TYPE)-1};
    TRRFS_MATRIX_TYPE work[1] = {TRRFS_COMPLEX_ZERO};

    TEST_CASE(TRRFS_LABEL ": n=0 quick return zeroes error bounds");
    TRRFS_CALL(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(info, 0, TRRFS_LABEL " n=0 info");
    TRRFS_ASSERT_REAL_EQ(ferr[0], TRRFS_REAL_ZERO, TRRFS_LABEL " n=0 ferr");
    TRRFS_ASSERT_REAL_EQ(berr[0], TRRFS_REAL_ZERO, TRRFS_LABEL " n=0 berr");
}

static void TRRFS_TEST_ONE_BY_ONE_EXACT(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 1;
    int nrhs = 1;
    int lda = 1;
    int ldb = 1;
    int ldx = 1;
    int info = -77;
    TRRFS_REAL_TYPE rwork[1] = {TRRFS_REAL_ZERO};
    TRRFS_MATRIX_TYPE a[1] = {TRRFS_COMPLEX_FOUR};
    TRRFS_MATRIX_TYPE b[1] = {TRRFS_COMPLEX_FOUR};
    TRRFS_MATRIX_TYPE x[1] = {TRRFS_COMPLEX_ONE};
    TRRFS_REAL_TYPE ferr[1] = {(TRRFS_REAL_TYPE)-1};
    TRRFS_REAL_TYPE berr[1] = {(TRRFS_REAL_TYPE)-1};
    TRRFS_MATRIX_TYPE work[1] = {TRRFS_COMPLEX_ZERO};

    TEST_CASE(TRRFS_LABEL ": exact 1x1 triangular refinement estimates zero error");
    TRRFS_CALL(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(info, 0, TRRFS_LABEL " 1x1 info");
    TRRFS_ASSERT_REAL_EQ(ferr[0], TRRFS_REAL_ZERO, TRRFS_LABEL " 1x1 ferr");
    TRRFS_ASSERT_REAL_EQ(berr[0], TRRFS_REAL_ZERO, TRRFS_LABEL " 1x1 berr");
}

static void TRRFS_TEST_SINGULAR_CORRECTION_SOLVE(void) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    int n = 1;
    int nrhs = 1;
    int lda = 1;
    int ldb = 1;
    int ldx = 1;
    int info = -77;
    TRRFS_REAL_TYPE rwork[1] = {TRRFS_REAL_ZERO};
    TRRFS_MATRIX_TYPE a[1] = {TRRFS_COMPLEX_ZERO};
    TRRFS_MATRIX_TYPE b[1] = {TRRFS_COMPLEX_ONE};
    TRRFS_MATRIX_TYPE x[1] = {TRRFS_COMPLEX_ZERO};
    TRRFS_REAL_TYPE ferr[1] = {(TRRFS_REAL_TYPE)-1};
    TRRFS_REAL_TYPE berr[1] = {(TRRFS_REAL_TYPE)-1};
    TRRFS_MATRIX_TYPE work[1] = {TRRFS_COMPLEX_ZERO};

    TEST_CASE(TRRFS_LABEL ": singular correction solve reports nested trtrs info");
    TRRFS_CALL(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    ASSERT_EQ_INT(info, 1, TRRFS_LABEL " singular correction solve info");
}

static void TRRFS_RUN_COMPLEX_TESTS(void) {
    TEST_SUITE(TRRFS_LABEL " basic");
    TRRFS_TEST_INVALID_UPLO();
    TRRFS_TEST_INVALID_TRANS();
    TRRFS_TEST_INVALID_DIAG();
    TRRFS_TEST_INVALID_N();
    TRRFS_TEST_INVALID_NRHS();
    TRRFS_TEST_INVALID_LDA();
    TRRFS_TEST_INVALID_LDB();
    TRRFS_TEST_INVALID_LDX();
    TRRFS_TEST_ZERO_SIZE();
    TRRFS_TEST_ONE_BY_ONE_EXACT();
    TRRFS_TEST_SINGULAR_CORRECTION_SOLVE();
}

#endif
