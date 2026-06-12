#if defined(PGESVD_LABEL) && defined(PGESVD_REAL_TYPE) && defined(PGESVD_COMPLEX_TYPE) && defined(PGESVD_CALL) && defined(PGESVD_VALUE) && defined(PGESVD_QUERY_VALUE)

static void PGESVD_TEST_INVALID_JOBU(void) {
    char jobu = 'X';
    char jobvt = 'N';
    int m = 1;
    int n = 1;
    int ia = 1;
    int ja = 1;
    int iu = 1;
    int ju = 1;
    int ivt = 1;
    int jvt = 1;
    int desca[9] = {0};
    int descu[9] = {0};
    int descvt[9] = {0};
    PGESVD_COMPLEX_TYPE a[1] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_REAL_TYPE s[1] = {0};
    PGESVD_COMPLEX_TYPE u[1] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_COMPLEX_TYPE vt[1] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_COMPLEX_TYPE work[8] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_REAL_TYPE rwork[8] = {0};
    int lwork = 8;
    int info = 0;

    TEST_CASE(PGESVD_LABEL ": invalid jobu is rejected");
    PGESVD_CALL(&jobu, &jobvt, &m, &n, a, &ia, &ja, desca, s, u, &iu, &ju, descu, vt, &ivt, &jvt, descvt, work,
                &lwork, rwork, &info);
    ASSERT_EQ_INT(info, -1, PGESVD_LABEL " invalid jobu info");
}

static void PGESVD_TEST_INVALID_JOBVT(void) {
    char jobu = 'N';
    char jobvt = 'X';
    int m = 1;
    int n = 1;
    int ia = 1;
    int ja = 1;
    int iu = 1;
    int ju = 1;
    int ivt = 1;
    int jvt = 1;
    int desca[9] = {0};
    int descu[9] = {0};
    int descvt[9] = {0};
    PGESVD_COMPLEX_TYPE a[1] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_REAL_TYPE s[1] = {0};
    PGESVD_COMPLEX_TYPE u[1] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_COMPLEX_TYPE vt[1] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_COMPLEX_TYPE work[8] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_REAL_TYPE rwork[8] = {0};
    int lwork = 8;
    int info = 0;

    TEST_CASE(PGESVD_LABEL ": invalid jobvt is rejected");
    PGESVD_CALL(&jobu, &jobvt, &m, &n, a, &ia, &ja, desca, s, u, &iu, &ju, descu, vt, &ivt, &jvt, descvt, work,
                &lwork, rwork, &info);
    ASSERT_EQ_INT(info, -2, PGESVD_LABEL " invalid jobvt info");
}

static void PGESVD_TEST_INVALID_M(void) {
    char jobu = 'N';
    char jobvt = 'N';
    int m = -1;
    int n = 1;
    int ia = 1;
    int ja = 1;
    int iu = 1;
    int ju = 1;
    int ivt = 1;
    int jvt = 1;
    int desca[9] = {0};
    int descu[9] = {0};
    int descvt[9] = {0};
    PGESVD_COMPLEX_TYPE a[1] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_REAL_TYPE s[1] = {0};
    PGESVD_COMPLEX_TYPE u[1] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_COMPLEX_TYPE vt[1] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_COMPLEX_TYPE work[8] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_REAL_TYPE rwork[8] = {0};
    int lwork = 8;
    int info = 0;

    TEST_CASE(PGESVD_LABEL ": negative m is rejected");
    PGESVD_CALL(&jobu, &jobvt, &m, &n, a, &ia, &ja, desca, s, u, &iu, &ju, descu, vt, &ivt, &jvt, descvt, work,
                &lwork, rwork, &info);
    ASSERT_EQ_INT(info, -3, PGESVD_LABEL " negative m info");
}

static void PGESVD_TEST_INVALID_N(void) {
    char jobu = 'N';
    char jobvt = 'N';
    int m = 1;
    int n = -1;
    int ia = 1;
    int ja = 1;
    int iu = 1;
    int ju = 1;
    int ivt = 1;
    int jvt = 1;
    int desca[9] = {0};
    int descu[9] = {0};
    int descvt[9] = {0};
    PGESVD_COMPLEX_TYPE a[1] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_REAL_TYPE s[1] = {0};
    PGESVD_COMPLEX_TYPE u[1] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_COMPLEX_TYPE vt[1] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_COMPLEX_TYPE work[8] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_REAL_TYPE rwork[8] = {0};
    int lwork = 8;
    int info = 0;

    TEST_CASE(PGESVD_LABEL ": negative n is rejected");
    PGESVD_CALL(&jobu, &jobvt, &m, &n, a, &ia, &ja, desca, s, u, &iu, &ju, descu, vt, &ivt, &jvt, descvt, work,
                &lwork, rwork, &info);
    ASSERT_EQ_INT(info, -4, PGESVD_LABEL " negative n info");
}

static void PGESVD_TEST_INVALID_LWORK(void) {
    char jobu = 'N';
    char jobvt = 'N';
    int m = 1;
    int n = 1;
    int ia = 1;
    int ja = 1;
    int iu = 1;
    int ju = 1;
    int ivt = 1;
    int jvt = 1;
    int desca[9] = {0};
    int descu[9] = {0};
    int descvt[9] = {0};
    PGESVD_COMPLEX_TYPE a[1] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_REAL_TYPE s[1] = {0};
    PGESVD_COMPLEX_TYPE u[1] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_COMPLEX_TYPE vt[1] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_COMPLEX_TYPE work[1] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_REAL_TYPE rwork[8] = {0};
    int lwork = 0;
    int info = 0;

    TEST_CASE(PGESVD_LABEL ": short lwork is rejected");
    PGESVD_CALL(&jobu, &jobvt, &m, &n, a, &ia, &ja, desca, s, u, &iu, &ju, descu, vt, &ivt, &jvt, descvt, work,
                &lwork, rwork, &info);
    ASSERT_EQ_INT(info, -13, PGESVD_LABEL " invalid lwork info");
}

static void PGESVD_TEST_WORKSPACE_QUERY(void) {
    char jobu = 'N';
    char jobvt = 'N';
    int m = 2;
    int n = 2;
    int ia = 1;
    int ja = 1;
    int iu = 1;
    int ju = 1;
    int ivt = 1;
    int jvt = 1;
    int desca[9] = {0};
    int descu[9] = {0};
    int descvt[9] = {0};
    PGESVD_COMPLEX_TYPE a[4] = {
        PGESVD_VALUE(0.0, 0.0), PGESVD_VALUE(0.0, 0.0),
        PGESVD_VALUE(0.0, 0.0), PGESVD_VALUE(0.0, 0.0)
    };
    PGESVD_REAL_TYPE s[2] = {0};
    PGESVD_COMPLEX_TYPE u[1] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_COMPLEX_TYPE vt[1] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_COMPLEX_TYPE work[1] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_REAL_TYPE rwork[8] = {0};
    int lwork = -1;
    int info = 0;

    TEST_CASE(PGESVD_LABEL ": workspace query reports positive size");
    PGESVD_CALL(&jobu, &jobvt, &m, &n, a, &ia, &ja, desca, s, u, &iu, &ju, descu, vt, &ivt, &jvt, descvt, work,
                &lwork, rwork, &info);
    ASSERT_EQ_INT(info, 0, PGESVD_LABEL " workspace query info");
    ASSERT_TRUE(PGESVD_QUERY_VALUE(work) > (PGESVD_REAL_TYPE)0, PGESVD_LABEL " workspace query size");
}

static void PGESVD_TEST_ZERO_SIZE(void) {
    char jobu = 'N';
    char jobvt = 'N';
    int m = 0;
    int n = 0;
    int ia = 1;
    int ja = 1;
    int iu = 1;
    int ju = 1;
    int ivt = 1;
    int jvt = 1;
    int desca[9] = {0};
    int descu[9] = {0};
    int descvt[9] = {0};
    PGESVD_COMPLEX_TYPE a[1] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_REAL_TYPE s[1] = {(PGESVD_REAL_TYPE)-1};
    PGESVD_COMPLEX_TYPE u[1] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_COMPLEX_TYPE vt[1] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_COMPLEX_TYPE work[1] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_REAL_TYPE rwork[8] = {0};
    int lwork = 1;
    int info = 0;

    TEST_CASE(PGESVD_LABEL ": zero-size quick return succeeds");
    PGESVD_CALL(&jobu, &jobvt, &m, &n, a, &ia, &ja, desca, s, u, &iu, &ju, descu, vt, &ivt, &jvt, descvt, work,
                &lwork, rwork, &info);
    ASSERT_EQ_INT(info, 0, PGESVD_LABEL " zero-size info");
    ASSERT_EQ_DBL((double)s[0], -1.0, 1e-12, PGESVD_LABEL " zero-size S preservation");
}

static void PGESVD_TEST_DIAGONAL_SINGULAR_VALUES(void) {
    char jobu = 'N';
    char jobvt = 'N';
    int m = 2;
    int n = 2;
    int ia = 1;
    int ja = 1;
    int iu = 1;
    int ju = 1;
    int ivt = 1;
    int jvt = 1;
    int desca[9] = {0};
    int descu[9] = {0};
    int descvt[9] = {0};
    PGESVD_COMPLEX_TYPE a[4] = {
        PGESVD_VALUE(3.0, 0.0), PGESVD_VALUE(0.0, 0.0),
        PGESVD_VALUE(0.0, 0.0), PGESVD_VALUE(2.0, 0.0)
    };
    PGESVD_REAL_TYPE s[2] = {0};
    PGESVD_COMPLEX_TYPE u[1] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_COMPLEX_TYPE vt[1] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_COMPLEX_TYPE work[64] = {PGESVD_VALUE(0.0, 0.0)};
    PGESVD_REAL_TYPE rwork[16] = {0};
    int lwork = 64;
    int info = 0;

    TEST_CASE(PGESVD_LABEL ": diagonal 2x2 matrix yields expected singular values");
    PGESVD_CALL(&jobu, &jobvt, &m, &n, a, &ia, &ja, desca, s, u, &iu, &ju, descu, vt, &ivt, &jvt, descvt, work,
                &lwork, rwork, &info);
    ASSERT_EQ_INT(info, 0, PGESVD_LABEL " diagonal 2x2 info");
    ASSERT_EQ_DBL((double)s[0], 3.0, 1e-4, PGESVD_LABEL " sigma_0 mismatch");
    ASSERT_EQ_DBL((double)s[1], 2.0, 1e-4, PGESVD_LABEL " sigma_1 mismatch");
}

static void PGESVD_RUN_COMPLEX_TESTS(void) {
    TEST_SUITE(PGESVD_LABEL " basic");
    PGESVD_TEST_INVALID_JOBU();
    PGESVD_TEST_INVALID_JOBVT();
    PGESVD_TEST_INVALID_M();
    PGESVD_TEST_INVALID_N();
    PGESVD_TEST_INVALID_LWORK();
    PGESVD_TEST_WORKSPACE_QUERY();
    PGESVD_TEST_ZERO_SIZE();
    PGESVD_TEST_DIAGONAL_SINGULAR_VALUES();
}

#endif