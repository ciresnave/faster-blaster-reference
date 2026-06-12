#if defined(PGESVD_LABEL) && defined(PGESVD_REAL_TYPE) && defined(PGESVD_CALL) && defined(PGESVD_ASSERT_REAL_EQ)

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
    PGESVD_REAL_TYPE a[1] = {0};
    PGESVD_REAL_TYPE s[1] = {0};
    PGESVD_REAL_TYPE u[1] = {0};
    PGESVD_REAL_TYPE vt[1] = {0};
    PGESVD_REAL_TYPE work[8] = {0};
    int lwork = 8;
    int info = 0;

    TEST_CASE(PGESVD_LABEL ": invalid jobu is rejected");
    PGESVD_CALL(&jobu, &jobvt, &m, &n, a, &ia, &ja, desca, s, u, &iu, &ju, descu, vt, &ivt, &jvt, descvt, work,
                &lwork, &info);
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
    PGESVD_REAL_TYPE a[1] = {0};
    PGESVD_REAL_TYPE s[1] = {0};
    PGESVD_REAL_TYPE u[1] = {0};
    PGESVD_REAL_TYPE vt[1] = {0};
    PGESVD_REAL_TYPE work[8] = {0};
    int lwork = 8;
    int info = 0;

    TEST_CASE(PGESVD_LABEL ": invalid jobvt is rejected");
    PGESVD_CALL(&jobu, &jobvt, &m, &n, a, &ia, &ja, desca, s, u, &iu, &ju, descu, vt, &ivt, &jvt, descvt, work,
                &lwork, &info);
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
    PGESVD_REAL_TYPE a[1] = {0};
    PGESVD_REAL_TYPE s[1] = {0};
    PGESVD_REAL_TYPE u[1] = {0};
    PGESVD_REAL_TYPE vt[1] = {0};
    PGESVD_REAL_TYPE work[8] = {0};
    int lwork = 8;
    int info = 0;

    TEST_CASE(PGESVD_LABEL ": negative m is rejected");
    PGESVD_CALL(&jobu, &jobvt, &m, &n, a, &ia, &ja, desca, s, u, &iu, &ju, descu, vt, &ivt, &jvt, descvt, work,
                &lwork, &info);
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
    PGESVD_REAL_TYPE a[1] = {0};
    PGESVD_REAL_TYPE s[1] = {0};
    PGESVD_REAL_TYPE u[1] = {0};
    PGESVD_REAL_TYPE vt[1] = {0};
    PGESVD_REAL_TYPE work[8] = {0};
    int lwork = 8;
    int info = 0;

    TEST_CASE(PGESVD_LABEL ": negative n is rejected");
    PGESVD_CALL(&jobu, &jobvt, &m, &n, a, &ia, &ja, desca, s, u, &iu, &ju, descu, vt, &ivt, &jvt, descvt, work,
                &lwork, &info);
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
    PGESVD_REAL_TYPE a[1] = {0};
    PGESVD_REAL_TYPE s[1] = {0};
    PGESVD_REAL_TYPE u[1] = {0};
    PGESVD_REAL_TYPE vt[1] = {0};
    PGESVD_REAL_TYPE work[1] = {0};
    int lwork = 0;
    int info = 0;

    TEST_CASE(PGESVD_LABEL ": short lwork is rejected");
    PGESVD_CALL(&jobu, &jobvt, &m, &n, a, &ia, &ja, desca, s, u, &iu, &ju, descu, vt, &ivt, &jvt, descvt, work,
                &lwork, &info);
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
    PGESVD_REAL_TYPE a[4] = {0};
    PGESVD_REAL_TYPE s[2] = {0};
    PGESVD_REAL_TYPE u[1] = {0};
    PGESVD_REAL_TYPE vt[1] = {0};
    PGESVD_REAL_TYPE work[1] = {0};
    int lwork = -1;
    int info = 0;

    TEST_CASE(PGESVD_LABEL ": workspace query reports positive size");
    PGESVD_CALL(&jobu, &jobvt, &m, &n, a, &ia, &ja, desca, s, u, &iu, &ju, descu, vt, &ivt, &jvt, descvt, work,
                &lwork, &info);
    ASSERT_EQ_INT(info, 0, PGESVD_LABEL " workspace query info");
    ASSERT_TRUE(work[0] > (PGESVD_REAL_TYPE)0, PGESVD_LABEL " workspace query size");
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
    PGESVD_REAL_TYPE a[1] = {0};
    PGESVD_REAL_TYPE s[1] = {(PGESVD_REAL_TYPE)-1};
    PGESVD_REAL_TYPE u[1] = {0};
    PGESVD_REAL_TYPE vt[1] = {0};
    PGESVD_REAL_TYPE work[1] = {0};
    int lwork = 1;
    int info = 0;

    TEST_CASE(PGESVD_LABEL ": zero-size quick return succeeds");
    PGESVD_CALL(&jobu, &jobvt, &m, &n, a, &ia, &ja, desca, s, u, &iu, &ju, descu, vt, &ivt, &jvt, descvt, work,
                &lwork, &info);
    ASSERT_EQ_INT(info, 0, PGESVD_LABEL " zero-size info");
    PGESVD_ASSERT_REAL_EQ(s[0], (PGESVD_REAL_TYPE)-1, 1e-6);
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
    PGESVD_REAL_TYPE a[4] = {
        (PGESVD_REAL_TYPE)3.0, (PGESVD_REAL_TYPE)0.0,
        (PGESVD_REAL_TYPE)0.0, (PGESVD_REAL_TYPE)2.0
    };
    PGESVD_REAL_TYPE s[2] = {0, 0};
    PGESVD_REAL_TYPE u[1] = {0};
    PGESVD_REAL_TYPE vt[1] = {0};
    PGESVD_REAL_TYPE work[64] = {0};
    int lwork = 64;
    int info = 0;

    TEST_CASE(PGESVD_LABEL ": diagonal 2x2 matrix yields expected singular values");
    PGESVD_CALL(&jobu, &jobvt, &m, &n, a, &ia, &ja, desca, s, u, &iu, &ju, descu, vt, &ivt, &jvt, descvt, work,
                &lwork, &info);
    ASSERT_EQ_INT(info, 0, PGESVD_LABEL " diagonal 2x2 info");
    PGESVD_ASSERT_REAL_EQ(s[0], (PGESVD_REAL_TYPE)3.0, 1e-4);
    PGESVD_ASSERT_REAL_EQ(s[1], (PGESVD_REAL_TYPE)2.0, 1e-4);
}

static void PGESVD_RUN_REAL_TESTS(void) {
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