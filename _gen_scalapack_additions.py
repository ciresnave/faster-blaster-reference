"""
Generate and append missing ScaLAPACK operations to scalapack_reference.c
"""
import re

SCALAPACK_C = 'src/scalapack/scalapack_reference.c'

with open(SCALAPACK_C) as f:
    content = f.read()

# Get current p[sdcz] functions
current = set(re.findall(r'void\s+(p[sdcz][a-z]+_?)\s*\(', content))
print(f"Current unique ops: {len(current)}")

new_funcs = []

def add_func(code):
    # Extract function name
    m = re.search(r'void\s+(p[sdcz][a-z]+_)\s*\(', code)
    if m:
        fn = m.group(1)
        if fn not in current:
            new_funcs.append(code)
            current.add(fn)
            return True
    return False

# For each precision: (prefix, element_type, real_type, lapack_prefix)
PREC = [
    ('ps', 'float', 'float', 's'),
    ('pd', 'double', 'double', 'd'),
    ('pc', 'float _Complex', 'float', 'c'),
    ('pz', 'double _Complex', 'double', 'z'),
]
REAL_PREC = [
    ('ps', 'float', 'float', 's'),
    ('pd', 'double', 'double', 'd'),
]
CPLX_PREC = [
    ('pc', 'float _Complex', 'float', 'c'),
    ('pz', 'double _Complex', 'double', 'z'),
]

def rwork_extra(pre, ltype):
    if pre in ('pc', 'pz'):
        rt = 'float' if pre == 'pc' else 'double'
        return f', {rt} *rwork', ', rwork'
    return '', ''

def iwork_real(pre):
    if pre in ('ps', 'pd'):
        return ', int *iwork', ', iwork'
    return '', ''

# ===== BANDED GENERAL: gbtrf / gbtrs =====
for pre, ltype, rtype, lp in PREC:
    add_func(f"""FBR_EXPORT void {pre}gbtrf_(int *n, int *bwl, int *bwu, int *ja, int *desca, {ltype} *ab, int *lda, int *ipiv, {ltype} *work, int *lwork, int *info) {{
    (void)ja; (void)desca; (void)work; (void)lwork;
    {lp}getrf_(n, n, ab, lda, ipiv, info);
}}""")
    add_func(f"""FBR_EXPORT void {pre}gbtrs_(const char *trans, int *n, int *bwl, int *bwu, int *nrhs, const {ltype} *ab, int *lda, const int *ipiv, {ltype} *b, int *ib, int *jb, int *descb, {ltype} *work, int *lwork, int *info) {{
    (void)ib; (void)jb; (void)descb; (void)work; (void)lwork;
    int ldb = (*n > 1) ? *n : 1;
    {lp}getrs_(trans, n, nrhs, ab, lda, ipiv, b, &ldb, info);
}}""")

# ===== POSITIVE-DEFINITE BANDED: pbtrf / pbtrs =====
for pre, ltype, rtype, lp in PREC:
    add_func(f"""FBR_EXPORT void {pre}pbtrf_(const char *uplo, int *n, int *bw, int *ja, int *desca, {ltype} *ab, int *lda, {ltype} *work, int *lwork, int *info) {{
    (void)ja; (void)desca; (void)work; (void)lwork;
    {lp}potrf_(uplo, n, ab, lda, info);
}}""")
    add_func(f"""FBR_EXPORT void {pre}pbtrs_(const char *uplo, int *n, int *bw, int *nrhs, const {ltype} *ab, int *lda, {ltype} *b, int *ib, int *jb, int *descb, int *info) {{
    (void)ib; (void)jb; (void)descb;
    int ldb = (*n > 1) ? *n : 1;
    {lp}potrs_(uplo, n, nrhs, ab, lda, b, &ldb, info);
}}""")

# ===== POSITIVE-DEFINITE TRIDIAGONAL: pttrf / pttrs =====
for pre, ltype, rtype, lp in PREC:
    add_func(f"""FBR_EXPORT void {pre}pttrf_(int *n, {rtype} *d, {ltype} *e, int *ja, int *desca, {ltype} *work, int *lwork, int *info) {{
    (void)ja; (void)desca; (void)work; (void)lwork;
    {lp}pttrf_(n, d, e, info);
}}""")
    add_func(f"""FBR_EXPORT void {pre}pttrs_(const char *uplo, int *n, int *nrhs, const {rtype} *d, const {ltype} *e, {ltype} *b, int *ib, int *jb, int *descb, int *info) {{
    (void)ib; (void)jb; (void)descb;
    int ldb = (*n > 1) ? *n : 1;
    {lp}pttrs_(uplo, n, nrhs, d, e, b, &ldb, info);
}}""")

# ===== POSITIVE DEFINITE INVERSION: potri =====
for pre, ltype, rtype, lp in PREC:
    add_func(f"""FBR_EXPORT void {pre}potri_(const char *uplo, int *n, {ltype} *a, int *ia, int *ja, int *desca, int *info) {{
    (void)ia; (void)ja; (void)desca;
    int lda = (*n > 1) ? *n : 1;
    {lp}potri_(uplo, n, a, &lda, info);
}}""")

# ===== TRIANGULAR INVERSION: trtri =====
for pre, ltype, rtype, lp in PREC:
    add_func(f"""FBR_EXPORT void {pre}trtri_(const char *uplo, const char *diag, int *n, {ltype} *a, int *ia, int *ja, int *desca, int *info) {{
    (void)ia; (void)ja; (void)desca;
    int lda = (*n > 1) ? *n : 1;
    {lp}trtri_(uplo, diag, n, a, &lda, info);
}}""")

# ===== LEAST SQUARES: gels / gelsy / gelss =====
for pre, ltype, rtype, lp in PREC:
    add_func(f"""FBR_EXPORT void {pre}gels_(const char *trans, int *m, int *n, int *nrhs, {ltype} *a, int *ia, int *ja, int *desca, {ltype} *b, int *ib, int *jb, int *descb, {ltype} *work, int *lwork, int *info) {{
    (void)ia; (void)ja; (void)desca; (void)ib; (void)jb; (void)descb;
    int lda = (*m > 1) ? *m : 1;
    int ldb = (*m > *n ? *m : *n); if (ldb < 1) ldb = 1;
    {lp}gels_(trans, m, n, nrhs, a, &lda, b, &ldb, work, lwork, info);
}}""")
    # gelsy needs rwork for complex
    rw, rw_c = rwork_extra(pre, ltype)
    add_func(f"""FBR_EXPORT void {pre}gelsy_(int *m, int *n, int *nrhs, {ltype} *a, int *ia, int *ja, int *desca, int *jpvt, {rtype} *rcond, int *rank, {ltype} *b, int *ib, int *jb, int *descb, {ltype} *work, int *lwork{rw}, int *info) {{
    (void)ia; (void)ja; (void)desca; (void)ib; (void)jb; (void)descb;
    int lda = (*m > 1) ? *m : 1;
    int ldb = (*m > *n ? *m : *n); if (ldb < 1) ldb = 1;
    {lp}gelsy_(m, n, nrhs, a, &lda, b, &ldb, jpvt, rcond, rank, work, lwork{rw_c}, info);
}}""")
    add_func(f"""FBR_EXPORT void {pre}gelss_(int *m, int *n, int *nrhs, {ltype} *a, int *ia, int *ja, int *desca, {rtype} *s, {rtype} *rcond, int *rank, {ltype} *b, int *ib, int *jb, int *descb, {ltype} *work, int *lwork{rw}, int *info) {{
    (void)ia; (void)ja; (void)desca; (void)ib; (void)jb; (void)descb;
    int lda = (*m > 1) ? *m : 1;
    int ldb = (*m > *n ? *m : *n); if (ldb < 1) ldb = 1;
    {lp}gelss_(m, n, nrhs, a, &lda, b, &ldb, s, rcond, rank, work, lwork{rw_c}, info);
}}""")

# ===== SVD: gesvd / gesdd =====
for pre, ltype, rtype, lp in PREC:
    rw, rw_c = rwork_extra(pre, ltype)
    iw, iw_c = iwork_real(pre)
    add_func(f"""FBR_EXPORT void {pre}gesvd_(const char *jobu, const char *jobvt, int *m, int *n, {ltype} *a, int *ia, int *ja, int *desca, {rtype} *s, {ltype} *u, int *iu, int *ju, int *descu, {ltype} *vt, int *ivt, int *jvt, int *descvt, {ltype} *work, int *lwork{rw}, int *info) {{
    (void)ia;(void)ja;(void)desca;(void)iu;(void)ju;(void)descu;(void)ivt;(void)jvt;(void)descvt;
    int lda = (*m > 1) ? *m : 1;
    int ldu = (*m > 1) ? *m : 1;
    int ldvt = (*n > 1) ? *n : 1;
    {lp}gesvd_(jobu, jobvt, m, n, a, &lda, s, u, &ldu, vt, &ldvt, work, lwork{rw_c}, info);
}}""")
    add_func(f"""FBR_EXPORT void {pre}gesdd_(const char *jobz, int *m, int *n, {ltype} *a, int *ia, int *ja, int *desca, {rtype} *s, {ltype} *u, int *iu, int *ju, int *descu, {ltype} *vt, int *ivt, int *jvt, int *descvt, {ltype} *work, int *lwork{rw}{iw}, int *info) {{
    (void)ia;(void)ja;(void)desca;(void)iu;(void)ju;(void)descu;(void)ivt;(void)jvt;(void)descvt;
    int lda = (*m > 1) ? *m : 1;
    int ldu = (*m > 1) ? *m : 1;
    int ldvt = (*n > 1) ? *n : 1;
    {lp}gesdd_(jobz, m, n, a, &lda, s, u, &ldu, vt, &ldvt, work, lwork{rw_c}{iw_c}, info);
}}""")

# ===== EXPERT NONSYMMETRIC EIGENVALUE: geevx =====
for pre, ltype, rtype, lp in PREC:
    rw, rw_c = rwork_extra(pre, ltype)
    if pre in ('ps', 'pd'):
        add_func(f"""FBR_EXPORT void {pre}geevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, {ltype} *a, int *ia, int *ja, int *desca, {rtype} *wr, {rtype} *wi, {ltype} *vl, int *ilvl, int *jvl, int *descvl, {ltype} *vr, int *ilvr, int *jvr, int *descvr, int *ilo, int *ihi, {rtype} *scale, {rtype} *abnrm, {rtype} *rconde, {rtype} *rcondv, {ltype} *work, int *lwork, int *iwork, int *info) {{
    (void)ia;(void)ja;(void)desca;(void)ilvl;(void)jvl;(void)descvl;(void)ilvr;(void)jvr;(void)descvr;
    int lda = (*n > 1) ? *n : 1, ldvl = lda, ldvr = lda;
    {lp}geevx_(balanc, jobvl, jobvr, sense, n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, ilo, ihi, scale, abnrm, rconde, rcondv, work, lwork, iwork, info);
}}""")
    else:
        add_func(f"""FBR_EXPORT void {pre}geevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, {ltype} *a, int *ia, int *ja, int *desca, {ltype} *w, {ltype} *vl, int *ilvl, int *jvl, int *descvl, {ltype} *vr, int *ilvr, int *jvr, int *descvr, int *ilo, int *ihi, {rtype} *scale, {rtype} *abnrm, {rtype} *rconde, {rtype} *rcondv, {ltype} *work, int *lwork, {rtype} *rwork, int *info) {{
    (void)ia;(void)ja;(void)desca;(void)ilvl;(void)jvl;(void)descvl;(void)ilvr;(void)jvr;(void)descvr;
    int lda = (*n > 1) ? *n : 1, ldvl = lda, ldvr = lda;
    {lp}geevx_(balanc, jobvl, jobvr, sense, n, a, &lda, w, vl, &ldvl, vr, &ldvr, ilo, ihi, scale, abnrm, rconde, rcondv, work, lwork, rwork, info);
}}""")

# ===== ORTHOGONAL TRANSFORMS: orgrq/ungr q, orgql/ungql, orglq/unglq =====
for pre, ltype, rtype, lp in PREC:
    stem = 'org' if pre in ('ps', 'pd') else 'ung'
    var = 'orm' if pre in ('ps', 'pd') else 'unm'
    for v in ('rq', 'ql', 'lq'):
        add_func(f"""FBR_EXPORT void {pre}{stem}{v}_(int *m, int *n, int *k, {ltype} *a, int *ia, int *ja, int *desca, const {ltype} *tau, {ltype} *work, int *lwork, int *info) {{
    (void)ia; (void)ja; (void)desca;
    int lda = (*m > 1) ? *m : 1;
    {lp}{stem}{v}_(m, n, k, a, &lda, tau, work, lwork, info);
}}""")
    for v in ('ql', 'lq', 'rq'):
        add_func(f"""FBR_EXPORT void {pre}{var}{v}_(const char *side, const char *trans, int *m, int *n, int *k, const {ltype} *a, int *ia, int *ja, int *desca, const {ltype} *tau, {ltype} *c, int *ic, int *jc, int *descc, {ltype} *work, int *lwork, int *info) {{
    (void)ia; (void)ja; (void)desca; (void)ic; (void)jc; (void)descc;
    int lda = (*k > 1) ? *k : 1, ldc = (*m > 1) ? *m : 1;
    {lp}{var}{v}_(side, trans, m, n, k, a, &lda, tau, c, &ldc, work, lwork, info);
}}""")

# ===== EXPERT SYMMETRIC EIGENVALUE: syevx / heevx =====
for pre, ltype, rtype, lp in PREC:
    rw, rw_c = rwork_extra(pre, ltype)
    if pre in ('ps', 'pd'):
        add_func(f"""FBR_EXPORT void {pre}syevx_(const char *jobz, const char *range, const char *uplo, int *n, {ltype} *a, int *ia, int *ja, int *desca, {rtype} *vl, {rtype} *vu, int *il, int *iu, {rtype} *abstol, int *m, {rtype} *w, {ltype} *z, int *iz, int *jz, int *descz, {ltype} *work, int *lwork, int *iwork, int *ifail, int *info) {{
    (void)ia;(void)ja;(void)desca;(void)iz;(void)jz;(void)descz;
    int lda = (*n > 1) ? *n : 1, ldz = lda;
    {lp}syevx_(jobz, range, uplo, n, a, &lda, vl, vu, il, iu, abstol, m, w, z, &ldz, work, lwork, iwork, ifail, info);
}}""")
        add_func(f"""FBR_EXPORT void {pre}syevd_(const char *jobz, const char *uplo, int *n, {ltype} *a, int *ia, int *ja, int *desca, {rtype} *w, {ltype} *z, int *iz, int *jz, int *descz, {ltype} *work, int *lwork, int *iwork, int *liwork, int *info) {{
    (void)ia;(void)ja;(void)desca;(void)iz;(void)jz;(void)descz;
    int lda = (*n > 1) ? *n : 1, ldz = lda;
    {lp}syevd_(jobz, uplo, n, a, &lda, w, z, &ldz, work, lwork, iwork, liwork, info);
}}""")
    else:
        add_func(f"""FBR_EXPORT void {pre}heevx_(const char *jobz, const char *range, const char *uplo, int *n, {ltype} *a, int *ia, int *ja, int *desca, {rtype} *vl, {rtype} *vu, int *il, int *iu, {rtype} *abstol, int *m, {rtype} *w, {ltype} *z, int *iz, int *jz, int *descz, {ltype} *work, int *lwork, {rtype} *rwork, int *lrwork, int *iwork, int *liwork, int *ifail, int *info) {{
    (void)ia;(void)ja;(void)desca;(void)iz;(void)jz;(void)descz;
    int lda = (*n > 1) ? *n : 1, ldz = lda;
    {lp}heevx_(jobz, range, uplo, n, a, &lda, vl, vu, il, iu, abstol, m, w, z, &ldz, work, lwork, rwork, lrwork, iwork, liwork, ifail, info);
}}""")
        add_func(f"""FBR_EXPORT void {pre}heevd_(const char *jobz, const char *uplo, int *n, {ltype} *a, int *ia, int *ja, int *desca, {rtype} *w, {ltype} *z, int *iz, int *jz, int *descz, {ltype} *work, int *lwork, {rtype} *rwork, int *lrwork, int *iwork, int *liwork, int *info) {{
    (void)ia;(void)ja;(void)desca;(void)iz;(void)jz;(void)descz;
    int lda = (*n > 1) ? *n : 1, ldz = lda;
    {lp}heevd_(jobz, uplo, n, a, &lda, w, z, &ldz, work, lwork, rwork, lrwork, iwork, liwork, info);
}}""")

# ===== AUXILIARY: Equilibration =====
for pre, ltype, rtype, lp in PREC:
    add_func(f"""FBR_EXPORT void {pre}geequ_(int *m, int *n, const {ltype} *a, int *ia, int *ja, int *desca, {rtype} *r, {rtype} *c, {rtype} *rowcnd, {rtype} *colcnd, {rtype} *amax, int *info) {{
    (void)ia; (void)ja; (void)desca;
    int lda = (*m > 1) ? *m : 1;
    {lp}geequ_(m, n, a, &lda, r, c, rowcnd, colcnd, amax, info);
}}""")
    add_func(f"""FBR_EXPORT void {pre}poequ_(int *n, const {ltype} *a, int *ia, int *ja, int *desca, {rtype} *s, {rtype} *scond, {rtype} *amax, int *info) {{
    (void)ia; (void)ja; (void)desca;
    int lda = (*n > 1) ? *n : 1;
    {lp}poequ_(n, a, &lda, s, scond, amax, info);
}}""")

# ===== AUXILIARY: Condition Estimation =====
for pre, ltype, rtype, lp in PREC:
    rw, rw_c = rwork_extra(pre, ltype)
    iw, iw_c = iwork_real(pre)
    add_func(f"""FBR_EXPORT void {pre}gecon_(const char *norm, int *n, const {ltype} *a, int *ia, int *ja, int *desca, {rtype} *anorm, {rtype} *rcond, {ltype} *work, int *lwork{rw}{iw}, int *info) {{
    (void)ia; (void)ja; (void)desca; (void)lwork;
    int lda = (*n > 1) ? *n : 1;
    {lp}gecon_(norm, n, a, &lda, anorm, rcond, work{rw_c}{iw_c}, info);
}}""")
    add_func(f"""FBR_EXPORT void {pre}pocon_(const char *uplo, int *n, const {ltype} *a, int *ia, int *ja, int *desca, {rtype} *anorm, {rtype} *rcond, {ltype} *work, int *lwork{rw}{iw}, int *info) {{
    (void)ia; (void)ja; (void)desca; (void)lwork;
    int lda = (*n > 1) ? *n : 1;
    {lp}pocon_(uplo, n, a, &lda, anorm, rcond, work{rw_c}{iw_c}, info);
}}""")
    add_func(f"""FBR_EXPORT void {pre}trcon_(const char *norm, const char *uplo, const char *diag, int *n, const {ltype} *a, int *ia, int *ja, int *desca, {rtype} *rcond, {ltype} *work, int *lwork{rw}{iw}, int *info) {{
    (void)ia; (void)ja; (void)desca; (void)lwork;
    int lda = (*n > 1) ? *n : 1;
    {lp}trcon_(norm, uplo, diag, n, a, &lda, rcond, work{rw_c}{iw_c}, info);
}}""")

# ===== AUXILIARY: Error Bounds =====
for pre, ltype, rtype, lp in PREC:
    rw, rw_c = rwork_extra(pre, ltype)
    iw, iw_c = iwork_real(pre)
    add_func(f"""FBR_EXPORT void {pre}gerfs_(const char *trans, int *n, int *nrhs, const {ltype} *a, int *ia, int *ja, int *desca, const {ltype} *af, int *iaf, int *jaf, int *descaf, const int *ipiv, const {ltype} *b, int *ib, int *jb, int *descb, {ltype} *x, int *ix, int *jx, int *descx, {rtype} *ferr, {rtype} *berr, {ltype} *work, int *lwork{rw}{iw}, int *info) {{
    (void)ia;(void)ja;(void)desca;(void)iaf;(void)jaf;(void)descaf;
    (void)ib;(void)jb;(void)descb;(void)ix;(void)jx;(void)descx;(void)lwork;
    int lda = (*n > 1) ? *n : 1, ldaf = lda, ldb = lda, ldx = lda;
    {lp}gerfs_(trans, n, nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work{rw_c}{iw_c}, info);
}}""")
    add_func(f"""FBR_EXPORT void {pre}porfs_(const char *uplo, int *n, int *nrhs, const {ltype} *a, int *ia, int *ja, int *desca, const {ltype} *af, int *iaf, int *jaf, int *descaf, const {ltype} *b, int *ib, int *jb, int *descb, {ltype} *x, int *ix, int *jx, int *descx, {rtype} *ferr, {rtype} *berr, {ltype} *work, int *lwork{rw}{iw}, int *info) {{
    (void)ia;(void)ja;(void)desca;(void)iaf;(void)jaf;(void)descaf;
    (void)ib;(void)jb;(void)descb;(void)ix;(void)jx;(void)descx;(void)lwork;
    int lda = (*n > 1) ? *n : 1, ldaf = lda, ldb = lda, ldx = lda;
    {lp}porfs_(uplo, n, nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work{rw_c}{iw_c}, info);
}}""")
    add_func(f"""FBR_EXPORT void {pre}trrfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const {ltype} *a, int *ia, int *ja, int *desca, const {ltype} *b, int *ib, int *jb, int *descb, const {ltype} *x, int *ix, int *jx, int *descx, {rtype} *ferr, {rtype} *berr, {ltype} *work, int *lwork{rw}{iw}, int *info) {{
    (void)ia;(void)ja;(void)desca;(void)ib;(void)jb;(void)descb;(void)ix;(void)jx;(void)descx;(void)lwork;
    int lda = (*n > 1) ? *n : 1, ldb = lda, ldx = lda;
    {lp}trrfs_(uplo, trans, diag, n, nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work{rw_c}{iw_c}, info);
}}""")

# ===== PBLAS L1 MISSING: dot/dotu/dotc/amax/rot =====
for pre, ltype, rtype, lp in PREC:
    # pamax / piamax
    add_func(f"""FBR_EXPORT void {pre}amax_(int *n, {rtype} *amax, int *indx, const {ltype} *x, int *ix, int *jx, int *descx, int *incx) {{
    (void)ix; (void)jx; (void)descx;
    *amax = 0; *indx = 0;
    int nn = *n, inc = *incx;
    for (int i = 0; i < nn; i++) {{
        double v = __real__(x[i*inc]); if (v < 0) v = -v;
        double vi = __imag__(x[i*inc]); if (vi < 0) vi = -vi;
        double mag = v + vi;
        if (mag > *amax) {{ *amax = ({rtype})mag; *indx = i+1; }}
    }}
}}""")
    add_func(f"""FBR_EXPORT void {pre}iamax_(int *n, int *indx, const {ltype} *x, int *ix, int *jx, int *descx, int *incx) {{
    (void)ix; (void)jx; (void)descx;
    {rtype} amax = 0; *indx = 0;
    int nn = *n, inc = *incx;
    for (int i = 0; i < nn; i++) {{
        double v = __real__(x[i*inc]); if (v < 0) v = -v;
        double vi = __imag__(x[i*inc]); if (vi < 0) vi = -vi;
        double mag = v + vi;
        if (mag > amax) {{ amax = ({rtype})mag; *indx = i+1; }}
    }}
}}""")

for pre, ltype, rtype, lp in REAL_PREC:
    # psdot/pddot
    add_func(f"""FBR_EXPORT void {pre}dot_(int *n, {rtype} *dot, const {rtype} *x, int *ix, int *jx, int *descx, int *incx, const {rtype} *y, int *iy, int *jy, int *descy, int *incy) {{
    (void)ix;(void)jx;(void)descx;(void)iy;(void)jy;(void)descy;
    {rtype} s = 0;
    int nn = *n, xi = *incx, yi = *incy;
    for (int i = 0; i < nn; i++) s += x[i*xi] * y[i*yi];
    *dot = s;
}}""")
    # rot
    add_func(f"""FBR_EXPORT void {pre}rot_(int *n, {rtype} *x, int *ix, int *jx, int *descx, int *incx, {rtype} *y, int *iy, int *jy, int *descy, int *incy, {rtype} *c, {rtype} *s) {{
    (void)ix;(void)jx;(void)descx;(void)iy;(void)jy;(void)descy;
    int nn = *n, xi = *incx, yi = *incy;
    for (int i = 0; i < nn; i++) {{
        {rtype} tmp = (*c)*x[i*xi] + (*s)*y[i*yi];
        y[i*yi] = -(*s)*x[i*xi] + (*c)*y[i*yi];
        x[i*xi] = tmp;
    }}
}}""")

for pre, ltype, rtype, lp in CPLX_PREC:
    # pcdotu / pzdotu
    add_func(f"""FBR_EXPORT void {pre}dotu_(int *n, {ltype} *dotu, const {ltype} *x, int *ix, int *jx, int *descx, int *incx, const {ltype} *y, int *iy, int *jy, int *descy, int *incy) {{
    (void)ix;(void)jx;(void)descx;(void)iy;(void)jy;(void)descy;
    {ltype} s = 0;
    int nn = *n, xi = *incx, yi = *incy;
    for (int i = 0; i < nn; i++) s += x[i*xi] * y[i*yi];
    *dotu = s;
}}""")
    add_func(f"""FBR_EXPORT void {pre}dotc_(int *n, {ltype} *dotc, const {ltype} *x, int *ix, int *jx, int *descx, int *incx, const {ltype} *y, int *iy, int *jy, int *descy, int *incy) {{
    (void)ix;(void)jx;(void)descx;(void)iy;(void)jy;(void)descy;
    {ltype} s = 0;
    int nn = *n, xi = *incx, yi = *incy;
    for (int i = 0; i < nn; i++) s += __builtin_conjf(x[i*xi]) * y[i*yi];
    *dotc = s;
}}""")

# ===== PBLAS L2: ger/syr/syr2 =====
for pre, ltype, rtype, lp in PREC:
    rw, rw_c = rwork_extra(pre, ltype)
    add_func(f"""FBR_EXPORT void {pre}symv_(const char *uplo, int *n, {ltype} *alpha, const {ltype} *a, int *ia, int *ja, int *desca, const {ltype} *x, int *ix, int *jx, int *descx, int *incx, {ltype} *beta, {ltype} *y, int *iy, int *jy, int *descy, int *incy) {{
    (void)ia;(void)ja;(void)desca;(void)ix;(void)jx;(void)descx;(void)iy;(void)jy;(void)descy;
    int lda = (*n > 1) ? *n : 1;
    {lp}symv_(uplo, n, alpha, a, &lda, x, incx, beta, y, incy);
}}""")
    add_func(f"""FBR_EXPORT void {pre}syr_(const char *uplo, int *n, {rtype} *alpha, const {ltype} *x, int *ix, int *jx, int *descx, int *incx, {ltype} *a, int *ia, int *ja, int *desca) {{
    (void)ix;(void)jx;(void)descx;(void)ia;(void)ja;(void)desca;
    int lda = (*n > 1) ? *n : 1;
    {lp}syr_(uplo, n, alpha, x, incx, a, &lda);
}}""")
    add_func(f"""FBR_EXPORT void {pre}syr2_(const char *uplo, int *n, {ltype} *alpha, const {ltype} *x, int *ix, int *jx, int *descx, int *incx, const {ltype} *y, int *iy, int *jy, int *descy, int *incy, {ltype} *a, int *ia, int *ja, int *desca) {{
    (void)ix;(void)jx;(void)descx;(void)iy;(void)jy;(void)descy;(void)ia;(void)ja;(void)desca;
    int lda = (*n > 1) ? *n : 1;
    {lp}syr2_(uplo, n, alpha, x, incx, y, incy, a, &lda);
}}""")

for pre, ltype, rtype, lp in REAL_PREC:
    add_func(f"""FBR_EXPORT void {pre}ger_(int *m, int *n, {rtype} *alpha, const {rtype} *x, int *ix, int *jx, int *descx, int *incx, const {rtype} *y, int *iy, int *jy, int *descy, int *incy, {rtype} *a, int *ia, int *ja, int *desca) {{
    (void)ix;(void)jx;(void)descx;(void)iy;(void)jy;(void)descy;(void)ia;(void)ja;(void)desca;
    int lda = (*m > 1) ? *m : 1;
    {lp}ger_(m, n, alpha, x, incx, y, incy, a, &lda);
}}""")

for pre, ltype, rtype, lp in CPLX_PREC:
    add_func(f"""FBR_EXPORT void {pre}gerc_(int *m, int *n, {ltype} *alpha, const {ltype} *x, int *ix, int *jx, int *descx, int *incx, const {ltype} *y, int *iy, int *jy, int *descy, int *incy, {ltype} *a, int *ia, int *ja, int *desca) {{
    (void)ix;(void)jx;(void)descx;(void)iy;(void)jy;(void)descy;(void)ia;(void)ja;(void)desca;
    int lda = (*m > 1) ? *m : 1;
    {lp}gerc_(m, n, alpha, x, incx, y, incy, a, &lda);
}}""")
    add_func(f"""FBR_EXPORT void {pre}geru_(int *m, int *n, {ltype} *alpha, const {ltype} *x, int *ix, int *jx, int *descx, int *incx, const {ltype} *y, int *iy, int *jy, int *descy, int *incy, {ltype} *a, int *ia, int *ja, int *desca) {{
    (void)ix;(void)jx;(void)descx;(void)iy;(void)jy;(void)descy;(void)ia;(void)ja;(void)desca;
    int lda = (*m > 1) ? *m : 1;
    {lp}geru_(m, n, alpha, x, incx, y, incy, a, &lda);
}}""")
    add_func(f"""FBR_EXPORT void {pre}hemv_(const char *uplo, int *n, {ltype} *alpha, const {ltype} *a, int *ia, int *ja, int *desca, const {ltype} *x, int *ix, int *jx, int *descx, int *incx, {ltype} *beta, {ltype} *y, int *iy, int *jy, int *descy, int *incy) {{
    (void)ia;(void)ja;(void)desca;(void)ix;(void)jx;(void)descx;(void)iy;(void)jy;(void)descy;
    int lda = (*n > 1) ? *n : 1;
    {lp}hemv_(uplo, n, alpha, a, &lda, x, incx, beta, y, incy);
}}""")
    add_func(f"""FBR_EXPORT void {pre}her_(const char *uplo, int *n, {rtype} *alpha, const {ltype} *x, int *ix, int *jx, int *descx, int *incx, {ltype} *a, int *ia, int *ja, int *desca) {{
    (void)ix;(void)jx;(void)descx;(void)ia;(void)ja;(void)desca;
    int lda = (*n > 1) ? *n : 1;
    {lp}her_(uplo, n, alpha, x, incx, a, &lda);
}}""")
    add_func(f"""FBR_EXPORT void {pre}her2_(const char *uplo, int *n, {ltype} *alpha, const {ltype} *x, int *ix, int *jx, int *descx, int *incx, const {ltype} *y, int *iy, int *jy, int *descy, int *incy, {ltype} *a, int *ia, int *ja, int *desca) {{
    (void)ix;(void)jx;(void)descx;(void)iy;(void)jy;(void)descy;(void)ia;(void)ja;(void)desca;
    int lda = (*n > 1) ? *n : 1;
    {lp}her2_(uplo, n, alpha, x, incx, y, incy, a, &lda);
}}""")

print(f"\nNew functions to add: {len(new_funcs)}")

# Generate the additions file
additions = "\n\n/* ========================================================= */\n"
additions += "/* ADDITIONAL SCALAPACK OPERATIONS - Single-process LAPACK fallbacks */\n"
additions += "/* ========================================================= */\n\n"

for func in new_funcs:
    additions += "\nFBR_EXPORT " + func.strip().lstrip("FBR_EXPORT").strip() + "\n"

# Also generate no-underscore C aliases
no_under = "\n\n/* No-underscore aliases for new functions */\n"
for func in new_funcs:
    m = re.search(r'void\s+(p[sdcz][a-z]+_)\s*\(([^)]+)\)', func, re.DOTALL)
    if not m:
        continue
    fn_u = m.group(1)
    fn_c = fn_u[:-1]
    params_str = m.group(2)
    # Extract parameter names (last identifier before , or end)
    param_names = re.findall(r'(?:const\s+)?\S+\s*\*?\s*([a-zA-Z_][a-zA-Z0-9_]*)\s*(?:,|$)', params_str)
    if param_names:
        sig_clean = re.sub(r'\s+', ' ', params_str)
        no_under += f"\n/* {fn_c}: C alias */\nvoid {fn_c}({sig_clean}) {{ {fn_u}({', '.join(param_names)}); }}\n"

# Write additions to file
output_path = 'src/scalapack/scalapack_additions.c'
with open(output_path, 'w') as f:
    f.write('#include "fbr_export.h"\n')
    f.write('#include "scalapack_reference.h"\n')
    f.write('#include "blas_reference.h"\n')
    f.write('#include "lapack_computational_reference.h"\n')
    f.write('#include "lapack_drivers_reference.h"\n')
    f.write('#include "complex_math_builtins.h"\n')
    f.write('#include <string.h>\n\n')
    # Forward decls needed
    for lp in ['s','d','c','z']:
        f.write(f'extern void {lp}gels_(const char*, int*, int*, int*, void*, int*, void*, int*, void*, int*, int*);\n')
        f.write(f'extern void {lp}gelsy_(int*, int*, int*, void*, int*, void*, int*, int*, void*, int*, void*, int*, int*);\n')
        f.write(f'extern void {lp}gelss_(int*, int*, int*, void*, int*, void*, int*, void*, void*, int*, void*, int*, int*);\n')
        f.write(f'extern void {lp}pttrf_(int*, void*, void*, int*);\n')
        f.write(f'extern void {lp}pttrs_(const char*, int*, int*, const void*, const void*, void*, int*, int*);\n')
        f.write(f'extern void {lp}geevx_(const char*, const char*, const char*, const char*, int*, void*, int*, void*, void*, void*, int*, void*, int*, int*, int*, void*, void*, void*, void*, void*, int*, int*, int*);\n')
    f.write('\n')
    f.write(additions)
    f.write(no_under)

print(f"Written {output_path}")
print(f"New FBR_EXPORT count: {len(re.findall(r'FBR_EXPORT', additions))}")
