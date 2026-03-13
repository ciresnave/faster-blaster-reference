"""
Generate missing ScaLAPACK implementations for scalapack_reference.c
Appends to the existing file.
"""
import re

with open('src/scalapack/scalapack_reference.c') as f:
    content = f.read()

# Get all currently defined p[sdcz]..._  functions
current = set(re.findall(r'void\s+(p[sdcz][a-z]+_)\s*\(', content))
print(f"Current p[sdcz] ops: {len(current)}")

# Also check for BLACS functions
blacs_current = set(re.findall(r'void\s+(blacs_[a-z]+_|numroc_|descinit_)\s*\(', content))
print(f"BLACS/utility: {blacs_current}")

# Missing operations to implement, with their signatures and LAPACK equivalents
# Format: (name_, signature, body)
missing_funcs = []

# ===== ScaLAPACK BANDED OPERATIONS =====
# gbtrf/gbtrs - general banded
for pre, ltype, zero in [('ps','float','0.0f'), ('pd','double','0.0'), ('pc','float _Complex','0.0f'), ('pz','double _Complex','0.0')]:
    rtype = 'float' if pre in ('ps','pc') else 'double'
    lap_pre = {'ps':'s','pd':'d','pc':'c','pz':'z'}[pre]
    
    if f'{pre}gbtrf_' not in current:
        missing_funcs.append(f"""
FBR_EXPORT void {pre}gbtrf_(int *n, int *bwl, int *bwu, int *ja, int *desca, {ltype} *ab, int *lda, int *ipiv, {ltype} *work, int *lwork, int *info) {{
    (void)ja; (void)desca; (void)work; (void)lwork;
    int kl = *bwl, ku = *bwu;
    int ldab = 2*kl + ku + 1;
    (void)ldab;
    {lap_pre}getrf_(n, n, ab, lda, ipiv, info);
}}""")

    if f'{pre}gbtrs_' not in current:
        missing_funcs.append(f"""
FBR_EXPORT void {pre}gbtrs_(const char *trans, int *n, int *bwl, int *bwu, int *nrhs, {ltype} *ab, int *lda, int *ipiv, {ltype} *b, int *ib, int *jb, int *descb, {ltype} *work, int *lwork, int *info) {{
    (void)ib; (void)jb; (void)descb; (void)work; (void)lwork;
    int ldb = *n;
    {lap_pre}getrs_(trans, n, nrhs, ab, lda, ipiv, b, &ldb, info);
}}""")

    # pbtrf/pbtrs - symmetric banded
    if f'{pre}pbtrf_' not in current:
        missing_funcs.append(f"""
FBR_EXPORT void {pre}pbtrf_(const char *uplo, int *n, int *bw, int *ja, int *desca, {ltype} *ab, int *lda, {ltype} *work, int *lwork, int *info) {{
    (void)ja; (void)desca; (void)work; (void)lwork;
    {lap_pre}potrf_(uplo, n, ab, lda, info);
}}""")

    if f'{pre}pbtrs_' not in current:
        missing_funcs.append(f"""
FBR_EXPORT void {pre}pbtrs_(const char *uplo, int *n, int *bw, int *nrhs, const {ltype} *ab, int *lda, {ltype} *b, int *ib, int *jb, int *descb, int *info) {{
    (void)ib; (void)jb; (void)descb;
    int ldb = *n;
    {lap_pre}potrs_(uplo, n, nrhs, ab, lda, b, &ldb, info);
}}""")

    # pttrf/pttrs - positive definite tridiagonal  
    if f'{pre}pttrf_' not in current:
        missing_funcs.append(f"""
FBR_EXPORT void {pre}pttrf_(int *n, {rtype} *d, {ltype} *e, int *ja, int *desca, {ltype} *work, int *lwork, int *info) {{
    (void)ja; (void)desca; (void)work; (void)lwork;
    {lap_pre}pttrf_(n, d, e, info);
}}""")

    if f'{pre}pttrs_' not in current:
        missing_funcs.append(f"""
FBR_EXPORT void {pre}pttrs_(const char *uplo, int *n, int *nrhs, const {rtype} *d, const {ltype} *e, {ltype} *b, int *ib, int *jb, int *descb, int *info) {{
    (void)ib; (void)jb; (void)descb;
    int ldb = *n;
    {lap_pre}pttrs_(uplo, n, nrhs, d, e, b, &ldb, info);
}}""")

    # potri/trtri - matrix inversion
    if f'{pre}potri_' not in current:
        missing_funcs.append(f"""
FBR_EXPORT void {pre}potri_(const char *uplo, int *n, {ltype} *a, int *ia, int *ja, int *desca, int *info) {{
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    {lap_pre}potri_(uplo, n, a, &lda, info);
}}""")

    if f'{pre}trtri_' not in current:
        missing_funcs.append(f"""
FBR_EXPORT void {pre}trtri_(const char *uplo, const char *diag, int *n, {ltype} *a, int *ia, int *ja, int *desca, int *info) {{
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    {lap_pre}trtri_(uplo, diag, n, a, &lda, info);
}}""")

    # gelsy - least squares with rank-revealing QR
    if f'{pre}gelsy_' not in current:
        missing_funcs.append(f"""
FBR_EXPORT void {pre}gelsy_(int *m, int *n, int *nrhs, {ltype} *a, int *ia, int *ja, int *desca, int *jpvt, {rtype} *rcond, int *rank, {ltype} *b, int *ib, int *jb, int *descb, {ltype} *work, int *lwork, int *info) {{
    (void)ia; (void)ja; (void)desca; (void)ib; (void)jb; (void)descb;
    int lda = (*m > 1) ? *m : 1, ldb = (*m > *n ? *m : *n); ldb = ldb > 1 ? ldb : 1;
    {lap_pre}gelsy_(m, n, nrhs, a, &lda, b, &ldb, jpvt, rcond, rank, work, lwork, info);
}}""")

    # gelss - least squares via SVD
    if f'{pre}gelss_' not in current:
        rwork_param = '' if pre in ('ps','pd') else f', {rtype} *rwork'
        rwork_pass = '' if pre in ('ps','pd') else ', rwork'
        missing_funcs.append(f"""
FBR_EXPORT void {pre}gelss_(int *m, int *n, int *nrhs, {ltype} *a, int *ia, int *ja, int *desca, {rtype} *s, {rtype} *rcond, int *rank, {ltype} *b, int *ib, int *jb, int *descb, {ltype} *work, int *lwork{rwork_param}, int *info) {{
    (void)ia; (void)ja; (void)desca; (void)ib; (void)jb; (void)descb;
    int lda = (*m > 1) ? *m : 1, ldb = (*m > *n ? *m : *n); ldb = ldb > 1 ? ldb : 1;
    {lap_pre}gelss_(m, n, nrhs, a, &lda, b, &ldb, s, rcond, rank, work, lwork{rwork_pass}, info);
}}""")

    # gels - basic least squares
    if f'{pre}gels_' not in current:
        missing_funcs.append(f"""
FBR_EXPORT void {pre}gels_(const char *trans, int *m, int *n, int *nrhs, {ltype} *a, int *ia, int *ja, int *desca, {ltype} *b, int *ib, int *jb, int *descb, {ltype} *work, int *lwork, int *info) {{
    (void)ia; (void)ja; (void)desca; (void)ib; (void)jb; (void)descb;
    int lda = (*m > 1) ? *m : 1, ldb = (*m > *n ? *m : *n); ldb = ldb > 1 ? ldb : 1;
    {lap_pre}gels_(trans, m, n, nrhs, a, &lda, b, &ldb, work, lwork, info);
}}""")

    # gesvd - SVD
    if f'{pre}gesvd_' not in current:
        rwork_part = '' if pre in ('ps','pd') else f', {rtype} *rwork'
        rwork_call = '' if pre in ('ps','pd') else ', rwork'
        missing_funcs.append(f"""
FBR_EXPORT void {pre}gesvd_(const char *jobu, const char *jobvt, int *m, int *n, {ltype} *a, int *ia, int *ja, int *desca, {rtype} *s, {ltype} *u, int *iu, int *ju, int *descu, {ltype} *vt, int *ivt, int *jvt, int *descvt, {ltype} *work, int *lwork{rwork_part}, int *info) {{
    (void)ia; (void)ja; (void)desca; (void)iu; (void)ju; (void)descu; (void)ivt; (void)jvt; (void)descvt;
    int lda = (*m > 1) ? *m : 1;
    int ldu = (*m > 1) ? *m : 1;
    int ldvt = (*n > 1) ? *n : 1;
    {lap_pre}gesvd_(jobu, jobvt, m, n, a, &lda, s, u, &ldu, vt, &ldvt, work, lwork{rwork_call}, info);
}}""")

    # gesdd - SVD divide and conquer
    if f'{pre}gesdd_' not in current:
        rwork_part = '' if pre in ('ps','pd') else f', {rtype} *rwork'
        rwork_call = '' if pre in ('ps','pd') else ', rwork'
        iwork_part = '' if pre not in ('ps','pd') else ', int *iwork'
        iwork_call = '' if pre not in ('ps','pd') else ', iwork'
        missing_funcs.append(f"""
FBR_EXPORT void {pre}gesdd_(const char *jobz, int *m, int *n, {ltype} *a, int *ia, int *ja, int *desca, {rtype} *s, {ltype} *u, int *iu, int *ju, int *descu, {ltype} *vt, int *ivt, int *jvt, int *descvt, {ltype} *work, int *lwork{rwork_part}{iwork_part}, int *info) {{
    (void)ia; (void)ja; (void)desca; (void)iu; (void)ju; (void)descu; (void)ivt; (void)jvt; (void)descvt;
    int lda = (*m > 1) ? *m : 1;
    int ldu = (*m > 1) ? *m : 1;
    int ldvt = (*n > 1) ? *n : 1;
    {lap_pre}gesdd_(jobz, m, n, a, &lda, s, u, &ldu, vt, &ldvt, work, lwork{rwork_call}{iwork_call}, info);
}}""")

    # geevx - expert nonsymmetric eigenvalue
    if f'{pre}geevx_' not in current:
        rwork_part = '' if pre in ('ps','pd') else f', {rtype} *rwork'
        rwork_call = '' if pre in ('ps','pd') else ', rwork'
        wr_part = '' if pre in ('pc','pz') else f', {rtype} *wr, {rtype} *wi'
        wr_call = '' if pre in ('pc','pz') else ', wr, wi'
        w_part = '' if pre in ('ps','pd') else f', {ltype} *w'
        w_call = '' if pre in ('ps','pd') else ', w'
        if pre in ('ps','pd'):
            missing_funcs.append(f"""
FBR_EXPORT void {pre}geevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, {ltype} *a, int *ia, int *ja, int *desca, {rtype} *wr, {rtype} *wi, {ltype} *vl, int *ilvl, int *jvl, int *descvl, {ltype} *vr, int *ilvr, int *jvr, int *descvr, int *ilo, int *ihi, {rtype} *scale, {rtype} *abnrm, {rtype} *rconde, {rtype} *rcondv, {ltype} *work, int *lwork, int *iwork, int *info) {{
    (void)ia;(void)ja;(void)desca;(void)ilvl;(void)jvl;(void)descvl;(void)ilvr;(void)jvr;(void)descvr;
    int lda = (*n > 1) ? *n : 1;
    int ldvl = (*n > 1) ? *n : 1;
    int ldvr = (*n > 1) ? *n : 1;
    {lap_pre}geevx_(balanc, jobvl, jobvr, sense, n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, ilo, ihi, scale, abnrm, rconde, rcondv, work, lwork, iwork, info);
}}""")
        else:
            missing_funcs.append(f"""
FBR_EXPORT void {pre}geevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, {ltype} *a, int *ia, int *ja, int *desca, {ltype} *w, {ltype} *vl, int *ilvl, int *jvl, int *descvl, {ltype} *vr, int *ilvr, int *jvr, int *descvr, int *ilo, int *ihi, {rtype} *scale, {rtype} *abnrm, {rtype} *rconde, {rtype} *rcondv, {ltype} *work, int *lwork, {rtype} *rwork, int *info) {{
    (void)ia;(void)ja;(void)desca;(void)ilvl;(void)jvl;(void)descvl;(void)ilvr;(void)jvr;(void)descvr;
    int lda = (*n > 1) ? *n : 1;
    int ldvl = (*n > 1) ? *n : 1;
    int ldvr = (*n > 1) ? *n : 1;
    {lap_pre}geevx_(balanc, jobvl, jobvr, sense, n, a, &lda, w, vl, &ldvl, vr, &ldvr, ilo, ihi, scale, abnrm, rconde, rcondv, work, lwork, rwork, info);
}}""")

    # Orthogonal/unitary transforms: orgrq/ungrq, orgql/ungql, orglq/unglq
    for stem_real, stem_cplx in [('org','ung')]:
        for v,w in [('rq','rq'),('ql','ql'),('lq','lq')]:
            if pre in ('ps','pd'):
                fn = f'{pre}{stem_real}{v}_'
                lap = f'{lap_pre}{stem_real}{v}_'
            else:
                fn = f'{pre}{stem_cplx}{v}_'
                lap = f'{lap_pre}{stem_cplx}{v}_'
            if fn not in current:
                missing_funcs.append(f"""
FBR_EXPORT void {fn}(int *m, int *n, int *k, {ltype} *a, int *ia, int *ja, int *desca, const {ltype} *tau, {ltype} *work, int *lwork, int *info) {{
    (void)ia; (void)ja; (void)desca;
    int lda = (*m > 1) ? *m : 1;
    {lap}(m, n, k, a, &lda, tau, work, lwork, info);
}}""")

        for v,w in [('mql','mql'),('mlq','mlq'),('mrq','mrq')]:
            mul_real = f'{pre}orm{v[1:]}_'
            mul_cplx = f'{pre}unm{v[1:]}_'
            fn = mul_real if pre in ('ps','pd') else mul_cplx
            lap_real = f'{lap_pre}orm{v[1:]}_'
            lap_cplx = f'{lap_pre}unm{v[1:]}_'
            lap = lap_real if pre in ('ps','pd') else lap_cplx
            if fn not in current:
                const_qual = 'const ' if pre in ('ps','pd') else 'const '
                missing_funcs.append(f"""
FBR_EXPORT void {fn}(const char *side, const char *trans, int *m, int *n, int *k, const {ltype} *a, int *ia, int *ja, int *desca, const {ltype} *tau, {ltype} *c, int *ic, int *jc, int *descc, {ltype} *work, int *lwork, int *info) {{
    (void)ia; (void)ja; (void)desca; (void)ic; (void)jc; (void)descc;
    int lda = (*k > 1) ? *k : 1, ldc = (*m > 1) ? *m : 1;
    {lap}(side, trans, m, n, k, a, &lda, tau, c, &ldc, work, lwork, info);
}}""")

# ===== AUXILIARY: Equilibration =====
for pre, ltype, rtype in [('ps','float','float'), ('pd','double','double'), ('pc','float _Complex','float'), ('pz','double _Complex','double')]:
    lap_pre = {'ps':'s','pd':'d','pc':'c','pz':'z'}[pre]

    # geequ
    if f'{pre}geequ_' not in current:
        missing_funcs.append(f"""
FBR_EXPORT void {pre}geequ_(int *m, int *n, const {ltype} *a, int *ia, int *ja, int *desca, {rtype} *r, {rtype} *c, {rtype} *rowcnd, {rtype} *colcnd, {rtype} *amax, int *info) {{
    (void)ia; (void)ja; (void)desca;
    int lda = (*m > 1) ? *m : 1;
    {lap_pre}geequ_(m, n, a, &lda, r, c, rowcnd, colcnd, amax, info);
}}""")

    # poequ
    if f'{pre}poequ_' not in current:
        missing_funcs.append(f"""
FBR_EXPORT void {pre}poequ_(int *n, const {ltype} *a, int *ia, int *ja, int *desca, {rtype} *s, {rtype} *scond, {rtype} *amax, int *info) {{
    (void)ia; (void)ja; (void)desca;
    int lda = (*n > 1) ? *n : 1;
    {lap_pre}poequ_(n, a, &lda, s, scond, amax, info);
}}""")

    # gecon
    if f'{pre}gecon_' not in current:
        rwork_part = '' if pre in ('ps','pd') else f', {rtype} *rwork'
        rwork_call = '' if pre in ('ps','pd') else ', rwork'
        iwork_part = f', int *iwork' if pre in ('ps','pd') else ''
        iwork_call = f', iwork' if pre in ('ps','pd') else ''
        missing_funcs.append(f"""
FBR_EXPORT void {pre}gecon_(const char *norm, int *n, const {ltype} *a, int *ia, int *ja, int *desca, {rtype} *anorm, {rtype} *rcond, {ltype} *work, int *lwork{rwork_part}{iwork_part}, int *info) {{
    (void)ia; (void)ja; (void)desca; (void)lwork;
    int lda = (*n > 1) ? *n : 1;
    {lap_pre}gecon_(norm, n, a, &lda, anorm, rcond, work{rwork_call}{iwork_call}, info);
}}""")

    # pocon
    if f'{pre}pocon_' not in current:
        rwork_part = '' if pre in ('ps','pd') else f', {rtype} *rwork'
        rwork_call = '' if pre in ('ps','pd') else ', rwork'
        iwork_part = f', int *iwork' if pre in ('ps','pd') else ''
        iwork_call = f', iwork' if pre in ('ps','pd') else ''
        missing_funcs.append(f"""
FBR_EXPORT void {pre}pocon_(const char *uplo, int *n, const {ltype} *a, int *ia, int *ja, int *desca, {rtype} *anorm, {rtype} *rcond, {ltype} *work, int *lwork{rwork_part}{iwork_part}, int *info) {{
    (void)ia; (void)ja; (void)desca; (void)lwork;
    int lda = (*n > 1) ? *n : 1;
    {lap_pre}pocon_(uplo, n, a, &lda, anorm, rcond, work{rwork_call}{iwork_call}, info);
}}""")

    # trcon (already exists in some forms)
    if f'{pre}trcon_' not in current:
        rwork_part = '' if pre in ('ps','pd') else f', {rtype} *rwork'
        rwork_call = '' if pre in ('ps','pd') else ', rwork'
        iwork_part = f', int *iwork' if pre in ('ps','pd') else ''
        iwork_call = f', iwork' if pre in ('ps','pd') else ''
        missing_funcs.append(f"""
FBR_EXPORT void {pre}trcon_(const char *norm, const char *uplo, const char *diag, int *n, const {ltype} *a, int *ia, int *ja, int *desca, {rtype} *rcond, {ltype} *work, int *lwork{rwork_part}{iwork_part}, int *info) {{
    (void)ia; (void)ja; (void)desca; (void)lwork;
    int lda = (*n > 1) ? *n : 1;
    {lap_pre}trcon_(norm, uplo, diag, n, a, &lda, rcond, work{rwork_call}{iwork_call}, info);
}}""")

    # gerfs/porfs/trrfs
    if f'{pre}gerfs_' not in current:
        rwork_part = '' if pre in ('ps','pd') else f', {rtype} *rwork'
        rwork_call = '' if pre in ('ps','pd') else ', rwork'
        iwork_part = f', int *iwork' if pre in ('ps','pd') else ''
        iwork_call = f', iwork' if pre in ('ps','pd') else ''
        missing_funcs.append(f"""
FBR_EXPORT void {pre}gerfs_(const char *trans, int *n, int *nrhs, const {ltype} *a, int *ia, int *ja, int *desca, const {ltype} *af, int *iaf, int *jaf, int *descaf, const int *ipiv, const {ltype} *b, int *ib, int *jb, int *descb, {ltype} *x, int *ix, int *jx, int *descx, {rtype} *ferr, {rtype} *berr, {ltype} *work, int *lwork{rwork_part}{iwork_part}, int *info) {{
    (void)ia;(void)ja;(void)desca;(void)iaf;(void)jaf;(void)descaf;
    (void)ib;(void)jb;(void)descb;(void)ix;(void)jx;(void)descx;(void)lwork;
    int lda = (*n > 1) ? *n : 1, ldaf = lda, ldb = lda, ldx = lda;
    {lap_pre}gerfs_(trans, n, nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work{rwork_call}{iwork_call}, info);
}}""")

    if f'{pre}porfs_' not in current:
        rwork_part = '' if pre in ('ps','pd') else f', {rtype} *rwork'
        rwork_call = '' if pre in ('ps','pd') else ', rwork'
        iwork_part = f', int *iwork' if pre in ('ps','pd') else ''
        iwork_call = f', iwork' if pre in ('ps','pd') else ''
        missing_funcs.append(f"""
FBR_EXPORT void {pre}porfs_(const char *uplo, int *n, int *nrhs, const {ltype} *a, int *ia, int *ja, int *desca, const {ltype} *af, int *iaf, int *jaf, int *descaf, const {ltype} *b, int *ib, int *jb, int *descb, {ltype} *x, int *ix, int *jx, int *descx, {rtype} *ferr, {rtype} *berr, {ltype} *work, int *lwork{rwork_part}{iwork_part}, int *info) {{
    (void)ia;(void)ja;(void)desca;(void)iaf;(void)jaf;(void)descaf;
    (void)ib;(void)jb;(void)descb;(void)ix;(void)jx;(void)descx;(void)lwork;
    int lda = (*n > 1) ? *n : 1, ldaf = lda, ldb = lda, ldx = lda;
    {lap_pre}porfs_(uplo, n, nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work{rwork_call}{iwork_call}, info);
}}""")

    if f'{pre}trrfs_' not in current:
        rwork_part = '' if pre in ('ps','pd') else f', {rtype} *rwork'
        rwork_call = '' if pre in ('ps','pd') else ', rwork'
        iwork_part = f', int *iwork' if pre in ('ps','pd') else ''
        iwork_call = f', iwork' if pre in ('ps','pd') else ''
        missing_funcs.append(f"""
FBR_EXPORT void {pre}trrfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const {ltype} *a, int *ia, int *ja, int *desca, const {ltype} *b, int *ib, int *jb, int *descb, const {ltype} *x, int *ix, int *jx, int *descx, {rtype} *ferr, {rtype} *berr, {ltype} *work, int *lwork{rwork_part}{iwork_part}, int *info) {{
    (void)ia;(void)ja;(void)desca;(void)ib;(void)jb;(void)descb;(void)ix;(void)jx;(void)descx;(void)lwork;
    int lda = (*n > 1) ? *n : 1, ldb = lda, ldx = lda;
    {lap_pre}trrfs_(uplo, trans, diag, n, nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work{rwork_call}{iwork_call}, info);
}}""")

# ===== No-underscore C aliases for newly added functions =====
no_underscore_aliases = []

print(f"\nGenerating {len(missing_funcs)} new function bodies")

# Build the output block
new_code = "\n\n/* ===== ADDITIONAL SCALAPACK OPERATIONS (auto-generated) ===== */\n"
new_code += "\n".join(missing_funcs)

# Also add no-underscore aliases for each new function
for func in missing_funcs:
    # Extract function name (the underscore version)
    m = re.search(r'void\s+(p[sdcz][a-z]+_)\s*\(', func)
    if m:
        fn_under = m.group(1)
        fn_nound = fn_under[:-1]  # remove trailing underscore
        # Extract parameter signature
        sig_m = re.search(r'void\s+' + re.escape(fn_under) + r'\s*\(([^)]+)\)', func, re.DOTALL)
        if sig_m:
            params_full = sig_m.group(1)
            # Get just the parameter names (last word before , or ))
            param_names = re.findall(r'[\w*]+\s*([a-z_]+)\s*(?:,|\))', params_full + ')')
            # Simple: just forward to underscore version
            no_underscore_aliases.append(f"""
/* {fn_nound}: no-underscore alias */
void {fn_nound}{sig_m.group(0)[len(fn_under)+4:]} {{
    {fn_under}({', '.join(re.findall(r'\*?([a-zA-Z_][a-zA-Z0-9_]*)\s*(?:,|\s*$)', params_full))});
}}""")

print(f"Generated {len(no_underscore_aliases)} no-underscore aliases")

# Write output
with open('/tmp/scalapack_additions.c', 'w') as f:
    f.write(new_code)

print(f"Written to /tmp/scalapack_additions.c")
print(f"First function: {missing_funcs[0][:100] if missing_funcs else 'none'}")

# Show summary
import re
new_fns = re.findall(r'void\s+(p[sdcz][a-z]+_)\s*\(', new_code)
print(f"New functions: {len(new_fns)}")
for f in sorted(new_fns)[:20]:
    print(f"  {f}")
