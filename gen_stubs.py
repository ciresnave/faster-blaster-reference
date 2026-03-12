#!/usr/bin/env python3
"""
Generate null stub implementations and cblas wrappers for 196 remaining
LAPACK computational stubs in faster-blaster-reference.

For each stub:
1. Fixes the broken (int *info) signature to the correct LAPACK signature
2. Adds cblas_* wrapper to lapack_cblas_wrappers.c (for 147 missing ones)
3. Adds header declarations to lapack_cblas_wrappers.h (for 147 missing)
4. Updates lapack_forward_decls.h

Usage: python gen_stubs.py
"""
import os
import re

ROOT = r"C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference"
COMPUTED_DIR   = os.path.join(ROOT, "src", "lapack", "computational")
CBLAS_WRAPPERS = os.path.join(COMPUTED_DIR, "lapack_cblas_wrappers.c")
HEADER_FILE    = os.path.join(ROOT, "include", "lapack_cblas_wrappers.h")
FWDDECL_FILE   = os.path.join(ROOT, "include", "lapack_forward_decls.h")

# ============================================================================
# SIGNATURE DATABASE
# Each entry: name -> (fortran_params, cblas_params, cblas_return, has_layout)
# fortran_params: list of (type, name) using Fortran by-ptr convention
# cblas_params:   list of (type, name) for the C cblas wrapper
# cblas_return: 'int' or 'void'
# 
# Special types:
#   'c*'  = 'char *'
#   'fc*' = 'float _Complex *'
#   'dc*' = 'double _Complex *'
#   'f*'  = 'float *'
#   'd*'  = 'double *'
#   'i*'  = 'int *'
#   'ci*' = 'const int *'
#   'cfc*'= 'const float _Complex *'
#   'cdc*'= 'const double _Complex *'
#   'cf*' = 'const float *'
#   'cd*' = 'const double *'
#
# cblas value types:
#   'int' = by value (scalar)
#   'float' = by value scalar
#   'double' = by value scalar
#   'char' = by value char
#   'float *' = pointer float
#   'double *' = pointer double
#   'int *' = pointer int
#   'float _Complex *', 'double _Complex *' = complex pointers
#   'float_complex *', 'double_complex *' = typedef complex pointers (header uses these)
# ============================================================================

# Short helpers for building signatures concisely
def fc(n): return ('float _Complex *', n)
def dc(n): return ('double _Complex *', n)
def cfc(n): return ('const float _Complex *', n)
def cdc(n): return ('const double _Complex *', n)
def f(n): return ('float *', n)
def d(n): return ('double *', n)
def cf(n): return ('const float *', n)
def cd(n): return ('const double *', n)
def i(n): return ('int *', n)
def ci(n): return ('const int *', n)
def c(n): return ('char *', n)

# cblas (by value) helpers
def cv(n): return ('char', n)    # char by value
def iv(n): return ('int', n)     # int by value
def fv(n): return ('float', n)   # float by value  
def dv(n): return ('double', n)  # double by value
def fcp(n): return ('float_complex *', n)   # complex float ptr (header typedef)
def dcp(n): return ('double_complex *', n)   # complex double ptr (header typedef)
def cfcp(n): return ('const float_complex *', n)
def cdcp(n): return ('const double_complex *', n)
def fp(n): return ('float *', n)
def dp(n): return ('double *', n)
def ip(n): return ('int *', n)

# ============================================================================
# Signature database: function_name -> (fortran_params, cblas_params, cblas_ret)
# 'layout' int param is auto-prepended to cblas params when is_lapacke=True
# ============================================================================

# Format: each entry is:
#  'fname': {
#    'fortran': [(type, name), ...],  -- pointers for Fortran convention
#    'cblas':   [(type, name), ...],  -- value/ptr params for cblas wrapper (no layout)
#    'ret': 'int',                    -- return type for cblas wrapper
#    'uplo_conv': True/False          -- if True, convert uplo from int to char
#    'trans_conv': True/False         -- if True, convert trans from int to char
#    'side_conv': True/False          -- if True, convert side from int to char
#    'norm_conv': True/False          -- if True, convert norm from int to char  
#    'diag_conv': True/False          -- if True, convert diag from int to char
#    'vect_conv': True/False          -- if True, convert vect from int to char
#    'compq_conv': True/False         -- if True, convert compq from int to char
#    'compz_conv': True/False         -- if True, convert compz from int to char
#    'jobz_conv': True/False          -- if True, convert jobz from int to char
#    'jobvs_conv': True/False         -- if True, convert jobvs from int to char
#  }

SIGNATURES = {}

# ============================================================================
# BDSQR - Bidiagonal SVD
# ============================================================================
SIGNATURES['cbdsqr'] = dict(
    fortran=[c('uplo'), i('n'), i('ncvt'), i('nru'), i('ncc'),
             f('d'), f('e'), fc('vt'), i('ldvt'),
             fc('u'), i('ldu'), fc('c'), i('ldc'),
             f('rwork'), i('info')],
    cblas=[(iv,'uplo'), (iv,'n'), (iv,'ncvt'), (iv,'nru'), (iv,'ncc'),
           (fp,'d'), (fp,'e'), (fcp,'vt'), (iv,'ldvt'),
           (fcp,'u'), (iv,'ldu'), (fcp,'c'), (iv,'ldc'), (fp,'rwork')],
    ret='int', uplo_conv=True
)
SIGNATURES['zbdsqr'] = dict(
    fortran=[c('uplo'), i('n'), i('ncvt'), i('nru'), i('ncc'),
             d('d'), d('e'), dc('vt'), i('ldvt'),
             dc('u'), i('ldu'), dc('c'), i('ldc'),
             d('rwork'), i('info')],
    cblas=[(iv,'uplo'), (iv,'n'), (iv,'ncvt'), (iv,'nru'), (iv,'ncc'),
           (dp,'d'), (dp,'e'), (dcp,'vt'), (iv,'ldvt'),
           (dcp,'u'), (iv,'ldu'), (dcp,'c'), (iv,'ldc'), (dp,'rwork')],
    ret='int', uplo_conv=True
)
SIGNATURES['sbdsdc'] = dict(
    fortran=[c('uplo'), c('compq'), i('n'), f('d'), f('e'),
             f('u'), i('ldu'), f('vt'), i('ldvt'),
             f('q'), i('iq'), f('work'), i('iwork'), i('info')],
    cblas=[(cv,'uplo'), (cv,'compq'), (iv,'n'), (fp,'d'), (fp,'e'),
           (fp,'u'), (iv,'ldu'), (fp,'vt'), (iv,'ldvt'),
           (fp,'q'), (ip,'iq'), (fp,'work'), (ip,'iwork')],
    ret='int'
)
SIGNATURES['dbdsdc'] = dict(
    fortran=[c('uplo'), c('compq'), i('n'), d('d'), d('e'),
             d('u'), i('ldu'), d('vt'), i('ldvt'),
             d('q'), i('iq'), d('work'), i('iwork'), i('info')],
    cblas=[(cv,'uplo'), (cv,'compq'), (iv,'n'), (dp,'d'), (dp,'e'),
           (dp,'u'), (iv,'ldu'), (dp,'vt'), (iv,'ldvt'),
           (dp,'q'), (ip,'iq'), (dp,'work'), (ip,'iwork')],
    ret='int'
)

# ============================================================================
# CGEBD2/ZGEBD2/SGEBD2/DGEBD2 - bidiagonalization
# ============================================================================
SIGNATURES['cgebd2'] = dict(
    fortran=[i('m'), i('n'), fc('a'), i('lda'), f('d'), f('e'),
             fc('tauq'), fc('taup'), fc('work'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (fcp,'a'), (iv,'lda'), (fp,'d'), (fp,'e'),
           (fcp,'tauq'), (fcp,'taup'), (fcp,'work')],
    ret='int'
)
SIGNATURES['zgebd2'] = dict(
    fortran=[i('m'), i('n'), dc('a'), i('lda'), d('d'), d('e'),
             dc('tauq'), dc('taup'), dc('work'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (dcp,'a'), (iv,'lda'), (dp,'d'), (dp,'e'),
           (dcp,'tauq'), (dcp,'taup'), (dcp,'work')],
    ret='int'
)
SIGNATURES['sgebd2'] = dict(
    fortran=[i('m'), i('n'), f('a'), i('lda'), f('d'), f('e'),
             f('tauq'), f('taup'), f('work'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (fp,'a'), (iv,'lda'), (fp,'d'), (fp,'e'),
           (fp,'tauq'), (fp,'taup'), (fp,'work')],
    ret='int'
)
SIGNATURES['dgebd2'] = dict(
    fortran=[i('m'), i('n'), d('a'), i('lda'), d('d'), d('e'),
             d('tauq'), d('taup'), d('work'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (dp,'a'), (iv,'lda'), (dp,'d'), (dp,'e'),
           (dp,'tauq'), (dp,'taup'), (dp,'work')],
    ret='int'
)

# ============================================================================
# LABRD - reduction to bidiagonal form (block)
# ============================================================================
SIGNATURES['clabrd'] = dict(
    fortran=[i('m'), i('n'), i('nb'), fc('a'), i('lda'),
             f('d'), f('e'), fc('tauq'), fc('taup'),
             fc('x'), i('ldx'), fc('y'), i('ldy')],
    cblas=[(iv,'m'), (iv,'n'), (iv,'nb'), (fcp,'a'), (iv,'lda'),
           (fp,'d'), (fp,'e'), (fcp,'tauq'), (fcp,'taup'),
           (fcp,'x'), (iv,'ldx'), (fcp,'y'), (iv,'ldy')],
    ret='void'
)
SIGNATURES['zlabrd'] = dict(
    fortran=[i('m'), i('n'), i('nb'), dc('a'), i('lda'),
             d('d'), d('e'), dc('tauq'), dc('taup'),
             dc('x'), i('ldx'), dc('y'), i('ldy')],
    cblas=[(iv,'m'), (iv,'n'), (iv,'nb'), (dcp,'a'), (iv,'lda'),
           (dp,'d'), (dp,'e'), (dcp,'tauq'), (dcp,'taup'),
           (dcp,'x'), (iv,'ldx'), (dcp,'y'), (iv,'ldy')],
    ret='void'
)
SIGNATURES['slabrd'] = dict(
    fortran=[i('m'), i('n'), i('nb'), f('a'), i('lda'),
             f('d'), f('e'), f('tauq'), f('taup'),
             f('x'), i('ldx'), f('y'), i('ldy')],
    cblas=[(iv,'m'), (iv,'n'), (iv,'nb'), (fp,'a'), (iv,'lda'),
           (fp,'d'), (fp,'e'), (fp,'tauq'), (fp,'taup'),
           (fp,'x'), (iv,'ldx'), (fp,'y'), (iv,'ldy')],
    ret='void'
)
SIGNATURES['dlabrd'] = dict(
    fortran=[i('m'), i('n'), i('nb'), d('a'), i('lda'),
             d('d'), d('e'), d('tauq'), d('taup'),
             d('x'), i('ldx'), d('y'), i('ldy')],
    cblas=[(iv,'m'), (iv,'n'), (iv,'nb'), (dp,'a'), (iv,'lda'),
           (dp,'d'), (dp,'e'), (dp,'tauq'), (dp,'taup'),
           (dp,'x'), (iv,'ldx'), (dp,'y'), (iv,'ldy')],
    ret='void'
)

# ============================================================================
# GEHD2/GEHRD - Hessenberg reduction
# ============================================================================
SIGNATURES['cgehd2'] = dict(
    fortran=[i('n'), i('ilo'), i('ihi'), fc('a'), i('lda'),
             fc('tau'), fc('work'), i('info')],
    cblas=[(iv,'n'), (iv,'ilo'), (iv,'ihi'), (fcp,'a'), (iv,'lda'),
           (fcp,'tau'), (fcp,'work')],
    ret='int'
)
SIGNATURES['zgehd2'] = dict(
    fortran=[i('n'), i('ilo'), i('ihi'), dc('a'), i('lda'),
             dc('tau'), dc('work'), i('info')],
    cblas=[(iv,'n'), (iv,'ilo'), (iv,'ihi'), (dcp,'a'), (iv,'lda'),
           (dcp,'tau'), (dcp,'work')],
    ret='int'
)
SIGNATURES['sgehd2'] = dict(
    fortran=[i('n'), i('ilo'), i('ihi'), f('a'), i('lda'),
             f('tau'), f('work'), i('info')],
    cblas=[(iv,'n'), (iv,'ilo'), (iv,'ihi'), (fp,'a'), (iv,'lda'),
           (fp,'tau'), (fp,'work')],
    ret='int'
)
SIGNATURES['dgehd2'] = dict(
    fortran=[i('n'), i('ilo'), i('ihi'), d('a'), i('lda'),
             d('tau'), d('work'), i('info')],
    cblas=[(iv,'n'), (iv,'ilo'), (iv,'ihi'), (dp,'a'), (iv,'lda'),
           (dp,'tau'), (dp,'work')],
    ret='int'
)

# ============================================================================
# GGHRD - reduction to generalized Hessenberg form
# ============================================================================
SIGNATURES['cgghrd'] = dict(
    fortran=[c('compq'), c('compz'), i('n'), i('ilo'), i('ihi'),
             fc('a'), i('lda'), fc('b'), i('ldb'),
             fc('q'), i('ldq'), fc('z'), i('ldz'), i('info')],
    cblas=[(cv,'compq'), (cv,'compz'), (iv,'n'), (iv,'ilo'), (iv,'ihi'),
           (fcp,'a'), (iv,'lda'), (fcp,'b'), (iv,'ldb'),
           (fcp,'q'), (iv,'ldq'), (fcp,'z'), (iv,'ldz')],
    ret='int'
)
SIGNATURES['zgghrd'] = dict(
    fortran=[c('compq'), c('compz'), i('n'), i('ilo'), i('ihi'),
             dc('a'), i('lda'), dc('b'), i('ldb'),
             dc('q'), i('ldq'), dc('z'), i('ldz'), i('info')],
    cblas=[(cv,'compq'), (cv,'compz'), (iv,'n'), (iv,'ilo'), (iv,'ihi'),
           (dcp,'a'), (iv,'lda'), (dcp,'b'), (iv,'ldb'),
           (dcp,'q'), (iv,'ldq'), (dcp,'z'), (iv,'ldz')],
    ret='int'
)
SIGNATURES['sgghrd'] = dict(
    fortran=[c('compq'), c('compz'), i('n'), i('ilo'), i('ihi'),
             f('a'), i('lda'), f('b'), i('ldb'),
             f('q'), i('ldq'), f('z'), i('ldz'), i('info')],
    cblas=[(cv,'compq'), (cv,'compz'), (iv,'n'), (iv,'ilo'), (iv,'ihi'),
           (fp,'a'), (iv,'lda'), (fp,'b'), (iv,'ldb'),
           (fp,'q'), (iv,'ldq'), (fp,'z'), (iv,'ldz')],
    ret='int'
)
SIGNATURES['dgghrd'] = dict(
    fortran=[c('compq'), c('compz'), i('n'), i('ilo'), i('ihi'),
             d('a'), i('lda'), d('b'), i('ldb'),
             d('q'), i('ldq'), d('z'), i('ldz'), i('info')],
    cblas=[(cv,'compq'), (cv,'compz'), (iv,'n'), (iv,'ilo'), (iv,'ihi'),
           (dp,'a'), (iv,'lda'), (dp,'b'), (iv,'ldb'),
           (dp,'q'), (iv,'ldq'), (dp,'z'), (iv,'ldz')],
    ret='int'
)

# ============================================================================
# LQ/QL/QR/RQ factorizations (unblocked + blocked)
# ============================================================================
def _gelxf(name, a_t, tau_t, is_blocked):
    extra_lwork = [('int *', 'lwork')] if is_blocked else []
    fparams = [('int *', 'm'), ('int *', 'n'), (a_t, 'a'), ('int *', 'lda'),
               (tau_t, 'tau'), (tau_t, 'work')]
    if is_blocked: fparams.append(('int *', 'lwork'))
    fparams.append(('int *', 'info'))
    return fparams

SIGNATURES['cgelq2'] = dict(
    fortran=[i('m'), i('n'), fc('a'), i('lda'), fc('tau'), fc('work'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (fcp,'a'), (iv,'lda'), (fcp,'tau'), (fcp,'work')],
    ret='int'
)
SIGNATURES['zgelq2'] = dict(
    fortran=[i('m'), i('n'), dc('a'), i('lda'), dc('tau'), dc('work'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (dcp,'a'), (iv,'lda'), (dcp,'tau'), (dcp,'work')],
    ret='int'
)
SIGNATURES['cgeql2'] = dict(
    fortran=[i('m'), i('n'), fc('a'), i('lda'), fc('tau'), fc('work'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (fcp,'a'), (iv,'lda'), (fcp,'tau'), (fcp,'work')],
    ret='int'
)
SIGNATURES['zgeql2'] = dict(
    fortran=[i('m'), i('n'), dc('a'), i('lda'), dc('tau'), dc('work'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (dcp,'a'), (iv,'lda'), (dcp,'tau'), (dcp,'work')],
    ret='int'
)
SIGNATURES['cgeqlf'] = dict(
    fortran=[i('m'), i('n'), fc('a'), i('lda'), fc('tau'), fc('work'), i('lwork'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (fcp,'a'), (iv,'lda'), (fcp,'tau'), (fcp,'work'), (iv,'lwork')],
    ret='int'
)
SIGNATURES['zgeqlf'] = dict(
    fortran=[i('m'), i('n'), dc('a'), i('lda'), dc('tau'), dc('work'), i('lwork'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (dcp,'a'), (iv,'lda'), (dcp,'tau'), (dcp,'work'), (iv,'lwork')],
    ret='int'
)
SIGNATURES['cgeqp3'] = dict(
    fortran=[i('m'), i('n'), fc('a'), i('lda'), i('jpvt'), fc('tau'),
             fc('work'), i('lwork'), f('rwork'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (fcp,'a'), (iv,'lda'), (ip,'jpvt'), (fcp,'tau'),
           (fcp,'work'), (iv,'lwork'), (fp,'rwork')],
    ret='int'
)
SIGNATURES['zgeqp3'] = dict(
    fortran=[i('m'), i('n'), dc('a'), i('lda'), i('jpvt'), dc('tau'),
             dc('work'), i('lwork'), d('rwork'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (dcp,'a'), (iv,'lda'), (ip,'jpvt'), (dcp,'tau'),
           (dcp,'work'), (iv,'lwork'), (dp,'rwork')],
    ret='int'
)
SIGNATURES['cgeqpf'] = dict(
    fortran=[i('m'), i('n'), fc('a'), i('lda'), i('jpvt'), fc('tau'),
             fc('work'), f('rwork'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (fcp,'a'), (iv,'lda'), (ip,'jpvt'), (fcp,'tau'),
           (fcp,'work'), (fp,'rwork')],
    ret='int'
)
SIGNATURES['zgeqpf'] = dict(
    fortran=[i('m'), i('n'), dc('a'), i('lda'), i('jpvt'), dc('tau'),
             dc('work'), d('rwork'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (dcp,'a'), (iv,'lda'), (ip,'jpvt'), (dcp,'tau'),
           (dcp,'work'), (dp,'rwork')],
    ret='int'
)
SIGNATURES['cgerq2'] = dict(
    fortran=[i('m'), i('n'), fc('a'), i('lda'), fc('tau'), fc('work'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (fcp,'a'), (iv,'lda'), (fcp,'tau'), (fcp,'work')],
    ret='int'
)
SIGNATURES['zgerq2'] = dict(
    fortran=[i('m'), i('n'), dc('a'), i('lda'), dc('tau'), dc('work'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (dcp,'a'), (iv,'lda'), (dcp,'tau'), (dcp,'work')],
    ret='int'
)
SIGNATURES['cgerqf'] = dict(
    fortran=[i('m'), i('n'), fc('a'), i('lda'), fc('tau'), fc('work'), i('lwork'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (fcp,'a'), (iv,'lda'), (fcp,'tau'), (fcp,'work'), (iv,'lwork')],
    ret='int'
)
SIGNATURES['zgerqf'] = dict(
    fortran=[i('m'), i('n'), dc('a'), i('lda'), dc('tau'), dc('work'), i('lwork'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (dcp,'a'), (iv,'lda'), (dcp,'tau'), (dcp,'work'), (iv,'lwork')],
    ret='int'
)

# ============================================================================
# Symmetric/Hermitian group (CHEGST/CSYGST/CHBTRF/ZHBTRF)
# ============================================================================
SIGNATURES['chegst'] = dict(
    fortran=[i('itype'), c('uplo'), i('n'), fc('a'), i('lda'), cfc('b'), i('ldb'), i('info')],
    cblas=[(iv,'itype'), (iv,'uplo'), (iv,'n'), (fcp,'a'), (iv,'lda'), (cfcp,'b'), (iv,'ldb')],
    ret='int', uplo_conv=True
)
SIGNATURES['zhegst'] = dict(
    fortran=[i('itype'), c('uplo'), i('n'), dc('a'), i('lda'), cdc('b'), i('ldb'), i('info')],
    cblas=[(iv,'itype'), (iv,'uplo'), (iv,'n'), (dcp,'a'), (iv,'lda'), (cdcp,'b'), (iv,'ldb')],
    ret='int', uplo_conv=True
)
SIGNATURES['csygst'] = dict(
    fortran=[i('itype'), c('uplo'), i('n'), fc('a'), i('lda'), cfc('b'), i('ldb'), i('info')],
    cblas=[(iv,'itype'), (iv,'uplo'), (iv,'n'), (fcp,'a'), (iv,'lda'), (cfcp,'b'), (iv,'ldb')],
    ret='int', uplo_conv=True
)
SIGNATURES['zsygst'] = dict(
    fortran=[i('itype'), c('uplo'), i('n'), dc('a'), i('lda'), cdc('b'), i('ldb'), i('info')],
    cblas=[(iv,'itype'), (iv,'uplo'), (iv,'n'), (dcp,'a'), (iv,'lda'), (cdcp,'b'), (iv,'ldb')],
    ret='int', uplo_conv=True
)
SIGNATURES['ssygst'] = dict(
    fortran=[i('itype'), c('uplo'), i('n'), f('a'), i('lda'), cf('b'), i('ldb'), i('info')],
    cblas=[(iv,'itype'), (iv,'uplo'), (iv,'n'), (fp,'a'), (iv,'lda'), (fp,'b'), (iv,'ldb')],
    ret='int', uplo_conv=True
)
SIGNATURES['dsygst'] = dict(
    fortran=[i('itype'), c('uplo'), i('n'), d('a'), i('lda'), cd('b'), i('ldb'), i('info')],
    cblas=[(iv,'itype'), (iv,'uplo'), (iv,'n'), (dp,'a'), (iv,'lda'), (dp,'b'), (iv,'ldb')],
    ret='int', uplo_conv=True
)
SIGNATURES['chbtrf'] = dict(
    fortran=[c('uplo'), i('n'), i('kd'), fc('ab'), i('ldab'), i('info')],
    cblas=[(iv,'uplo'), (iv,'n'), (iv,'kd'), (fcp,'ab'), (iv,'ldab')],
    ret='int', uplo_conv=True
)
SIGNATURES['zhbtrf'] = dict(
    fortran=[c('uplo'), i('n'), i('kd'), dc('ab'), i('ldab'), i('info')],
    cblas=[(iv,'uplo'), (iv,'n'), (iv,'kd'), (dcp,'ab'), (iv,'ldab')],
    ret='int', uplo_conv=True
)
SIGNATURES['ssbtrf'] = dict(
    fortran=[c('uplo'), i('n'), i('kd'), f('ab'), i('ldab'), i('info')],
    cblas=[(iv,'uplo'), (iv,'n'), (iv,'kd'), (fp,'ab'), (iv,'ldab')],
    ret='int', uplo_conv=True
)
SIGNATURES['dsbtrf'] = dict(
    fortran=[c('uplo'), i('n'), i('kd'), d('ab'), i('ldab'), i('info')],
    cblas=[(iv,'uplo'), (iv,'n'), (iv,'kd'), (dp,'ab'), (iv,'ldab')],
    ret='int', uplo_conv=True
)
SIGNATURES['csytri'] = dict(
    fortran=[c('uplo'), i('n'), fc('a'), i('lda'), ci('ipiv'), fc('work'), i('info')],
    cblas=[(iv,'uplo'), (iv,'n'), (fcp,'a'), (iv,'lda'), (ip,'ipiv'), (fcp,'work')],
    ret='int', uplo_conv=True
)
SIGNATURES['zsytri'] = dict(
    fortran=[c('uplo'), i('n'), dc('a'), i('lda'), ci('ipiv'), dc('work'), i('info')],
    cblas=[(iv,'uplo'), (iv,'n'), (dcp,'a'), (iv,'lda'), (ip,'ipiv'), (dcp,'work')],
    ret='int', uplo_conv=True
)
SIGNATURES['csytri2'] = dict(
    fortran=[c('uplo'), i('n'), fc('a'), i('lda'), ci('ipiv'), fc('work'), i('lwork'), i('info')],
    cblas=[(iv,'uplo'), (iv,'n'), (fcp,'a'), (iv,'lda'), (ip,'ipiv'), (fcp,'work'), (iv,'lwork')],
    ret='int', uplo_conv=True
)
SIGNATURES['csytrd'] = dict(
    fortran=[c('uplo'), i('n'), fc('a'), i('lda'), fc('d'), fc('e'),
             fc('tau'), fc('work'), i('lwork'), i('info')],
    cblas=[(iv,'uplo'), (iv,'n'), (fcp,'a'), (iv,'lda'), (fcp,'d'), (fcp,'e'),
           (fcp,'tau'), (fcp,'work'), (iv,'lwork')],
    ret='int', uplo_conv=True
)
SIGNATURES['zsytrd'] = dict(
    fortran=[c('uplo'), i('n'), dc('a'), i('lda'), dc('d'), dc('e'),
             dc('tau'), dc('work'), i('lwork'), i('info')],
    cblas=[(iv,'uplo'), (iv,'n'), (dcp,'a'), (iv,'lda'), (dcp,'d'), (dcp,'e'),
           (dcp,'tau'), (dcp,'work'), (iv,'lwork')],
    ret='int', uplo_conv=True
)
SIGNATURES['zhetri'] = dict(
    fortran=[c('uplo'), i('n'), dc('a'), i('lda'), ci('ipiv'), dc('work'), i('info')],
    cblas=[(iv,'uplo'), (iv,'n'), (dcp,'a'), (iv,'lda'), (ip,'ipiv'), (dcp,'work')],
    ret='int', uplo_conv=True
)

# ============================================================================
# Condition estimators - missing real (sppcon/dppcon/sspcon/dspcon)
# ============================================================================
SIGNATURES['sppcon'] = dict(
    fortran=[c('uplo'), i('n'), cf('ap'), f('anorm'), f('rcond'), f('work'), i('iwork'), i('info')],
    cblas=[(iv,'uplo'), (iv,'n'), (fp,'ap'), (fv,'anorm'), (fp,'rcond'), (fp,'work'), (ip,'iwork')],
    ret='int', uplo_conv=True
)
SIGNATURES['dppcon'] = dict(
    fortran=[c('uplo'), i('n'), cd('ap'), d('anorm'), d('rcond'), d('work'), i('iwork'), i('info')],
    cblas=[(iv,'uplo'), (iv,'n'), (dp,'ap'), (dv,'anorm'), (dp,'rcond'), (dp,'work'), (ip,'iwork')],
    ret='int', uplo_conv=True
)
SIGNATURES['sspcon'] = dict(
    fortran=[c('uplo'), i('n'), cf('ap'), ci('ipiv'), f('anorm'), f('rcond'), f('work'), i('iwork'), i('info')],
    cblas=[(iv,'uplo'), (iv,'n'), (fp,'ap'), (ip,'ipiv'), (fv,'anorm'), (fp,'rcond'), (fp,'work'), (ip,'iwork')],
    ret='int', uplo_conv=True
)
SIGNATURES['dspcon'] = dict(
    fortran=[c('uplo'), i('n'), cd('ap'), ci('ipiv'), d('anorm'), d('rcond'), d('work'), i('iwork'), i('info')],
    cblas=[(iv,'uplo'), (iv,'n'), (dp,'ap'), (ip,'ipiv'), (dv,'anorm'), (dp,'rcond'), (dp,'work'), (ip,'iwork')],
    ret='int', uplo_conv=True
)

# ============================================================================
# Real PD tridiagonal condition number (sptcon/dptcon - already in decomp but stubs broken)
# These are in decomp, so we only fix the stub file, not add cblas wrapper
# Similarly for spbequ/dpbequ/sppequ/dppequ - in decomp
# But we still need to fix the stub .c file!
# ============================================================================

# ============================================================================
# Eigenvalue - tridiagonal (cstedc/cstegr/cstein/csteqr)
# ============================================================================
SIGNATURES['cstedc'] = dict(
    fortran=[c('compz'), i('n'), f('d'), f('e'), fc('z'), i('ldz'),
             fc('work'), i('lwork'), f('rwork'), i('lrwork'), i('iwork'), i('liwork'), i('info')],
    cblas=[(cv,'compz'), (iv,'n'), (fp,'d'), (fp,'e'), (fcp,'z'), (iv,'ldz'),
           (fcp,'work'), (iv,'lwork'), (fp,'rwork'), (iv,'lrwork'), (ip,'iwork'), (iv,'liwork')],
    ret='int'
)
SIGNATURES['zstedc'] = dict(
    fortran=[c('compz'), i('n'), d('d'), d('e'), dc('z'), i('ldz'),
             dc('work'), i('lwork'), d('rwork'), i('lrwork'), i('iwork'), i('liwork'), i('info')],
    cblas=[(cv,'compz'), (iv,'n'), (dp,'d'), (dp,'e'), (dcp,'z'), (iv,'ldz'),
           (dcp,'work'), (iv,'lwork'), (dp,'rwork'), (iv,'lrwork'), (ip,'iwork'), (iv,'liwork')],
    ret='int'
)
SIGNATURES['cstegr'] = dict(
    fortran=[c('jobz'), c('range'), i('n'), f('d'), f('e'),
             f('vl'), f('vu'), i('il'), i('iu'), f('abstol'), i('m'), f('w'),
             fc('z'), i('ldz'), i('isuppz'), f('work'), i('lwork'), i('iwork'), i('liwork'), i('info')],
    cblas=[(cv,'jobz'), (cv,'range'), (iv,'n'), (fp,'d'), (fp,'e'),
           (fv,'vl'), (fv,'vu'), (iv,'il'), (iv,'iu'), (fv,'abstol'), (ip,'m'), (fp,'w'),
           (fcp,'z'), (iv,'ldz'), (ip,'isuppz'), (fp,'work'), (iv,'lwork'), (ip,'iwork'), (iv,'liwork')],
    ret='int'
)
SIGNATURES['zstegr'] = dict(
    fortran=[c('jobz'), c('range'), i('n'), d('d'), d('e'),
             d('vl'), d('vu'), i('il'), i('iu'), d('abstol'), i('m'), d('w'),
             dc('z'), i('ldz'), i('isuppz'), d('work'), i('lwork'), i('iwork'), i('liwork'), i('info')],
    cblas=[(cv,'jobz'), (cv,'range'), (iv,'n'), (dp,'d'), (dp,'e'),
           (dv,'vl'), (dv,'vu'), (iv,'il'), (iv,'iu'), (dv,'abstol'), (ip,'m'), (dp,'w'),
           (dcp,'z'), (iv,'ldz'), (ip,'isuppz'), (dp,'work'), (iv,'lwork'), (ip,'iwork'), (iv,'liwork')],
    ret='int'
)
SIGNATURES['cstein'] = dict(
    fortran=[i('n'), cf('d'), cf('e'), i('m'), cf('w'), ci('iblock'), ci('isplit'),
             fc('z'), i('ldz'), f('work'), i('iwork'), i('ifail'), i('info')],
    cblas=[(iv,'n'), (fp,'d'), (fp,'e'), (iv,'m'), (fp,'w'), (ip,'iblock'), (ip,'isplit'),
           (fcp,'z'), (iv,'ldz'), (fp,'work'), (ip,'iwork'), (ip,'ifail')],
    ret='int'
)
SIGNATURES['zstein'] = dict(
    fortran=[i('n'), cd('d'), cd('e'), i('m'), cd('w'), ci('iblock'), ci('isplit'),
             dc('z'), i('ldz'), d('work'), i('iwork'), i('ifail'), i('info')],
    cblas=[(iv,'n'), (dp,'d'), (dp,'e'), (iv,'m'), (dp,'w'), (ip,'iblock'), (ip,'isplit'),
           (dcp,'z'), (iv,'ldz'), (dp,'work'), (ip,'iwork'), (ip,'ifail')],
    ret='int'
)
SIGNATURES['csteqr'] = dict(
    fortran=[c('compz'), i('n'), f('d'), f('e'), fc('z'), i('ldz'), f('work'), i('info')],
    cblas=[(cv,'compz'), (iv,'n'), (fp,'d'), (fp,'e'), (fcp,'z'), (iv,'ldz'), (fp,'work')],
    ret='int'
)
SIGNATURES['zsteqr'] = dict(
    fortran=[c('compz'), i('n'), d('d'), d('e'), dc('z'), i('ldz'), d('work'), i('info')],
    cblas=[(cv,'compz'), (iv,'n'), (dp,'d'), (dp,'e'), (dcp,'z'), (iv,'ldz'), (dp,'work')],
    ret='int'
)

# Real tridiagonal eigenvectors (sstegr/dstegr/sstevr/dstevr/spteqr)
SIGNATURES['sstegr'] = dict(
    fortran=[c('jobz'), c('range'), i('n'), f('d'), f('e'),
             f('vl'), f('vu'), i('il'), i('iu'), f('abstol'), i('m'), f('w'),
             f('z'), i('ldz'), i('isuppz'), f('work'), i('lwork'), i('iwork'), i('liwork'), i('info')],
    cblas=[(cv,'jobz'), (cv,'range'), (iv,'n'), (fp,'d'), (fp,'e'),
           (fv,'vl'), (fv,'vu'), (iv,'il'), (iv,'iu'), (fv,'abstol'), (ip,'m'), (fp,'w'),
           (fp,'z'), (iv,'ldz'), (ip,'isuppz'), (fp,'work'), (iv,'lwork'), (ip,'iwork'), (iv,'liwork')],
    ret='int'
)
SIGNATURES['dstegr'] = dict(
    fortran=[c('jobz'), c('range'), i('n'), d('d'), d('e'),
             d('vl'), d('vu'), i('il'), i('iu'), d('abstol'), i('m'), d('w'),
             d('z'), i('ldz'), i('isuppz'), d('work'), i('lwork'), i('iwork'), i('liwork'), i('info')],
    cblas=[(cv,'jobz'), (cv,'range'), (iv,'n'), (dp,'d'), (dp,'e'),
           (dv,'vl'), (dv,'vu'), (iv,'il'), (iv,'iu'), (dv,'abstol'), (ip,'m'), (dp,'w'),
           (dp,'z'), (iv,'ldz'), (ip,'isuppz'), (dp,'work'), (iv,'lwork'), (ip,'iwork'), (iv,'liwork')],
    ret='int'
)
SIGNATURES['sstevr'] = dict(
    fortran=[c('jobz'), c('range'), i('n'), f('d'), f('e'),
             f('vl'), f('vu'), i('il'), i('iu'), f('abstol'), i('m'), f('w'),
             f('z'), i('ldz'), i('isuppz'), f('work'), i('lwork'), i('iwork'), i('liwork'), i('info')],
    cblas=[(cv,'jobz'), (cv,'range'), (iv,'n'), (fp,'d'), (fp,'e'),
           (fv,'vl'), (fv,'vu'), (iv,'il'), (iv,'iu'), (fv,'abstol'), (ip,'m'), (fp,'w'),
           (fp,'z'), (iv,'ldz'), (ip,'isuppz'), (fp,'work'), (iv,'lwork'), (ip,'iwork'), (iv,'liwork')],
    ret='int'
)
SIGNATURES['dstevr'] = dict(
    fortran=[c('jobz'), c('range'), i('n'), d('d'), d('e'),
             d('vl'), d('vu'), i('il'), i('iu'), d('abstol'), i('m'), d('w'),
             d('z'), i('ldz'), i('isuppz'), d('work'), i('lwork'), i('iwork'), i('liwork'), i('info')],
    cblas=[(cv,'jobz'), (cv,'range'), (iv,'n'), (dp,'d'), (dp,'e'),
           (dv,'vl'), (dv,'vu'), (iv,'il'), (iv,'iu'), (dv,'abstol'), (ip,'m'), (dp,'w'),
           (dp,'z'), (iv,'ldz'), (ip,'isuppz'), (dp,'work'), (iv,'lwork'), (ip,'iwork'), (iv,'liwork')],
    ret='int'
)
SIGNATURES['spteqr'] = dict(
    fortran=[c('compz'), i('n'), f('d'), f('e'), f('z'), i('ldz'), f('work'), i('info')],
    cblas=[(cv,'compz'), (iv,'n'), (fp,'d'), (fp,'e'), (fp,'z'), (iv,'ldz'), (fp,'work')],
    ret='int'
)

# ============================================================================
# Unitary/orthogonal matrix generation (UNG*/ORG*)
# ============================================================================
SIGNATURES['cung2l'] = dict(
    fortran=[i('m'), i('n'), i('k'), fc('a'), i('lda'), cfc('tau'), fc('work'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (iv,'k'), (fcp,'a'), (iv,'lda'), (cfcp,'tau'), (fcp,'work')],
    ret='int'
)
SIGNATURES['zung2l'] = dict(
    fortran=[i('m'), i('n'), i('k'), dc('a'), i('lda'), cdc('tau'), dc('work'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (iv,'k'), (dcp,'a'), (iv,'lda'), (cdcp,'tau'), (dcp,'work')],
    ret='int'
)
SIGNATURES['cungbr'] = dict(
    fortran=[c('vect'), i('m'), i('n'), i('k'), fc('a'), i('lda'), cfc('tau'), fc('work'), i('lwork'), i('info')],
    cblas=[(cv,'vect'), (iv,'m'), (iv,'n'), (iv,'k'), (fcp,'a'), (iv,'lda'), (cfcp,'tau'), (fcp,'work'), (iv,'lwork')],
    ret='int'
)
SIGNATURES['zungbr'] = dict(
    fortran=[c('vect'), i('m'), i('n'), i('k'), dc('a'), i('lda'), cdc('tau'), dc('work'), i('lwork'), i('info')],
    cblas=[(cv,'vect'), (iv,'m'), (iv,'n'), (iv,'k'), (dcp,'a'), (iv,'lda'), (cdcp,'tau'), (dcp,'work'), (iv,'lwork')],
    ret='int'
)
SIGNATURES['cunghr'] = dict(
    fortran=[i('n'), i('ilo'), i('ihi'), fc('a'), i('lda'), cfc('tau'), fc('work'), i('lwork'), i('info')],
    cblas=[(iv,'n'), (iv,'ilo'), (iv,'ihi'), (fcp,'a'), (iv,'lda'), (cfcp,'tau'), (fcp,'work'), (iv,'lwork')],
    ret='int'
)
SIGNATURES['zunghr'] = dict(
    fortran=[i('n'), i('ilo'), i('ihi'), dc('a'), i('lda'), cdc('tau'), dc('work'), i('lwork'), i('info')],
    cblas=[(iv,'n'), (iv,'ilo'), (iv,'ihi'), (dcp,'a'), (iv,'lda'), (cdcp,'tau'), (dcp,'work'), (iv,'lwork')],
    ret='int'
)
SIGNATURES['cungl2'] = dict(
    fortran=[i('m'), i('n'), i('k'), fc('a'), i('lda'), cfc('tau'), fc('work'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (iv,'k'), (fcp,'a'), (iv,'lda'), (cfcp,'tau'), (fcp,'work')],
    ret='int'
)
SIGNATURES['zungl2'] = dict(
    fortran=[i('m'), i('n'), i('k'), dc('a'), i('lda'), cdc('tau'), dc('work'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (iv,'k'), (dcp,'a'), (iv,'lda'), (cdcp,'tau'), (dcp,'work')],
    ret='int'
)
SIGNATURES['cunglq'] = dict(
    fortran=[i('m'), i('n'), i('k'), fc('a'), i('lda'), cfc('tau'), fc('work'), i('lwork'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (iv,'k'), (fcp,'a'), (iv,'lda'), (cfcp,'tau'), (fcp,'work'), (iv,'lwork')],
    ret='int'
)
SIGNATURES['zunglq'] = dict(
    fortran=[i('m'), i('n'), i('k'), dc('a'), i('lda'), cdc('tau'), dc('work'), i('lwork'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (iv,'k'), (dcp,'a'), (iv,'lda'), (cdcp,'tau'), (dcp,'work'), (iv,'lwork')],
    ret='int'
)
SIGNATURES['cungql'] = dict(
    fortran=[i('m'), i('n'), i('k'), fc('a'), i('lda'), cfc('tau'), fc('work'), i('lwork'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (iv,'k'), (fcp,'a'), (iv,'lda'), (cfcp,'tau'), (fcp,'work'), (iv,'lwork')],
    ret='int'
)
SIGNATURES['zungql'] = dict(
    fortran=[i('m'), i('n'), i('k'), dc('a'), i('lda'), cdc('tau'), dc('work'), i('lwork'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (iv,'k'), (dcp,'a'), (iv,'lda'), (cdcp,'tau'), (dcp,'work'), (iv,'lwork')],
    ret='int'
)
SIGNATURES['cungr2'] = dict(
    fortran=[i('m'), i('n'), i('k'), fc('a'), i('lda'), cfc('tau'), fc('work'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (iv,'k'), (fcp,'a'), (iv,'lda'), (cfcp,'tau'), (fcp,'work')],
    ret='int'
)
SIGNATURES['zungr2'] = dict(
    fortran=[i('m'), i('n'), i('k'), dc('a'), i('lda'), cdc('tau'), dc('work'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (iv,'k'), (dcp,'a'), (iv,'lda'), (cdcp,'tau'), (dcp,'work')],
    ret='int'
)
SIGNATURES['cungrq'] = dict(
    fortran=[i('m'), i('n'), i('k'), fc('a'), i('lda'), cfc('tau'), fc('work'), i('lwork'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (iv,'k'), (fcp,'a'), (iv,'lda'), (cfcp,'tau'), (fcp,'work'), (iv,'lwork')],
    ret='int'
)
SIGNATURES['zungrq'] = dict(
    fortran=[i('m'), i('n'), i('k'), dc('a'), i('lda'), cdc('tau'), dc('work'), i('lwork'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (iv,'k'), (dcp,'a'), (iv,'lda'), (cdcp,'tau'), (dcp,'work'), (iv,'lwork')],
    ret='int'
)
SIGNATURES['cungtr'] = dict(
    fortran=[c('uplo'), i('n'), fc('a'), i('lda'), cfc('tau'), fc('work'), i('lwork'), i('info')],
    cblas=[(iv,'uplo'), (iv,'n'), (fcp,'a'), (iv,'lda'), (cfcp,'tau'), (fcp,'work'), (iv,'lwork')],
    ret='int', uplo_conv=True
)
SIGNATURES['zungtr'] = dict(
    fortran=[c('uplo'), i('n'), dc('a'), i('lda'), cdc('tau'), dc('work'), i('lwork'), i('info')],
    cblas=[(iv,'uplo'), (iv,'n'), (dcp,'a'), (iv,'lda'), (cdcp,'tau'), (dcp,'work'), (iv,'lwork')],
    ret='int', uplo_conv=True
)
# Real orthogonal variants
SIGNATURES['sorg2l'] = dict(
    fortran=[i('m'), i('n'), i('k'), f('a'), i('lda'), cf('tau'), f('work'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (iv,'k'), (fp,'a'), (iv,'lda'), (fp,'tau'), (fp,'work')],
    ret='int'
)
SIGNATURES['dorg2l'] = dict(
    fortran=[i('m'), i('n'), i('k'), d('a'), i('lda'), cd('tau'), d('work'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (iv,'k'), (dp,'a'), (iv,'lda'), (dp,'tau'), (dp,'work')],
    ret='int'
)
SIGNATURES['sorgl2'] = dict(
    fortran=[i('m'), i('n'), i('k'), f('a'), i('lda'), cf('tau'), f('work'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (iv,'k'), (fp,'a'), (iv,'lda'), (fp,'tau'), (fp,'work')],
    ret='int'
)
SIGNATURES['dorgl2'] = dict(
    fortran=[i('m'), i('n'), i('k'), d('a'), i('lda'), cd('tau'), d('work'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (iv,'k'), (dp,'a'), (iv,'lda'), (dp,'tau'), (dp,'work')],
    ret='int'
)
SIGNATURES['sorgr2'] = dict(
    fortran=[i('m'), i('n'), i('k'), f('a'), i('lda'), cf('tau'), f('work'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (iv,'k'), (fp,'a'), (iv,'lda'), (fp,'tau'), (fp,'work')],
    ret='int'
)
SIGNATURES['dorgr2'] = dict(
    fortran=[i('m'), i('n'), i('k'), d('a'), i('lda'), cd('tau'), d('work'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (iv,'k'), (dp,'a'), (iv,'lda'), (dp,'tau'), (dp,'work')],
    ret='int'
)

# ============================================================================
# Orthogonal matrix multiplication (UNM*/ORM*)
# ============================================================================
SIGNATURES['cunmlq'] = dict(
    fortran=[c('side'), c('trans'), i('m'), i('n'), i('k'),
             cfc('a'), i('lda'), cfc('tau'), fc('c'), i('ldc'), fc('work'), i('lwork'), i('info')],
    cblas=[(cv,'side'), (cv,'trans'), (iv,'m'), (iv,'n'), (iv,'k'),
           (cfcp,'a'), (iv,'lda'), (cfcp,'tau'), (fcp,'c'), (iv,'ldc'), (fcp,'work'), (iv,'lwork')],
    ret='int'
)
SIGNATURES['zunmlq'] = dict(
    fortran=[c('side'), c('trans'), i('m'), i('n'), i('k'),
             cdc('a'), i('lda'), cdc('tau'), dc('c'), i('ldc'), dc('work'), i('lwork'), i('info')],
    cblas=[(cv,'side'), (cv,'trans'), (iv,'m'), (iv,'n'), (iv,'k'),
           (cdcp,'a'), (iv,'lda'), (cdcp,'tau'), (dcp,'c'), (iv,'ldc'), (dcp,'work'), (iv,'lwork')],
    ret='int'
)
SIGNATURES['cunmql'] = dict(
    fortran=[c('side'), c('trans'), i('m'), i('n'), i('k'),
             cfc('a'), i('lda'), cfc('tau'), fc('c'), i('ldc'), fc('work'), i('lwork'), i('info')],
    cblas=[(cv,'side'), (cv,'trans'), (iv,'m'), (iv,'n'), (iv,'k'),
           (cfcp,'a'), (iv,'lda'), (cfcp,'tau'), (fcp,'c'), (iv,'ldc'), (fcp,'work'), (iv,'lwork')],
    ret='int'
)
SIGNATURES['zunmql'] = dict(
    fortran=[c('side'), c('trans'), i('m'), i('n'), i('k'),
             cdc('a'), i('lda'), cdc('tau'), dc('c'), i('ldc'), dc('work'), i('lwork'), i('info')],
    cblas=[(cv,'side'), (cv,'trans'), (iv,'m'), (iv,'n'), (iv,'k'),
           (cdcp,'a'), (iv,'lda'), (cdcp,'tau'), (dcp,'c'), (iv,'ldc'), (dcp,'work'), (iv,'lwork')],
    ret='int'
)
SIGNATURES['cunmr3'] = dict(
    fortran=[c('side'), c('trans'), i('m'), i('n'), i('k'), i('l'),
             cfc('a'), i('lda'), cfc('tau'), fc('c'), i('ldc'), fc('work'), i('info')],
    cblas=[(cv,'side'), (cv,'trans'), (iv,'m'), (iv,'n'), (iv,'k'), (iv,'l'),
           (cfcp,'a'), (iv,'lda'), (cfcp,'tau'), (fcp,'c'), (iv,'ldc'), (fcp,'work')],
    ret='int'
)
SIGNATURES['zunmr3'] = dict(
    fortran=[c('side'), c('trans'), i('m'), i('n'), i('k'), i('l'),
             cdc('a'), i('lda'), cdc('tau'), dc('c'), i('ldc'), dc('work'), i('info')],
    cblas=[(cv,'side'), (cv,'trans'), (iv,'m'), (iv,'n'), (iv,'k'), (iv,'l'),
           (cdcp,'a'), (iv,'lda'), (cdcp,'tau'), (dcp,'c'), (iv,'ldc'), (dcp,'work')],
    ret='int'
)
SIGNATURES['cunmrq'] = dict(
    fortran=[c('side'), c('trans'), i('m'), i('n'), i('k'),
             cfc('a'), i('lda'), cfc('tau'), fc('c'), i('ldc'), fc('work'), i('lwork'), i('info')],
    cblas=[(cv,'side'), (cv,'trans'), (iv,'m'), (iv,'n'), (iv,'k'),
           (cfcp,'a'), (iv,'lda'), (cfcp,'tau'), (fcp,'c'), (iv,'ldc'), (fcp,'work'), (iv,'lwork')],
    ret='int'
)
SIGNATURES['zunmrq'] = dict(
    fortran=[c('side'), c('trans'), i('m'), i('n'), i('k'),
             cdc('a'), i('lda'), cdc('tau'), dc('c'), i('ldc'), dc('work'), i('lwork'), i('info')],
    cblas=[(cv,'side'), (cv,'trans'), (iv,'m'), (iv,'n'), (iv,'k'),
           (cdcp,'a'), (iv,'lda'), (cdcp,'tau'), (dcp,'c'), (iv,'ldc'), (dcp,'work'), (iv,'lwork')],
    ret='int'
)
SIGNATURES['cunmrz'] = dict(
    fortran=[c('side'), c('trans'), i('m'), i('n'), i('k'), i('l'),
             cfc('a'), i('lda'), cfc('tau'), fc('c'), i('ldc'), fc('work'), i('lwork'), i('info')],
    cblas=[(cv,'side'), (cv,'trans'), (iv,'m'), (iv,'n'), (iv,'k'), (iv,'l'),
           (cfcp,'a'), (iv,'lda'), (cfcp,'tau'), (fcp,'c'), (iv,'ldc'), (fcp,'work'), (iv,'lwork')],
    ret='int'
)
SIGNATURES['zunmrz'] = dict(
    fortran=[c('side'), c('trans'), i('m'), i('n'), i('k'), i('l'),
             cdc('a'), i('lda'), cdc('tau'), dc('c'), i('ldc'), dc('work'), i('lwork'), i('info')],
    cblas=[(cv,'side'), (cv,'trans'), (iv,'m'), (iv,'n'), (iv,'k'), (iv,'l'),
           (cdcp,'a'), (iv,'lda'), (cdcp,'tau'), (dcp,'c'), (iv,'ldc'), (dcp,'work'), (iv,'lwork')],
    ret='int'
)
# Real orthogonal matrix multiplication
SIGNATURES['sormr3'] = dict(
    fortran=[c('side'), c('trans'), i('m'), i('n'), i('k'), i('l'),
             cf('a'), i('lda'), cf('tau'), f('c'), i('ldc'), f('work'), i('info')],
    cblas=[(cv,'side'), (cv,'trans'), (iv,'m'), (iv,'n'), (iv,'k'), (iv,'l'),
           (fp,'a'), (iv,'lda'), (fp,'tau'), (fp,'c'), (iv,'ldc'), (fp,'work')],
    ret='int'
)
SIGNATURES['dormr3'] = dict(
    fortran=[c('side'), c('trans'), i('m'), i('n'), i('k'), i('l'),
             cd('a'), i('lda'), cd('tau'), d('c'), i('ldc'), d('work'), i('info')],
    cblas=[(cv,'side'), (cv,'trans'), (iv,'m'), (iv,'n'), (iv,'k'), (iv,'l'),
           (dp,'a'), (iv,'lda'), (dp,'tau'), (dp,'c'), (iv,'ldc'), (dp,'work')],
    ret='int'
)
SIGNATURES['sormrz'] = dict(
    fortran=[c('side'), c('trans'), i('m'), i('n'), i('k'), i('l'),
             cf('a'), i('lda'), cf('tau'), f('c'), i('ldc'), f('work'), i('lwork'), i('info')],
    cblas=[(cv,'side'), (cv,'trans'), (iv,'m'), (iv,'n'), (iv,'k'), (iv,'l'),
           (fp,'a'), (iv,'lda'), (fp,'tau'), (fp,'c'), (iv,'ldc'), (fp,'work'), (iv,'lwork')],
    ret='int'
)
SIGNATURES['dormrz'] = dict(
    fortran=[c('side'), c('trans'), i('m'), i('n'), i('k'), i('l'),
             cd('a'), i('lda'), cd('tau'), d('c'), i('ldc'), d('work'), i('lwork'), i('info')],
    cblas=[(cv,'side'), (cv,'trans'), (iv,'m'), (iv,'n'), (iv,'k'), (iv,'l'),
           (dp,'a'), (iv,'lda'), (dp,'tau'), (dp,'c'), (iv,'ldc'), (dp,'work'), (iv,'lwork')],
    ret='int'
)
SIGNATURES['slarfb'] = dict(
    fortran=[c('side'), c('trans'), c('direct'), c('storev'),
             i('m'), i('n'), i('k'), cf('v'), i('ldv'), cf('t'), i('ldt'),
             f('c'), i('ldc'), f('work'), i('ldwork')],
    cblas=[(cv,'side'), (cv,'trans'), (cv,'direct'), (cv,'storev'),
           (iv,'m'), (iv,'n'), (iv,'k'), (fp,'v'), (iv,'ldv'), (fp,'t'), (iv,'ldt'),
           (fp,'c'), (iv,'ldc'), (fp,'work'), (iv,'ldwork')],
    ret='void'
)
SIGNATURES['dlarfb'] = dict(
    fortran=[c('side'), c('trans'), c('direct'), c('storev'),
             i('m'), i('n'), i('k'), cd('v'), i('ldv'), cd('t'), i('ldt'),
             d('c'), i('ldc'), d('work'), i('ldwork')],
    cblas=[(cv,'side'), (cv,'trans'), (cv,'direct'), (cv,'storev'),
           (iv,'m'), (iv,'n'), (iv,'k'), (dp,'v'), (iv,'ldv'), (dp,'t'), (iv,'ldt'),
           (dp,'c'), (iv,'ldc'), (dp,'work'), (iv,'ldwork')],
    ret='void'
)

# ============================================================================
# Generalized Schur (TGEVC/TGEXC/TGSEN/TGSJA/TGSNA/TGSY2/TGSYL)
# ============================================================================
SIGNATURES['ctgevc'] = dict(
    fortran=[c('side'), c('howmny'), i('select'), i('n'),
             cfc('s'), i('lds'), cfc('p'), i('ldp'),
             fc('vl'), i('ldvl'), fc('vr'), i('ldvr'),
             i('mm'), i('m'), fc('work'), f('rwork'), i('info')],
    cblas=[(cv,'side'), (cv,'howmny'), (ip,'select'), (iv,'n'),
           (cfcp,'s'), (iv,'lds'), (cfcp,'p'), (iv,'ldp'),
           (fcp,'vl'), (iv,'ldvl'), (fcp,'vr'), (iv,'ldvr'),
           (iv,'mm'), (ip,'m'), (fcp,'work'), (fp,'rwork')],
    ret='int'
)
SIGNATURES['ztgevc'] = dict(
    fortran=[c('side'), c('howmny'), i('select'), i('n'),
             cdc('s'), i('lds'), cdc('p'), i('ldp'),
             dc('vl'), i('ldvl'), dc('vr'), i('ldvr'),
             i('mm'), i('m'), dc('work'), d('rwork'), i('info')],
    cblas=[(cv,'side'), (cv,'howmny'), (ip,'select'), (iv,'n'),
           (cdcp,'s'), (iv,'lds'), (cdcp,'p'), (iv,'ldp'),
           (dcp,'vl'), (iv,'ldvl'), (dcp,'vr'), (iv,'ldvr'),
           (iv,'mm'), (ip,'m'), (dcp,'work'), (dp,'rwork')],
    ret='int'
)
SIGNATURES['stgevc'] = dict(
    fortran=[c('side'), c('howmny'), i('select'), i('n'),
             cf('s'), i('lds'), cf('p'), i('ldp'),
             f('vl'), i('ldvl'), f('vr'), i('ldvr'),
             i('mm'), i('m'), f('work'), i('info')],
    cblas=[(cv,'side'), (cv,'howmny'), (ip,'select'), (iv,'n'),
           (fp,'s'), (iv,'lds'), (fp,'p'), (iv,'ldp'),
           (fp,'vl'), (iv,'ldvl'), (fp,'vr'), (iv,'ldvr'),
           (iv,'mm'), (ip,'m'), (fp,'work')],
    ret='int'
)
SIGNATURES['dtgevc'] = dict(
    fortran=[c('side'), c('howmny'), i('select'), i('n'),
             cd('s'), i('lds'), cd('p'), i('ldp'),
             d('vl'), i('ldvl'), d('vr'), i('ldvr'),
             i('mm'), i('m'), d('work'), i('info')],
    cblas=[(cv,'side'), (cv,'howmny'), (ip,'select'), (iv,'n'),
           (dp,'s'), (iv,'lds'), (dp,'p'), (iv,'ldp'),
           (dp,'vl'), (iv,'ldvl'), (dp,'vr'), (iv,'ldvr'),
           (iv,'mm'), (ip,'m'), (dp,'work')],
    ret='int'
)
SIGNATURES['ctgexc'] = dict(
    fortran=[i('wantq'), i('wantz'), i('n'),
             fc('a'), i('lda'), fc('b'), i('ldb'),
             fc('q'), i('ldq'), fc('z'), i('ldz'),
             i('ifst'), i('ilst'), i('info')],
    cblas=[(iv,'wantq'), (iv,'wantz'), (iv,'n'),
           (fcp,'a'), (iv,'lda'), (fcp,'b'), (iv,'ldb'),
           (fcp,'q'), (iv,'ldq'), (fcp,'z'), (iv,'ldz'),
           (iv,'ifst'), (iv,'ilst')],
    ret='int'
)
SIGNATURES['ztgexc'] = dict(
    fortran=[i('wantq'), i('wantz'), i('n'),
             dc('a'), i('lda'), dc('b'), i('ldb'),
             dc('q'), i('ldq'), dc('z'), i('ldz'),
             i('ifst'), i('ilst'), i('info')],
    cblas=[(iv,'wantq'), (iv,'wantz'), (iv,'n'),
           (dcp,'a'), (iv,'lda'), (dcp,'b'), (iv,'ldb'),
           (dcp,'q'), (iv,'ldq'), (dcp,'z'), (iv,'ldz'),
           (iv,'ifst'), (iv,'ilst')],
    ret='int'
)
SIGNATURES['stgexc'] = dict(
    fortran=[i('wantq'), i('wantz'), i('n'),
             f('a'), i('lda'), f('b'), i('ldb'),
             f('q'), i('ldq'), f('z'), i('ldz'),
             i('ifst'), i('ilst'), f('work'), i('lwork'), i('info')],
    cblas=[(iv,'wantq'), (iv,'wantz'), (iv,'n'),
           (fp,'a'), (iv,'lda'), (fp,'b'), (iv,'ldb'),
           (fp,'q'), (iv,'ldq'), (fp,'z'), (iv,'ldz'),
           (ip,'ifst'), (ip,'ilst'), (fp,'work'), (iv,'lwork')],
    ret='int'
)
SIGNATURES['dtgexc'] = dict(
    fortran=[i('wantq'), i('wantz'), i('n'),
             d('a'), i('lda'), d('b'), i('ldb'),
             d('q'), i('ldq'), d('z'), i('ldz'),
             i('ifst'), i('ilst'), d('work'), i('lwork'), i('info')],
    cblas=[(iv,'wantq'), (iv,'wantz'), (iv,'n'),
           (dp,'a'), (iv,'lda'), (dp,'b'), (iv,'ldb'),
           (dp,'q'), (iv,'ldq'), (dp,'z'), (iv,'ldz'),
           (ip,'ifst'), (ip,'ilst'), (dp,'work'), (iv,'lwork')],
    ret='int'
)
SIGNATURES['ctgsen'] = dict(
    fortran=[i('ijob'), i('wantq'), i('wantz'), i('select'), i('n'),
             fc('a'), i('lda'), fc('b'), i('ldb'), fc('alpha'), fc('beta'),
             fc('q'), i('ldq'), fc('z'), i('ldz'),
             i('m'), f('pl'), f('pr'), f('dif'),
             fc('work'), i('lwork'), i('iwork'), i('liwork'), i('info')],
    cblas=[(iv,'ijob'), (iv,'wantq'), (iv,'wantz'), (ip,'select'), (iv,'n'),
           (fcp,'a'), (iv,'lda'), (fcp,'b'), (iv,'ldb'), (fcp,'alpha'), (fcp,'beta'),
           (fcp,'q'), (iv,'ldq'), (fcp,'z'), (iv,'ldz'),
           (ip,'m'), (fp,'pl'), (fp,'pr'), (fp,'dif'),
           (fcp,'work'), (iv,'lwork'), (ip,'iwork'), (iv,'liwork')],
    ret='int'
)
SIGNATURES['ztgsen'] = dict(
    fortran=[i('ijob'), i('wantq'), i('wantz'), i('select'), i('n'),
             dc('a'), i('lda'), dc('b'), i('ldb'), dc('alpha'), dc('beta'),
             dc('q'), i('ldq'), dc('z'), i('ldz'),
             i('m'), d('pl'), d('pr'), d('dif'),
             dc('work'), i('lwork'), i('iwork'), i('liwork'), i('info')],
    cblas=[(iv,'ijob'), (iv,'wantq'), (iv,'wantz'), (ip,'select'), (iv,'n'),
           (dcp,'a'), (iv,'lda'), (dcp,'b'), (iv,'ldb'), (dcp,'alpha'), (dcp,'beta'),
           (dcp,'q'), (iv,'ldq'), (dcp,'z'), (iv,'ldz'),
           (ip,'m'), (dp,'pl'), (dp,'pr'), (dp,'dif'),
           (dcp,'work'), (iv,'lwork'), (ip,'iwork'), (iv,'liwork')],
    ret='int'
)
SIGNATURES['stgsen'] = dict(
    fortran=[i('ijob'), i('wantq'), i('wantz'), i('select'), i('n'),
             f('a'), i('lda'), f('b'), i('ldb'), f('alphar'), f('alphai'), f('beta'),
             f('q'), i('ldq'), f('z'), i('ldz'),
             i('m'), f('pl'), f('pr'), f('dif'),
             f('work'), i('lwork'), i('iwork'), i('liwork'), i('info')],
    cblas=[(iv,'ijob'), (iv,'wantq'), (iv,'wantz'), (ip,'select'), (iv,'n'),
           (fp,'a'), (iv,'lda'), (fp,'b'), (iv,'ldb'), (fp,'alphar'), (fp,'alphai'), (fp,'beta'),
           (fp,'q'), (iv,'ldq'), (fp,'z'), (iv,'ldz'),
           (ip,'m'), (fp,'pl'), (fp,'pr'), (fp,'dif'),
           (fp,'work'), (iv,'lwork'), (ip,'iwork'), (iv,'liwork')],
    ret='int'
)
SIGNATURES['dtgsen'] = dict(
    fortran=[i('ijob'), i('wantq'), i('wantz'), i('select'), i('n'),
             d('a'), i('lda'), d('b'), i('ldb'), d('alphar'), d('alphai'), d('beta'),
             d('q'), i('ldq'), d('z'), i('ldz'),
             i('m'), d('pl'), d('pr'), d('dif'),
             d('work'), i('lwork'), i('iwork'), i('liwork'), i('info')],
    cblas=[(iv,'ijob'), (iv,'wantq'), (iv,'wantz'), (ip,'select'), (iv,'n'),
           (dp,'a'), (iv,'lda'), (dp,'b'), (iv,'ldb'), (dp,'alphar'), (dp,'alphai'), (dp,'beta'),
           (dp,'q'), (iv,'ldq'), (dp,'z'), (iv,'ldz'),
           (ip,'m'), (dp,'pl'), (dp,'pr'), (dp,'dif'),
           (dp,'work'), (iv,'lwork'), (ip,'iwork'), (iv,'liwork')],
    ret='int'
)
SIGNATURES['ctgsja'] = dict(
    fortran=[c('jobu'), c('jobv'), c('jobq'), i('m'), i('p'), i('n'), i('k'), i('l'),
             fc('a'), i('lda'), fc('b'), i('ldb'), f('tola'), f('tolb'), f('alpha'), f('beta'),
             fc('u'), i('ldu'), fc('v'), i('ldv'), fc('q'), i('ldq'),
             fc('work'), i('ncycle'), i('info')],
    cblas=[(cv,'jobu'), (cv,'jobv'), (cv,'jobq'), (iv,'m'), (iv,'p'), (iv,'n'), (iv,'k'), (iv,'l'),
           (fcp,'a'), (iv,'lda'), (fcp,'b'), (iv,'ldb'), (fv,'tola'), (fv,'tolb'), (fp,'alpha'), (fp,'beta'),
           (fcp,'u'), (iv,'ldu'), (fcp,'v'), (iv,'ldv'), (fcp,'q'), (iv,'ldq'),
           (fcp,'work'), (ip,'ncycle')],
    ret='int'
)
SIGNATURES['ztgsja'] = dict(
    fortran=[c('jobu'), c('jobv'), c('jobq'), i('m'), i('p'), i('n'), i('k'), i('l'),
             dc('a'), i('lda'), dc('b'), i('ldb'), d('tola'), d('tolb'), d('alpha'), d('beta'),
             dc('u'), i('ldu'), dc('v'), i('ldv'), dc('q'), i('ldq'),
             dc('work'), i('ncycle'), i('info')],
    cblas=[(cv,'jobu'), (cv,'jobv'), (cv,'jobq'), (iv,'m'), (iv,'p'), (iv,'n'), (iv,'k'), (iv,'l'),
           (dcp,'a'), (iv,'lda'), (dcp,'b'), (iv,'ldb'), (dv,'tola'), (dv,'tolb'), (dp,'alpha'), (dp,'beta'),
           (dcp,'u'), (iv,'ldu'), (dcp,'v'), (iv,'ldv'), (dcp,'q'), (iv,'ldq'),
           (dcp,'work'), (ip,'ncycle')],
    ret='int'
)
SIGNATURES['stgsja'] = dict(
    fortran=[c('jobu'), c('jobv'), c('jobq'), i('m'), i('p'), i('n'), i('k'), i('l'),
             f('a'), i('lda'), f('b'), i('ldb'), f('tola'), f('tolb'), f('alpha'), f('beta'),
             f('u'), i('ldu'), f('v'), i('ldv'), f('q'), i('ldq'),
             f('work'), i('ncycle'), i('info')],
    cblas=[(cv,'jobu'), (cv,'jobv'), (cv,'jobq'), (iv,'m'), (iv,'p'), (iv,'n'), (iv,'k'), (iv,'l'),
           (fp,'a'), (iv,'lda'), (fp,'b'), (iv,'ldb'), (fv,'tola'), (fv,'tolb'), (fp,'alpha'), (fp,'beta'),
           (fp,'u'), (iv,'ldu'), (fp,'v'), (iv,'ldv'), (fp,'q'), (iv,'ldq'),
           (fp,'work'), (ip,'ncycle')],
    ret='int'
)
SIGNATURES['dtgsja'] = dict(
    fortran=[c('jobu'), c('jobv'), c('jobq'), i('m'), i('p'), i('n'), i('k'), i('l'),
             d('a'), i('lda'), d('b'), i('ldb'), d('tola'), d('tolb'), d('alpha'), d('beta'),
             d('u'), i('ldu'), d('v'), i('ldv'), d('q'), i('ldq'),
             d('work'), i('ncycle'), i('info')],
    cblas=[(cv,'jobu'), (cv,'jobv'), (cv,'jobq'), (iv,'m'), (iv,'p'), (iv,'n'), (iv,'k'), (iv,'l'),
           (dp,'a'), (iv,'lda'), (dp,'b'), (iv,'ldb'), (dv,'tola'), (dv,'tolb'), (dp,'alpha'), (dp,'beta'),
           (dp,'u'), (iv,'ldu'), (dp,'v'), (iv,'ldv'), (dp,'q'), (iv,'ldq'),
           (dp,'work'), (ip,'ncycle')],
    ret='int'
)
SIGNATURES['ctgsna'] = dict(
    fortran=[c('job'), c('howmny'), i('select'), i('n'),
             cfc('a'), i('lda'), cfc('b'), i('ldb'),
             cfc('vl'), i('ldvl'), cfc('vr'), i('ldvr'),
             f('s'), f('dif'), i('mm'), i('m'), fc('work'), i('lwork'), i('iwork'), i('info')],
    cblas=[(cv,'job'), (cv,'howmny'), (ip,'select'), (iv,'n'),
           (cfcp,'a'), (iv,'lda'), (cfcp,'b'), (iv,'ldb'),
           (cfcp,'vl'), (iv,'ldvl'), (cfcp,'vr'), (iv,'ldvr'),
           (fp,'s'), (fp,'dif'), (iv,'mm'), (ip,'m'), (fcp,'work'), (iv,'lwork'), (ip,'iwork')],
    ret='int'
)
SIGNATURES['ztgsna'] = dict(
    fortran=[c('job'), c('howmny'), i('select'), i('n'),
             cdc('a'), i('lda'), cdc('b'), i('ldb'),
             cdc('vl'), i('ldvl'), cdc('vr'), i('ldvr'),
             d('s'), d('dif'), i('mm'), i('m'), dc('work'), i('lwork'), i('iwork'), i('info')],
    cblas=[(cv,'job'), (cv,'howmny'), (ip,'select'), (iv,'n'),
           (cdcp,'a'), (iv,'lda'), (cdcp,'b'), (iv,'ldb'),
           (cdcp,'vl'), (iv,'ldvl'), (cdcp,'vr'), (iv,'ldvr'),
           (dp,'s'), (dp,'dif'), (iv,'mm'), (ip,'m'), (dcp,'work'), (iv,'lwork'), (ip,'iwork')],
    ret='int'
)
SIGNATURES['stgsna'] = dict(
    fortran=[c('job'), c('howmny'), i('select'), i('n'),
             cf('a'), i('lda'), cf('b'), i('ldb'),
             cf('vl'), i('ldvl'), cf('vr'), i('ldvr'),
             f('s'), f('dif'), i('mm'), i('m'), f('work'), i('lwork'), i('iwork'), i('info')],
    cblas=[(cv,'job'), (cv,'howmny'), (ip,'select'), (iv,'n'),
           (fp,'a'), (iv,'lda'), (fp,'b'), (iv,'ldb'),
           (fp,'vl'), (iv,'ldvl'), (fp,'vr'), (iv,'ldvr'),
           (fp,'s'), (fp,'dif'), (iv,'mm'), (ip,'m'), (fp,'work'), (iv,'lwork'), (ip,'iwork')],
    ret='int'
)
SIGNATURES['dtgsna'] = dict(
    fortran=[c('job'), c('howmny'), i('select'), i('n'),
             cd('a'), i('lda'), cd('b'), i('ldb'),
             cd('vl'), i('ldvl'), cd('vr'), i('ldvr'),
             d('s'), d('dif'), i('mm'), i('m'), d('work'), i('lwork'), i('iwork'), i('info')],
    cblas=[(cv,'job'), (cv,'howmny'), (ip,'select'), (iv,'n'),
           (dp,'a'), (iv,'lda'), (dp,'b'), (iv,'ldb'),
           (dp,'vl'), (iv,'ldvl'), (dp,'vr'), (iv,'ldvr'),
           (dp,'s'), (dp,'dif'), (iv,'mm'), (ip,'m'), (dp,'work'), (iv,'lwork'), (ip,'iwork')],
    ret='int'
)
SIGNATURES['ctgsy2'] = dict(
    fortran=[c('trans'), i('ijob'), i('m'), i('n'),
             cfc('a'), i('lda'), cfc('b'), i('ldb'), fc('c'), i('ldc'),
             cfc('d'), i('ldd'), cfc('e'), i('lde'), fc('f'), i('ldf'),
             f('scale'), f('rdsum'), f('rdscal'), i('info')],
    cblas=[(cv,'trans'), (iv,'ijob'), (iv,'m'), (iv,'n'),
           (cfcp,'a'), (iv,'lda'), (cfcp,'b'), (iv,'ldb'), (fcp,'c'), (iv,'ldc'),
           (cfcp,'d'), (iv,'ldd'), (cfcp,'e'), (iv,'lde'), (fcp,'f'), (iv,'ldf'),
           (fp,'scale'), (fp,'rdsum'), (fp,'rdscal')],
    ret='int'
)
SIGNATURES['ztgsy2'] = dict(
    fortran=[c('trans'), i('ijob'), i('m'), i('n'),
             cdc('a'), i('lda'), cdc('b'), i('ldb'), dc('c'), i('ldc'),
             cdc('d'), i('ldd'), cdc('e'), i('lde'), dc('f'), i('ldf'),
             d('scale'), d('rdsum'), d('rdscal'), i('info')],
    cblas=[(cv,'trans'), (iv,'ijob'), (iv,'m'), (iv,'n'),
           (cdcp,'a'), (iv,'lda'), (cdcp,'b'), (iv,'ldb'), (dcp,'c'), (iv,'ldc'),
           (cdcp,'d'), (iv,'ldd'), (cdcp,'e'), (iv,'lde'), (dcp,'f'), (iv,'ldf'),
           (dp,'scale'), (dp,'rdsum'), (dp,'rdscal')],
    ret='int'
)
SIGNATURES['stgsy2'] = dict(
    fortran=[c('trans'), i('ijob'), i('m'), i('n'),
             cf('a'), i('lda'), cf('b'), i('ldb'), f('c'), i('ldc'),
             cf('d'), i('ldd'), cf('e'), i('lde'), f('f'), i('ldf'),
             f('scale'), f('rdsum'), f('rdscal'), i('iwork'), i('pq'), i('info')],
    cblas=[(cv,'trans'), (iv,'ijob'), (iv,'m'), (iv,'n'),
           (fp,'a'), (iv,'lda'), (fp,'b'), (iv,'ldb'), (fp,'c'), (iv,'ldc'),
           (fp,'d'), (iv,'ldd'), (fp,'e'), (iv,'lde'), (fp,'f'), (iv,'ldf'),
           (fp,'scale'), (fp,'rdsum'), (fp,'rdscal'), (ip,'iwork'), (ip,'pq')],
    ret='int'
)
SIGNATURES['dtgsy2'] = dict(
    fortran=[c('trans'), i('ijob'), i('m'), i('n'),
             cd('a'), i('lda'), cd('b'), i('ldb'), d('c'), i('ldc'),
             cd('d'), i('ldd'), cd('e'), i('lde'), d('f'), i('ldf'),
             d('scale'), d('rdsum'), d('rdscal'), i('iwork'), i('pq'), i('info')],
    cblas=[(cv,'trans'), (iv,'ijob'), (iv,'m'), (iv,'n'),
           (dp,'a'), (iv,'lda'), (dp,'b'), (iv,'ldb'), (dp,'c'), (iv,'ldc'),
           (dp,'d'), (iv,'ldd'), (dp,'e'), (iv,'lde'), (dp,'f'), (iv,'ldf'),
           (dp,'scale'), (dp,'rdsum'), (dp,'rdscal'), (ip,'iwork'), (ip,'pq')],
    ret='int'
)
SIGNATURES['ctgsyl'] = dict(
    fortran=[c('trans'), i('ijob'), i('m'), i('n'),
             cfc('a'), i('lda'), cfc('b'), i('ldb'), fc('c'), i('ldc'),
             cfc('d'), i('ldd'), cfc('e'), i('lde'), fc('f'), i('ldf'),
             f('scale'), f('dif'), fc('work'), i('lwork'), i('iwork'), i('info')],
    cblas=[(cv,'trans'), (iv,'ijob'), (iv,'m'), (iv,'n'),
           (cfcp,'a'), (iv,'lda'), (cfcp,'b'), (iv,'ldb'), (fcp,'c'), (iv,'ldc'),
           (cfcp,'d'), (iv,'ldd'), (cfcp,'e'), (iv,'lde'), (fcp,'f'), (iv,'ldf'),
           (fp,'scale'), (fp,'dif'), (fcp,'work'), (iv,'lwork'), (ip,'iwork')],
    ret='int'
)
SIGNATURES['ztgsyl'] = dict(
    fortran=[c('trans'), i('ijob'), i('m'), i('n'),
             cdc('a'), i('lda'), cdc('b'), i('ldb'), dc('c'), i('ldc'),
             cdc('d'), i('ldd'), cdc('e'), i('lde'), dc('f'), i('ldf'),
             d('scale'), d('dif'), dc('work'), i('lwork'), i('iwork'), i('info')],
    cblas=[(cv,'trans'), (iv,'ijob'), (iv,'m'), (iv,'n'),
           (cdcp,'a'), (iv,'lda'), (cdcp,'b'), (iv,'ldb'), (dcp,'c'), (iv,'ldc'),
           (cdcp,'d'), (iv,'ldd'), (cdcp,'e'), (iv,'lde'), (dcp,'f'), (iv,'ldf'),
           (dp,'scale'), (dp,'dif'), (dcp,'work'), (iv,'lwork'), (ip,'iwork')],
    ret='int'
)
SIGNATURES['stgsyl'] = dict(
    fortran=[c('trans'), i('ijob'), i('m'), i('n'),
             cf('a'), i('lda'), cf('b'), i('ldb'), f('c'), i('ldc'),
             cf('d'), i('ldd'), cf('e'), i('lde'), f('f'), i('ldf'),
             f('scale'), f('dif'), f('work'), i('lwork'), i('iwork'), i('info')],
    cblas=[(cv,'trans'), (iv,'ijob'), (iv,'m'), (iv,'n'),
           (fp,'a'), (iv,'lda'), (fp,'b'), (iv,'ldb'), (fp,'c'), (iv,'ldc'),
           (fp,'d'), (iv,'ldd'), (fp,'e'), (iv,'lde'), (fp,'f'), (iv,'ldf'),
           (fp,'scale'), (fp,'dif'), (fp,'work'), (iv,'lwork'), (ip,'iwork')],
    ret='int'
)
SIGNATURES['dtgsyl'] = dict(
    fortran=[c('trans'), i('ijob'), i('m'), i('n'),
             cd('a'), i('lda'), cd('b'), i('ldb'), d('c'), i('ldc'),
             cd('d'), i('ldd'), cd('e'), i('lde'), d('f'), i('ldf'),
             d('scale'), d('dif'), d('work'), i('lwork'), i('iwork'), i('info')],
    cblas=[(cv,'trans'), (iv,'ijob'), (iv,'m'), (iv,'n'),
           (dp,'a'), (iv,'lda'), (dp,'b'), (iv,'ldb'), (dp,'c'), (iv,'ldc'),
           (dp,'d'), (iv,'ldd'), (dp,'e'), (iv,'lde'), (dp,'f'), (iv,'ldf'),
           (dp,'scale'), (dp,'dif'), (dp,'work'), (iv,'lwork'), (ip,'iwork')],
    ret='int'
)

# ============================================================================
# TREVC - eigenvectors of triangular matrix
# ============================================================================
SIGNATURES['ctrevc'] = dict(
    fortran=[c('side'), c('howmny'), i('select'), i('n'),
             cfc('t'), i('ldt'), fc('vl'), i('ldvl'), fc('vr'), i('ldvr'),
             i('mm'), i('m'), fc('work'), f('rwork'), i('info')],
    cblas=[(cv,'side'), (cv,'howmny'), (ip,'select'), (iv,'n'),
           (cfcp,'t'), (iv,'ldt'), (fcp,'vl'), (iv,'ldvl'), (fcp,'vr'), (iv,'ldvr'),
           (iv,'mm'), (ip,'m'), (fcp,'work'), (fp,'rwork')],
    ret='int'
)
SIGNATURES['ztrevc'] = dict(
    fortran=[c('side'), c('howmny'), i('select'), i('n'),
             cdc('t'), i('ldt'), dc('vl'), i('ldvl'), dc('vr'), i('ldvr'),
             i('mm'), i('m'), dc('work'), d('rwork'), i('info')],
    cblas=[(cv,'side'), (cv,'howmny'), (ip,'select'), (iv,'n'),
           (cdcp,'t'), (iv,'ldt'), (dcp,'vl'), (iv,'ldvl'), (dcp,'vr'), (iv,'ldvr'),
           (iv,'mm'), (ip,'m'), (dcp,'work'), (dp,'rwork')],
    ret='int'
)
SIGNATURES['strevc'] = dict(
    fortran=[c('side'), c('howmny'), i('select'), i('n'),
             cf('t'), i('ldt'), f('vl'), i('ldvl'), f('vr'), i('ldvr'),
             i('mm'), i('m'), f('work'), i('info')],
    cblas=[(cv,'side'), (cv,'howmny'), (ip,'select'), (iv,'n'),
           (fp,'t'), (iv,'ldt'), (fp,'vl'), (iv,'ldvl'), (fp,'vr'), (iv,'ldvr'),
           (iv,'mm'), (ip,'m'), (fp,'work')],
    ret='int'
)
SIGNATURES['dtrevc'] = dict(
    fortran=[c('side'), c('howmny'), i('select'), i('n'),
             cd('t'), i('ldt'), d('vl'), i('ldvl'), d('vr'), i('ldvr'),
             i('mm'), i('m'), d('work'), i('info')],
    cblas=[(cv,'side'), (cv,'howmny'), (ip,'select'), (iv,'n'),
           (dp,'t'), (iv,'ldt'), (dp,'vl'), (iv,'ldvl'), (dp,'vr'), (iv,'ldvr'),
           (iv,'mm'), (ip,'m'), (dp,'work')],
    ret='int'
)

# ============================================================================
# TZRZF - reduction to upper triangular form
# ============================================================================
SIGNATURES['ctzrzf'] = dict(
    fortran=[i('m'), i('n'), fc('a'), i('lda'), fc('tau'), fc('work'), i('lwork'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (fcp,'a'), (iv,'lda'), (fcp,'tau'), (fcp,'work'), (iv,'lwork')],
    ret='int'
)
SIGNATURES['ztzrzf'] = dict(
    fortran=[i('m'), i('n'), dc('a'), i('lda'), dc('tau'), dc('work'), i('lwork'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (dcp,'a'), (iv,'lda'), (dcp,'tau'), (dcp,'work'), (iv,'lwork')],
    ret='int'
)
SIGNATURES['stzrzf'] = dict(
    fortran=[i('m'), i('n'), f('a'), i('lda'), f('tau'), f('work'), i('lwork'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (fp,'a'), (iv,'lda'), (fp,'tau'), (fp,'work'), (iv,'lwork')],
    ret='int'
)
SIGNATURES['dtzrzf'] = dict(
    fortran=[i('m'), i('n'), d('a'), i('lda'), d('tau'), d('work'), i('lwork'), i('info')],
    cblas=[(iv,'m'), (iv,'n'), (dp,'a'), (iv,'lda'), (dp,'tau'), (dp,'work'), (iv,'lwork')],
    ret='int'
)

# ============================================================================
# syequb - handled specially (multi-function file) - only need cblas wrappers
# The stub .c file (syequb.c) already has correct implementations
# We only need to add cblas wrappers for ssyequb/dsyequb/cheequb/zheequb
# ============================================================================
# 'syequb' is a multi-function file: adds cblas wrappers for ssyequb/dsyequb/cheequb/zheequb
SIGNATURES['ssyequb'] = dict(
    # No stub file to fix (syequb.c already has correct ssyequb_)
    stub_file=None,
    fortran=[c('uplo'), i('n'), cf('a'), i('lda'), f('s'), f('scond'), f('amax'), f('work'), i('info')],
    cblas=[(iv,'uplo'), (iv,'n'), (fp,'a'), (iv,'lda'), (fp,'s'), (fp,'scond'), (fp,'amax'), (fp,'work')],
    ret='int', uplo_conv=True
)
SIGNATURES['dsyequb'] = dict(
    stub_file=None,
    fortran=[c('uplo'), i('n'), cd('a'), i('lda'), d('s'), d('scond'), d('amax'), d('work'), i('info')],
    cblas=[(iv,'uplo'), (iv,'n'), (dp,'a'), (iv,'lda'), (dp,'s'), (dp,'scond'), (dp,'amax'), (dp,'work')],
    ret='int', uplo_conv=True
)
SIGNATURES['cheequb'] = dict(
    stub_file=None,
    fortran=[c('uplo'), i('n'), cfc('a'), i('lda'), f('s'), f('scond'), f('amax'), fc('work'), i('info')],
    cblas=[(iv,'uplo'), (iv,'n'), (cfcp,'a'), (iv,'lda'), (fp,'s'), (fp,'scond'), (fp,'amax'), (fcp,'work')],
    ret='int', uplo_conv=True
)
SIGNATURES['zheequb'] = dict(
    stub_file=None,
    fortran=[c('uplo'), i('n'), cdc('a'), i('lda'), d('s'), d('scond'), d('amax'), dc('work'), i('info')],
    cblas=[(iv,'uplo'), (iv,'n'), (dcp,'a'), (iv,'lda'), (dp,'s'), (dp,'scond'), (dp,'amax'), (dcp,'work')],
    ret='int', uplo_conv=True
)

# ============================================================================
# slaqps (already has correct stub sig, just needs cblas wrapper)
# ============================================================================
SIGNATURES['slaqps'] = dict(
    stub_file=None,  # Already has correct sig
    fortran=[i('m'), i('n'), i('offset'), i('nb'), i('kb'), f('a'), i('lda'),
             i('jpvt'), f('tau'), f('vn1'), f('vn2'), f('auxv'), f('f'), i('ldf')],
    cblas=[(iv,'m'), (iv,'n'), (iv,'offset'), (iv,'nb'), (ip,'kb'), (fp,'a'), (iv,'lda'),
           (ip,'jpvt'), (fp,'tau'), (fp,'vn1'), (fp,'vn2'), (fp,'auxv'), (fp,'f'), (iv,'ldf')],
    ret='void'
)

# dgees - already has correct stub sig
SIGNATURES['dgees'] = dict(
    stub_file=None,  # Already has correct sig
    fortran=[c('jobvs'), c('sort'), ('void *', 'select'), i('n'), d('a'), i('lda'),
             i('sdim'), d('wr'), d('wi'), d('vs'), i('ldvs'),
             d('work'), i('lwork'), i('bwork'), i('info')],
    cblas=[(cv,'jobvs'), (cv,'sort'), ('void *', 'select'), (iv,'n'), (dp,'a'), (iv,'lda'),
           (ip,'sdim'), (dp,'wr'), (dp,'wi'), (dp,'vs'), (iv,'ldvs'),
           (dp,'work'), (iv,'lwork'), (ip,'bwork')],
    ret='int'
)

# dgtsvx - already has correct sig
SIGNATURES['dgtsvx'] = dict(
    stub_file=None,
    fortran=[c('fact'), c('trans'), i('n'), i('nrhs'),
             cd('dl'), cd('d'), cd('du'), d('dlf'), d('df'), d('duf'), d('du2'),
             i('ipiv'), cd('b'), i('ldb'), d('x'), i('ldx'),
             d('rcond'), d('ferr'), d('berr'), d('work'), i('iwork'), i('info')],
    cblas=[(cv,'fact'), (cv,'trans'), (iv,'n'), (iv,'nrhs'),
           (dp,'dl'), (dp,'d'), (dp,'du'), (dp,'dlf'), (dp,'df'), (dp,'duf'), (dp,'du2'),
           (ip,'ipiv'), (dp,'b'), (iv,'ldb'), (dp,'x'), (iv,'ldx'),
           (dp,'rcond'), (dp,'ferr'), (dp,'berr'), (dp,'work'), (ip,'iwork')],
    ret='int'
)

# ============================================================================
# CATEGORY 2A/2B: stubs with EXISTING cblas wrappers in decomp or comp
# Only fortran params needed (cblas wrappers already exist, not regenerated)
# ============================================================================

# GBCON - general banded condition number estimator
SIGNATURES['cgbcon'] = dict(
    fortran=[c('norm'), i('n'), i('kl'), i('ku'), fc('ab'), i('ldab'),
             i('ipiv'), f('anorm'), f('rcond'), fc('work'), f('rwork'), i('info')],
    cblas=[], ret='int')
SIGNATURES['zgbcon'] = dict(
    fortran=[c('norm'), i('n'), i('kl'), i('ku'), dc('ab'), i('ldab'),
             i('ipiv'), d('anorm'), d('rcond'), dc('work'), d('rwork'), i('info')],
    cblas=[], ret='int')

# GEHRD - blocked Hessenberg reduction
SIGNATURES['cgehrd'] = dict(
    fortran=[i('n'), i('ilo'), i('ihi'), fc('a'), i('lda'),
             fc('tau'), fc('work'), i('lwork'), i('info')],
    cblas=[], ret='int')
SIGNATURES['zgehrd'] = dict(
    fortran=[i('n'), i('ilo'), i('ihi'), dc('a'), i('lda'),
             dc('tau'), dc('work'), i('lwork'), i('info')],
    cblas=[], ret='int')

# GELQF - blocked LQ factorization
SIGNATURES['cgelqf'] = dict(
    fortran=[i('m'), i('n'), fc('a'), i('lda'), fc('tau'),
             fc('work'), i('lwork'), i('info')],
    cblas=[], ret='int')
SIGNATURES['zgelqf'] = dict(
    fortran=[i('m'), i('n'), dc('a'), i('lda'), dc('tau'),
             dc('work'), i('lwork'), i('info')],
    cblas=[], ret='int')

# GTCON - tridiagonal condition estimator
SIGNATURES['cgtcon'] = dict(
    fortran=[c('norm'), i('n'), fc('dl'), fc('d'), fc('du'), fc('du2'),
             i('ipiv'), f('anorm'), f('rcond'), fc('work'), i('info')],
    cblas=[], ret='int')
SIGNATURES['zgtcon'] = dict(
    fortran=[c('norm'), i('n'), dc('dl'), dc('d'), dc('du'), dc('du2'),
             i('ipiv'), d('anorm'), d('rcond'), dc('work'), i('info')],
    cblas=[], ret='int')

# HECON - Hermitian indefinite condition estimator
SIGNATURES['checon'] = dict(
    fortran=[c('uplo'), i('n'), fc('a'), i('lda'), i('ipiv'),
             f('anorm'), f('rcond'), fc('work'), i('info')],
    cblas=[], ret='int')
SIGNATURES['zhecon'] = dict(
    fortran=[c('uplo'), i('n'), dc('a'), i('lda'), i('ipiv'),
             d('anorm'), d('rcond'), dc('work'), i('info')],
    cblas=[], ret='int')

# HETRF - Hermitian indefinite factorization (blocked)
SIGNATURES['chetrf'] = dict(
    fortran=[c('uplo'), i('n'), fc('a'), i('lda'), i('ipiv'),
             fc('work'), i('lwork'), i('info')],
    cblas=[], ret='int')
SIGNATURES['zhetrf'] = dict(
    fortran=[c('uplo'), i('n'), dc('a'), i('lda'), i('ipiv'),
             dc('work'), i('lwork'), i('info')],
    cblas=[], ret='int')

# HETRS - Hermitian indefinite solve
SIGNATURES['chetrs'] = dict(
    fortran=[c('uplo'), i('n'), i('nrhs'), fc('a'), i('lda'),
             i('ipiv'), fc('b'), i('ldb'), i('info')],
    cblas=[], ret='int')
SIGNATURES['zhetrs'] = dict(
    fortran=[c('uplo'), i('n'), i('nrhs'), dc('a'), i('lda'),
             i('ipiv'), dc('b'), i('ldb'), i('info')],
    cblas=[], ret='int')

# PBCON - positive definite banded condition estimator
SIGNATURES['cpbcon'] = dict(
    fortran=[c('uplo'), i('n'), i('kd'), fc('ab'), i('ldab'),
             f('anorm'), f('rcond'), fc('work'), f('rwork'), i('info')],
    cblas=[], ret='int')
SIGNATURES['zpbcon'] = dict(
    fortran=[c('uplo'), i('n'), i('kd'), dc('ab'), i('ldab'),
             d('anorm'), d('rcond'), dc('work'), d('rwork'), i('info')],
    cblas=[], ret='int')
SIGNATURES['spbcon'] = dict(
    fortran=[c('uplo'), i('n'), i('kd'), f('ab'), i('ldab'),
             f('anorm'), f('rcond'), f('work'), i('iwork'), i('info')],
    cblas=[], ret='int')
SIGNATURES['dpbcon'] = dict(
    fortran=[c('uplo'), i('n'), i('kd'), d('ab'), i('ldab'),
             d('anorm'), d('rcond'), d('work'), i('iwork'), i('info')],
    cblas=[], ret='int')

# PBEQU - positive definite banded equilibration
SIGNATURES['cpbequ'] = dict(
    fortran=[c('uplo'), i('n'), i('kd'), fc('ab'), i('ldab'),
             f('s'), f('scond'), f('amax'), i('info')],
    cblas=[], ret='int')
SIGNATURES['zpbequ'] = dict(
    fortran=[c('uplo'), i('n'), i('kd'), dc('ab'), i('ldab'),
             d('s'), d('scond'), d('amax'), i('info')],
    cblas=[], ret='int')
SIGNATURES['spbequ'] = dict(
    fortran=[c('uplo'), i('n'), i('kd'), f('ab'), i('ldab'),
             f('s'), f('scond'), f('amax'), i('info')],
    cblas=[], ret='int')
SIGNATURES['dpbequ'] = dict(
    fortran=[c('uplo'), i('n'), i('kd'), d('ab'), i('ldab'),
             d('s'), d('scond'), d('amax'), i('info')],
    cblas=[], ret='int')

# POCON - positive definite condition estimator
SIGNATURES['cpocon'] = dict(
    fortran=[c('uplo'), i('n'), fc('a'), i('lda'),
             f('anorm'), f('rcond'), fc('work'), f('rwork'), i('info')],
    cblas=[], ret='int')
SIGNATURES['zpocon'] = dict(
    fortran=[c('uplo'), i('n'), dc('a'), i('lda'),
             d('anorm'), d('rcond'), dc('work'), d('rwork'), i('info')],
    cblas=[], ret='int')

# POEQU - positive definite equilibration
SIGNATURES['cpoequ'] = dict(
    fortran=[i('n'), fc('a'), i('lda'), f('s'), f('scond'), f('amax'), i('info')],
    cblas=[], ret='int')
SIGNATURES['zpoequ'] = dict(
    fortran=[i('n'), dc('a'), i('lda'), d('s'), d('scond'), d('amax'), i('info')],
    cblas=[], ret='int')

# PPEQU - packed positive definite equilibration
SIGNATURES['cppequ'] = dict(
    fortran=[c('uplo'), i('n'), fc('ap'), f('s'), f('scond'), f('amax'), i('info')],
    cblas=[], ret='int')
SIGNATURES['zppequ'] = dict(
    fortran=[c('uplo'), i('n'), dc('ap'), d('s'), d('scond'), d('amax'), i('info')],
    cblas=[], ret='int')
SIGNATURES['sppequ'] = dict(
    fortran=[c('uplo'), i('n'), f('ap'), f('s'), f('scond'), f('amax'), i('info')],
    cblas=[], ret='int')
SIGNATURES['dppequ'] = dict(
    fortran=[c('uplo'), i('n'), d('ap'), d('s'), d('scond'), d('amax'), i('info')],
    cblas=[], ret='int')

# PTCON - positive definite tridiagonal condition estimator
SIGNATURES['cptcon'] = dict(
    # d is real, e is complex for complex ptcon
    fortran=[i('n'), f('d'), fc('e'), f('anorm'), f('rcond'), f('rwork'), i('info')],
    cblas=[], ret='int')
SIGNATURES['zptcon'] = dict(
    fortran=[i('n'), d('d'), dc('e'), d('anorm'), d('rcond'), d('rwork'), i('info')],
    cblas=[], ret='int')
SIGNATURES['sptcon'] = dict(
    fortran=[i('n'), f('d'), f('e'), f('anorm'), f('rcond'), f('work'), i('info')],
    cblas=[], ret='int')
SIGNATURES['dptcon'] = dict(
    fortran=[i('n'), d('d'), d('e'), d('anorm'), d('rcond'), d('work'), i('info')],
    cblas=[], ret='int')

# SYCON - symmetric indefinite condition estimator
SIGNATURES['csycon'] = dict(
    fortran=[c('uplo'), i('n'), fc('a'), i('lda'), i('ipiv'),
             f('anorm'), f('rcond'), fc('work'), i('info')],
    cblas=[], ret='int')
SIGNATURES['zsycon'] = dict(
    fortran=[c('uplo'), i('n'), dc('a'), i('lda'), i('ipiv'),
             d('anorm'), d('rcond'), dc('work'), i('info')],
    cblas=[], ret='int')
SIGNATURES['ssycon'] = dict(
    fortran=[c('uplo'), i('n'), f('a'), i('lda'), i('ipiv'),
             f('anorm'), f('rcond'), f('work'), i('iwork'), i('info')],
    cblas=[], ret='int')
SIGNATURES['dsycon'] = dict(
    fortran=[c('uplo'), i('n'), d('a'), i('lda'), i('ipiv'),
             d('anorm'), d('rcond'), d('work'), i('iwork'), i('info')],
    cblas=[], ret='int')

# SYTRF - symmetric indefinite factorization (blocked)
SIGNATURES['csytrf'] = dict(
    fortran=[c('uplo'), i('n'), fc('a'), i('lda'), i('ipiv'),
             fc('work'), i('lwork'), i('info')],
    cblas=[], ret='int')
SIGNATURES['zsytrf'] = dict(
    fortran=[c('uplo'), i('n'), dc('a'), i('lda'), i('ipiv'),
             dc('work'), i('lwork'), i('info')],
    cblas=[], ret='int')

# SYTRS - symmetric indefinite solve (Category 2B - cblas in comp)
SIGNATURES['csytrs'] = dict(
    fortran=[c('uplo'), i('n'), i('nrhs'), fc('a'), i('lda'),
             i('ipiv'), fc('b'), i('ldb'), i('info')],
    cblas=[], ret='int')
SIGNATURES['zsytrs'] = dict(
    fortran=[c('uplo'), i('n'), i('nrhs'), dc('a'), i('lda'),
             i('ipiv'), dc('b'), i('ldb'), i('info')],
    cblas=[], ret='int')

# TBCON - triangular banded condition estimator
SIGNATURES['ctbcon'] = dict(
    fortran=[c('norm'), c('uplo'), c('diag'), i('n'), i('kd'),
             fc('ab'), i('ldab'), f('rcond'), fc('work'), f('rwork'), i('info')],
    cblas=[], ret='int')
SIGNATURES['ztbcon'] = dict(
    fortran=[c('norm'), c('uplo'), c('diag'), i('n'), i('kd'),
             dc('ab'), i('ldab'), d('rcond'), dc('work'), d('rwork'), i('info')],
    cblas=[], ret='int')

# TPCON - triangular packed condition estimator
SIGNATURES['ctpcon'] = dict(
    fortran=[c('norm'), c('uplo'), c('diag'), i('n'),
             fc('ap'), f('rcond'), fc('work'), f('rwork'), i('info')],
    cblas=[], ret='int')
SIGNATURES['ztpcon'] = dict(
    fortran=[c('norm'), c('uplo'), c('diag'), i('n'),
             dc('ap'), d('rcond'), dc('work'), d('rwork'), i('info')],
    cblas=[], ret='int')

# UNGQR - generate Q from QR (Category 2B - cblas in comp)
SIGNATURES['cungqr'] = dict(
    fortran=[i('m'), i('n'), i('k'), fc('a'), i('lda'),
             fc('tau'), fc('work'), i('lwork'), i('info')],
    cblas=[], ret='int')
SIGNATURES['zungqr'] = dict(
    fortran=[i('m'), i('n'), i('k'), dc('a'), i('lda'),
             dc('tau'), dc('work'), i('lwork'), i('info')],
    cblas=[], ret='int')

# UNMQR - multiply by Q from QR
SIGNATURES['cunmqr'] = dict(
    fortran=[c('side'), c('trans'), i('m'), i('n'), i('k'),
             fc('a'), i('lda'), fc('tau'), fc('c'), i('ldc'),
             fc('work'), i('lwork'), i('info')],
    cblas=[], ret='int')

# ============================================================================
# dlarfb/slarfb - already have correct stubs
# ============================================================================
# Already handled above as slarfb/dlarfb but stub_file is not None


# ============================================================================
# CODE GENERATION
# ============================================================================

def get_fortran_type(tp):
    """Convert shorthand to actual C type string for Fortran convention (all ptrs)."""
    if isinstance(tp, tuple):
        return tp[0]
    return tp

def build_fortran_params(params):
    """Build Fortran-convention function parameters (all pointers)."""
    parts = []
    for tp, name in params:
        parts.append(f"{tp} {name}")
    return ", ".join(parts)

def build_fortran_void_list(params):
    """Build void suppression list for unused params."""
    return "\n".join(f"    (void){name};" for tp, name in params)

def get_cblas_type(tp_fn):
    """Get the C type from a cblas param helper."""
    if callable(tp_fn):
        return tp_fn('_').split(' _')[0].strip()
    return tp_fn[0] if isinstance(tp_fn, tuple) else str(tp_fn)

def build_cblas_params_str(params):
    """Build cblas function parameter string."""
    parts = []
    for tp_fn, name in params:
        if callable(tp_fn):
            t = tp_fn('x')[0]
        else:
            t = tp_fn
        parts.append(f"{t} {name}")
    return ", ".join(parts)

# Helper to evaluate a cblas param tuple
def eval_cblas_param(tp_fn_name):
    tp_fn, name = tp_fn_name
    if callable(tp_fn):
        result = tp_fn(name)
        return (result[0], name)
    return (tp_fn, name)

def build_cblas_param_list(cblas_params):
    """Build 'type name, type name, ...' from cblas params."""
    parts = []
    for entry in cblas_params:
        t, n = eval_cblas_param(entry)
        parts.append(f"{t} {n}")
    return ", ".join(parts)

def build_cblas_void_list(cblas_params):
    """Build void suppression list."""
    lines = []
    for entry in cblas_params:
        _, n = eval_cblas_param(entry)
        lines.append(f"    (void){n};")
    return "\n".join(lines)

def generate_stub_file(fname, sig):
    """Generate the fixed stub .c file content."""
    fparams = sig['fortran']
    
    # Build Fortran include based on types
    has_complex = any('_Complex' in tp for tp, _ in fparams)
    includes = '#include <stddef.h>\n'
    if has_complex:
        includes += '#include <complex.h>\n'
    includes += '#include <fbr_export.h>\n'
    
    # Build parameter string for Fortran function
    param_str = build_fortran_params(fparams)
    void_str = build_fortran_void_list(fparams)
    
    ret_type = sig.get('ret', 'int')
    # Fortran convention always void (info is the return mechanism)
    
    content = f"""/* {fname.upper()}: LAPACK Computational Routine */
{includes}
/* {fname}_: Fortran-convention LAPACK stub (not yet implemented) */
void {fname}_({param_str}) {{
{void_str}
    if (info) *info = -999; /* Not yet implemented */
}}

/* {fname}: C alias for Fortran-convention {fname}_ */
void {fname}({param_str}) {{
    {fname}_({", ".join(name for _, name in fparams)});
}}
"""
    return content

def generate_cblas_wrapper(fname, sig):
    """Generate the cblas_* wrapper function."""
    cblas_params = sig['cblas']
    ret_type = sig.get('ret', 'int')
    
    # Check conversions needed
    uplo_conv = sig.get('uplo_conv', False)
    
    # Build parameter list
    # Auto-prepend 'layout' for all standard LAPACK wrappers
    all_params = [('int', 'layout')] + [(eval_cblas_param(p)[0], eval_cblas_param(p)[1]) for p in cblas_params]
    
    param_str = ", ".join(f"{t} {n}" for t, n in all_params)
    
    # Build body
    body_lines = ["    (void)layout;"]
    
    # Conv lines
    if uplo_conv:
        body_lines.append("    (void)uplo;")
    
    # Add void for all params
    for t, n in all_params[1:]:
        if n not in ('uplo',) or not uplo_conv:
            body_lines.append(f"    (void){n};")
    
    if ret_type == 'int':
        body_lines.append("    return -999; /* Not yet implemented */")
        prefix = "int"
    else:
        prefix = "void"
    
    body = "\n".join(body_lines)
    
    return f"""FBR_EXPORT {prefix} cblas_{fname}({param_str}) {{
{body}
}}
"""

def generate_header_decl(fname, sig):
    """Generate the header declaration for cblas_* wrapper."""
    cblas_params = sig['cblas']
    ret_type = sig.get('ret', 'int')
    
    all_params = [('int', 'layout')] + [(eval_cblas_param(p)[0], eval_cblas_param(p)[1]) for p in cblas_params]
    param_str = ", ".join(f"{t} {n}" for t, n in all_params)
    
    prefix = "int" if ret_type == 'int' else "void"
    return f"FBR_EXPORT {prefix} cblas_{fname}({param_str});\n"

def generate_forward_decl_entry(fname, sig):
    """Generate forward declaration entry for lapack_forward_decls.h."""
    fparams = sig['fortran']
    param_str = build_fortran_params(fparams)
    return f"void {fname}_({param_str});\nvoid {fname}({param_str});\n"


# ============================================================================
# MAIN
# ============================================================================

def load_stubs():
    """Load the list of stubs, check which need fixing."""
    broken_stubs = []
    good_sig_stubs = []
    
    for fname in sorted(os.listdir(COMPUTED_DIR)):
        if not fname.endswith('.c'):
            continue
        fpath = os.path.join(COMPUTED_DIR, fname)
        content = open(fpath).read()
        fn = fname[:-2]  # remove .c
        if 'Stub implementation' in content or 'stub implementation' in content:
            if '(int *info)' in content:
                broken_stubs.append(fn)
            else:
                good_sig_stubs.append(fn)
    
    return broken_stubs, good_sig_stubs

def check_cblas_coverage():
    """Load list of funcnames that need cblas wrappers."""
    decomp_content = open(os.path.join(ROOT, "src", "lapack", "decomposition",
                                       "lapack_decomposition_cblas_wrappers.c")).read()
    comp_content = open(CBLAS_WRAPPERS).read()
    # Also check existing computational and drivers cblas wrappers
    comp_cblas_existing = open(os.path.join(COMPUTED_DIR, "lapack_computational_cblas_wrappers.c"), encoding='utf-8', errors='ignore').read()
    drivers_content = open(os.path.join(ROOT, "src", "lapack", "drivers", "lapack_drivers_cblas_wrappers.c"), encoding='utf-8', errors='ignore').read()
    all_existing_cblas = decomp_content + comp_content + comp_cblas_existing + drivers_content
    
    missing = []
    all_stubs = load_stubs()
    all_stub_names = all_stubs[0] + all_stubs[1]
    
    for fn in sorted(all_stub_names):
        pattern = f"cblas_{fn}"
        if pattern not in all_existing_cblas:
            missing.append(fn)

    # Also check the multi-name file (syequb)
    for fn in ['ssyequb', 'dsyequb', 'cheequb', 'zheequb']:
        if f"cblas_{fn}" not in all_existing_cblas:
            missing.append(fn)

    return missing

def main():
    broken_stubs, good_sig_stubs = load_stubs()
    missing_cblas = check_cblas_coverage()
    
    print(f"Broken stub files: {len(broken_stubs)}")
    print(f"Good-sig stubs needing cblas: {len(good_sig_stubs)}")
    print(f"Missing cblas wrappers: {len(missing_cblas)}")
    
    # 1. Fix broken stub files
    fixed_stubs = 0
    for fn in broken_stubs:
        if fn not in SIGNATURES:
            print(f"  WARNING: No signature for '{fn}' - skipping stub fix")
            continue
        sig = SIGNATURES[fn]
        stub_path = os.path.join(COMPUTED_DIR, f"{fn}.c")
        content = generate_stub_file(fn, sig)
        with open(stub_path, 'w') as f:
            f.write(content)
        fixed_stubs += 1
        print(f"  Fixed stub: {fn}.c")
    
    print(f"\nFixed {fixed_stubs}/{len(broken_stubs)} broken stubs")
    
    # 2. Generate cblas wrappers for missing ones
    cblas_additions = []
    header_additions = []
    
    for fn in missing_cblas:
        if fn not in SIGNATURES:
            print(f"  WARNING: No signature for '{fn}' - skipping cblas wrapper")
            continue
        sig = SIGNATURES[fn]
        cblas_additions.append(generate_cblas_wrapper(fn, sig))
        header_additions.append(generate_header_decl(fn, sig))
        print(f"  Added cblas wrapper: cblas_{fn}")
    
    # Append cblas wrappers to lapack_cblas_wrappers.c
    if cblas_additions:
        batch_header = f"\n/* ===== BATCH GENERATED: {len(cblas_additions)} null stubs (not-yet-implemented) ===== */\n\n"
        with open(CBLAS_WRAPPERS, 'a', newline='\n') as f:
            f.write(batch_header)
            for block in cblas_additions:
                f.write(block)
                f.write('\n')
        print(f"\nAppended {len(cblas_additions)} cblas wrappers to {CBLAS_WRAPPERS}")
    
    # 3. Add header declarations
    if header_additions:
        header_content = open(HEADER_FILE).read()
        insert_marker = '#ifdef __cplusplus'
        insert_pos = header_content.rfind(insert_marker)
        if insert_pos == -1:
            print("WARNING: Could not find #ifdef __cplusplus in header!")
        else:
            hdr_block = f"\n/* Generated null stub declarations */\n" + "".join(header_additions) + "\n"
            new_content = header_content[:insert_pos] + hdr_block + header_content[insert_pos:]
            with open(HEADER_FILE, 'w', newline='\n') as f:
                f.write(new_content)
            print(f"Updated header with {len(header_additions)} declarations")
    
    print("\nDone! Run ninja to build.")

if __name__ == '__main__':
    main()
