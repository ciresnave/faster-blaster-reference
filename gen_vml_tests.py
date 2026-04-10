#!/usr/bin/env python3
"""
gen_vml_tests.py  -  Replace force-fail stubs with real VML + math-util tests.

Covers:
  - 120 VML operations (fb_vs/vd/vc/vz × 30 functions)
  - 6 IEEE-754 utility functions (fb_isnan, fb_isinf, etc.)
  - Adds #include <fb_math.h> to the test file
  - Adds extern declarations for fb_is*/fb_copysign
"""

import re
import sys

TEST_FILE = r"c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\tests\test_judge_missing.c"

def make_stub(name):
    """Return the exact text that the current force-fail stub has for the given op name."""
    return (
        f'    TEST_CASE("{name} (unimplemented)");\n'
        f'    {{\n'
        f'        int info = -1;\n'
        f'        ASSERT_EQ_INT(0, info, "{name} is unimplemented");\n'
        f'    }}'
    )

# ─── helper: single-input real (float) ─────────────────────────────────────────
def real_s(fn, input_data, check_expr, check_msg, tol="1e-5f"):
    xs = "{" + ", ".join(f"{v}f" for v in input_data) + "}"
    n = len(input_data)
    return (
        f'    TEST_CASE("{fn}");\n'
        f'    {{\n'
        f'        float x[{n}] = {xs};\n'
        f'        float y[{n}] = {{0}};\n'
        f'        {fn}({n}, x, y);\n'
        f'        ASSERT_TRUE({check_expr}, "{check_msg}");\n'
        f'    }}'
    )

# ─── helper: single-input real (double) ─────────────────────────────────────────
def real_d(fn, input_data, check_expr, check_msg, tol="1e-9"):
    xs = "{" + ", ".join(str(v) for v in input_data) + "}"
    n = len(input_data)
    return (
        f'    TEST_CASE("{fn}");\n'
        f'    {{\n'
        f'        double x[{n}] = {xs};\n'
        f'        double y[{n}] = {{0}};\n'
        f'        {fn}({n}, x, y);\n'
        f'        ASSERT_TRUE({check_expr}, "{check_msg}");\n'
        f'    }}'
    )

# ─── helper: two-input real (float) ────────────────────────────────────────────
def real2_s(fn, a_data, b_data, check_expr, check_msg):
    xs = "{" + ", ".join(f"{v}f" for v in a_data) + "}"
    bs = "{" + ", ".join(f"{v}f" for v in b_data) + "}"
    n = len(a_data)
    return (
        f'    TEST_CASE("{fn}");\n'
        f'    {{\n'
        f'        float a[{n}] = {xs};\n'
        f'        float b[{n}] = {bs};\n'
        f'        float y[{n}] = {{0}};\n'
        f'        {fn}({n}, a, b, y);\n'
        f'        ASSERT_TRUE({check_expr}, "{check_msg}");\n'
        f'    }}'
    )

# ─── helper: two-input real (double) ───────────────────────────────────────────
def real2_d(fn, a_data, b_data, check_expr, check_msg):
    xs = "{" + ", ".join(str(v) for v in a_data) + "}"
    bs = "{" + ", ".join(str(v) for v in b_data) + "}"
    n = len(a_data)
    return (
        f'    TEST_CASE("{fn}");\n'
        f'    {{\n'
        f'        double a[{n}] = {xs};\n'
        f'        double b[{n}] = {bs};\n'
        f'        double y[{n}] = {{0}};\n'
        f'        {fn}({n}, a, b, y);\n'
        f'        ASSERT_TRUE({check_expr}, "{check_msg}");\n'
        f'    }}'
    )

# ─── helper: single-input complex float ────────────────────────────────────────
def complex_c(fn, re_inputs, im_inputs, check_expr, check_msg):
    xs_parts = ", ".join(f"MAKE_CFLOAT({r}f,{i}f)" for r,i in zip(re_inputs, im_inputs))
    n = len(re_inputs)
    return (
        f'    TEST_CASE("{fn}");\n'
        f'    {{\n'
        f'        float _Complex x[{n}] = {{{xs_parts}}};\n'
        f'        float _Complex y[{n}] = {{0}};\n'
        f'        {fn}({n}, x, y);\n'
        f'        ASSERT_TRUE({check_expr}, "{check_msg}");\n'
        f'    }}'
    )

# ─── helper: single-input complex double ───────────────────────────────────────
def complex_z(fn, re_inputs, im_inputs, check_expr, check_msg):
    xs_parts = ", ".join(f"MAKE_CDOUBLE({r},{i})" for r,i in zip(re_inputs, im_inputs))
    n = len(re_inputs)
    return (
        f'    TEST_CASE("{fn}");\n'
        f'    {{\n'
        f'        double _Complex x[{n}] = {{{xs_parts}}};\n'
        f'        double _Complex y[{n}] = {{0}};\n'
        f'        {fn}({n}, x, y);\n'
        f'        ASSERT_TRUE({check_expr}, "{check_msg}");\n'
        f'    }}'
    )

# ─── helper: two-input complex float ───────────────────────────────────────────
def complex2_c(fn, are, aim, bre, bim, check_expr, check_msg):
    xs_parts = ", ".join(f"MAKE_CFLOAT({r}f,{i}f)" for r,i in zip(are, aim))
    bs_parts = ", ".join(f"MAKE_CFLOAT({r}f,{i}f)" for r,i in zip(bre, bim))
    n = len(are)
    return (
        f'    TEST_CASE("{fn}");\n'
        f'    {{\n'
        f'        float _Complex a[{n}] = {{{xs_parts}}};\n'
        f'        float _Complex b[{n}] = {{{bs_parts}}};\n'
        f'        float _Complex y[{n}] = {{0}};\n'
        f'        {fn}({n}, a, b, y);\n'
        f'        ASSERT_TRUE({check_expr}, "{check_msg}");\n'
        f'    }}'
    )

# ─── helper: two-input complex double ──────────────────────────────────────────
def complex2_z(fn, are, aim, bre, bim, check_expr, check_msg):
    xs_parts = ", ".join(f"MAKE_CDOUBLE({r},{i})" for r,i in zip(are, aim))
    bs_parts = ", ".join(f"MAKE_CDOUBLE({r},{i})" for r,i in zip(bre, bim))
    n = len(are)
    return (
        f'    TEST_CASE("{fn}");\n'
        f'    {{\n'
        f'        double _Complex a[{n}] = {{{xs_parts}}};\n'
        f'        double _Complex b[{n}] = {{{bs_parts}}};\n'
        f'        double _Complex y[{n}] = {{0}};\n'
        f'        {fn}({n}, a, b, y);\n'
        f'        ASSERT_TRUE({check_expr}, "{check_msg}");\n'
        f'    }}'
    )

PI = "3.14159265358979323846"
PI_F = "3.14159265f"
E = "2.71828182845904523536"
E_F = "2.71828182f"

# Build the replacements list
replacements = []

# ─────────── TRIG: sin ────────────────────────────────────────────────────────
replacements.append((
    make_stub("fb_vssin"),
    real_s("fb_vssin",
           ["0.0", "1.5707963"],
           f"fabsf(y[0]) < 1e-5f && fabsf(y[1]-1.0f) < 1e-5f",
           "fb_vssin: sin(0)=0 sin(pi/2)=1")
))
replacements.append((
    make_stub("fb_vdsin"),
    real_d("fb_vdsin",
           ["0.0", "1.5707963267948966"],
           f"fabs(y[0]) < 1e-12 && fabs(y[1]-1.0) < 1e-12",
           "fb_vdsin: sin(0)=0 sin(pi/2)=1")
))
replacements.append((
    make_stub("fb_vcsin"),
    complex_c("fb_vcsin",
              ["0.0"], ["0.0"],
              "cabsf(y[0]) < 1e-5f",
              "fb_vcsin: sin(0+0i)=0")
))
replacements.append((
    make_stub("fb_vzsin"),
    complex_z("fb_vzsin",
              ["0.0"], ["0.0"],
              "cabs(y[0]) < 1e-12",
              "fb_vzsin: sin(0+0i)=0")
))

# ─────────── TRIG: cos ────────────────────────────────────────────────────────
replacements.append((
    make_stub("fb_vscos"),
    real_s("fb_vscos",
           ["0.0"],
           "fabsf(y[0]-1.0f) < 1e-5f",
           "fb_vscos: cos(0)=1")
))
replacements.append((
    make_stub("fb_vdcos"),
    real_d("fb_vdcos",
           ["0.0"],
           "fabs(y[0]-1.0) < 1e-12",
           "fb_vdcos: cos(0)=1")
))
replacements.append((
    make_stub("fb_vccos"),
    complex_c("fb_vccos",
              ["0.0"], ["0.0"],
              "cabsf(y[0]-1.0f) < 1e-5f",
              "fb_vccos: cos(0+0i)=1")
))
replacements.append((
    make_stub("fb_vzcos"),
    complex_z("fb_vzcos",
              ["0.0"], ["0.0"],
              "cabs(y[0]-1.0) < 1e-12",
              "fb_vzcos: cos(0+0i)=1")
))

# ─────────── TRIG: tan ────────────────────────────────────────────────────────
replacements.append((
    make_stub("fb_vstan"),
    real_s("fb_vstan",
           ["0.0", "0.7853981634"],
           "fabsf(y[0]) < 1e-5f && fabsf(y[1]-1.0f) < 1e-4f",
           "fb_vstan: tan(0)=0 tan(pi/4)=1")
))
replacements.append((
    make_stub("fb_vdtan"),
    real_d("fb_vdtan",
           ["0.0", "0.7853981633974483"],
           "fabs(y[0]) < 1e-12 && fabs(y[1]-1.0) < 1e-12",
           "fb_vdtan: tan(0)=0 tan(pi/4)=1")
))
replacements.append((
    make_stub("fb_vctan"),
    complex_c("fb_vctan",
              ["0.0"], ["0.0"],
              "cabsf(y[0]) < 1e-5f",
              "fb_vctan: tan(0+0i)=0")
))
replacements.append((
    make_stub("fb_vztan"),
    complex_z("fb_vztan",
              ["0.0"], ["0.0"],
              "cabs(y[0]) < 1e-12",
              "fb_vztan: tan(0+0i)=0")
))

# ─────────── TRIG: asin ────────────────────────────────────────────────────────
replacements.append((
    make_stub("fb_vsasin"),
    real_s("fb_vsasin",
           ["0.0", "1.0"],
           "fabsf(y[0]) < 1e-5f && fabsf(y[1]-1.5707963f) < 1e-5f",
           "fb_vsasin: asin(0)=0 asin(1)=pi/2")
))
replacements.append((
    make_stub("fb_vdasin"),
    real_d("fb_vdasin",
           ["0.0", "1.0"],
           "fabs(y[0]) < 1e-12 && fabs(y[1]-1.5707963267948966) < 1e-12",
           "fb_vdasin: asin(0)=0 asin(1)=pi/2")
))
replacements.append((
    make_stub("fb_vcasin"),
    complex_c("fb_vcasin",
              ["0.0"], ["0.0"],
              "cabsf(y[0]) < 1e-5f",
              "fb_vcasin: asin(0+0i)=0")
))
replacements.append((
    make_stub("fb_vzasin"),
    complex_z("fb_vzasin",
              ["0.0"], ["0.0"],
              "cabs(y[0]) < 1e-12",
              "fb_vzasin: asin(0+0i)=0")
))

# ─────────── TRIG: acos ────────────────────────────────────────────────────────
replacements.append((
    make_stub("fb_vsacos"),
    real_s("fb_vsacos",
           ["1.0"],
           "fabsf(y[0]) < 1e-5f",
           "fb_vsacos: acos(1)=0")
))
replacements.append((
    make_stub("fb_vdacos"),
    real_d("fb_vdacos",
           ["1.0"],
           "fabs(y[0]) < 1e-12",
           "fb_vdacos: acos(1)=0")
))
replacements.append((
    make_stub("fb_vcacos"),
    complex_c("fb_vcacos",
              ["1.0"], ["0.0"],
              "cabsf(y[0]) < 1e-5f",
              "fb_vcacos: acos(1+0i)=0")
))
replacements.append((
    make_stub("fb_vzacos"),
    complex_z("fb_vzacos",
              ["1.0"], ["0.0"],
              "cabs(y[0]) < 1e-12",
              "fb_vzacos: acos(1+0i)=0")
))

# ─────────── TRIG: atan ────────────────────────────────────────────────────────
replacements.append((
    make_stub("fb_vsatan"),
    real_s("fb_vsatan",
           ["0.0", "1.0"],
           "fabsf(y[0]) < 1e-5f && fabsf(y[1]-0.7853982f) < 1e-5f",
           "fb_vsatan: atan(0)=0 atan(1)=pi/4")
))
replacements.append((
    make_stub("fb_vdatan"),
    real_d("fb_vdatan",
           ["0.0", "1.0"],
           "fabs(y[0]) < 1e-12 && fabs(y[1]-0.7853981633974483) < 1e-12",
           "fb_vdatan: atan(0)=0 atan(1)=pi/4")
))
replacements.append((
    make_stub("fb_vcatan"),
    complex_c("fb_vcatan",
              ["0.0"], ["0.0"],
              "cabsf(y[0]) < 1e-5f",
              "fb_vcatan: atan(0+0i)=0")
))
replacements.append((
    make_stub("fb_vzatan"),
    complex_z("fb_vzatan",
              ["0.0"], ["0.0"],
              "cabs(y[0]) < 1e-12",
              "fb_vzatan: atan(0+0i)=0")
))

# ─────────── HYPERBOLIC: sinh ─────────────────────────────────────────────────
replacements.append((
    make_stub("fb_vssinh"),
    real_s("fb_vssinh",
           ["0.0"],
           "fabsf(y[0]) < 1e-5f",
           "fb_vssinh: sinh(0)=0")
))
replacements.append((
    make_stub("fb_vdsinh"),
    real_d("fb_vdsinh",
           ["0.0"],
           "fabs(y[0]) < 1e-12",
           "fb_vdsinh: sinh(0)=0")
))
replacements.append((
    make_stub("fb_vcsinh"),
    complex_c("fb_vcsinh",
              ["0.0"], ["0.0"],
              "cabsf(y[0]) < 1e-5f",
              "fb_vcsinh: sinh(0+0i)=0")
))
replacements.append((
    make_stub("fb_vzsinh"),
    complex_z("fb_vzsinh",
              ["0.0"], ["0.0"],
              "cabs(y[0]) < 1e-12",
              "fb_vzsinh: sinh(0+0i)=0")
))

# ─────────── HYPERBOLIC: cosh ─────────────────────────────────────────────────
replacements.append((
    make_stub("fb_vscosh"),
    real_s("fb_vscosh",
           ["0.0"],
           "fabsf(y[0]-1.0f) < 1e-5f",
           "fb_vscosh: cosh(0)=1")
))
replacements.append((
    make_stub("fb_vdcosh"),
    real_d("fb_vdcosh",
           ["0.0"],
           "fabs(y[0]-1.0) < 1e-12",
           "fb_vdcosh: cosh(0)=1")
))
replacements.append((
    make_stub("fb_vccosh"),
    complex_c("fb_vccosh",
              ["0.0"], ["0.0"],
              "cabsf(y[0]-1.0f) < 1e-5f",
              "fb_vccosh: cosh(0+0i)=1")
))
replacements.append((
    make_stub("fb_vzcosh"),
    complex_z("fb_vzcosh",
              ["0.0"], ["0.0"],
              "cabs(y[0]-1.0) < 1e-12",
              "fb_vzcosh: cosh(0+0i)=1")
))

# ─────────── HYPERBOLIC: tanh ─────────────────────────────────────────────────
replacements.append((
    make_stub("fb_vstanh"),
    real_s("fb_vstanh",
           ["0.0"],
           "fabsf(y[0]) < 1e-5f",
           "fb_vstanh: tanh(0)=0")
))
replacements.append((
    make_stub("fb_vdtanh"),
    real_d("fb_vdtanh",
           ["0.0"],
           "fabs(y[0]) < 1e-12",
           "fb_vdtanh: tanh(0)=0")
))
replacements.append((
    make_stub("fb_vctanh"),
    complex_c("fb_vctanh",
              ["0.0"], ["0.0"],
              "cabsf(y[0]) < 1e-5f",
              "fb_vctanh: tanh(0+0i)=0")
))
replacements.append((
    make_stub("fb_vztanh"),
    complex_z("fb_vztanh",
              ["0.0"], ["0.0"],
              "cabs(y[0]) < 1e-12",
              "fb_vztanh: tanh(0+0i)=0")
))

# ─────────── HYPERBOLIC: asinh ────────────────────────────────────────────────
replacements.append((
    make_stub("fb_vsasinh"),
    real_s("fb_vsasinh",
           ["0.0"],
           "fabsf(y[0]) < 1e-5f",
           "fb_vsasinh: asinh(0)=0")
))
replacements.append((
    make_stub("fb_vdasinh"),
    real_d("fb_vdasinh",
           ["0.0"],
           "fabs(y[0]) < 1e-12",
           "fb_vdasinh: asinh(0)=0")
))
replacements.append((
    make_stub("fb_vcasinh"),
    complex_c("fb_vcasinh",
              ["0.0"], ["0.0"],
              "cabsf(y[0]) < 1e-5f",
              "fb_vcasinh: asinh(0+0i)=0")
))
replacements.append((
    make_stub("fb_vzasinh"),
    complex_z("fb_vzasinh",
              ["0.0"], ["0.0"],
              "cabs(y[0]) < 1e-12",
              "fb_vzasinh: asinh(0+0i)=0")
))

# ─────────── HYPERBOLIC: acosh ────────────────────────────────────────────────
replacements.append((
    make_stub("fb_vsacosh"),
    real_s("fb_vsacosh",
           ["1.0"],
           "fabsf(y[0]) < 1e-5f",
           "fb_vsacosh: acosh(1)=0")
))
replacements.append((
    make_stub("fb_vdacosh"),
    real_d("fb_vdacosh",
           ["1.0"],
           "fabs(y[0]) < 1e-12",
           "fb_vdacosh: acosh(1)=0")
))
replacements.append((
    make_stub("fb_vcacosh"),
    complex_c("fb_vcacosh",
              ["1.0"], ["0.0"],
              "cabsf(y[0]) < 1e-5f",
              "fb_vcacosh: acosh(1+0i)=0")
))
replacements.append((
    make_stub("fb_vzacosh"),
    complex_z("fb_vzacosh",
              ["1.0"], ["0.0"],
              "cabs(y[0]) < 1e-12",
              "fb_vzacosh: acosh(1+0i)=0")
))

# ─────────── HYPERBOLIC: atanh ────────────────────────────────────────────────
replacements.append((
    make_stub("fb_vsatanh"),
    real_s("fb_vsatanh",
           ["0.0"],
           "fabsf(y[0]) < 1e-5f",
           "fb_vsatanh: atanh(0)=0")
))
replacements.append((
    make_stub("fb_vdatanh"),
    real_d("fb_vdatanh",
           ["0.0"],
           "fabs(y[0]) < 1e-12",
           "fb_vdatanh: atanh(0)=0")
))
replacements.append((
    make_stub("fb_vcatanh"),
    complex_c("fb_vcatanh",
              ["0.0"], ["0.0"],
              "cabsf(y[0]) < 1e-5f",
              "fb_vcatanh: atanh(0+0i)=0")
))
replacements.append((
    make_stub("fb_vzatanh"),
    complex_z("fb_vzatanh",
              ["0.0"], ["0.0"],
              "cabs(y[0]) < 1e-12",
              "fb_vzatanh: atanh(0+0i)=0")
))

# ─────────── EXP / LOG ────────────────────────────────────────────────────────
replacements.append((
    make_stub("fb_vsexp"),
    real_s("fb_vsexp",
           ["0.0", "1.0"],
           "fabsf(y[0]-1.0f) < 1e-5f && fabsf(y[1]-2.71828182f) < 1e-4f",
           "fb_vsexp: exp(0)=1 exp(1)=e")
))
replacements.append((
    make_stub("fb_vdexp"),
    real_d("fb_vdexp",
           ["0.0", "1.0"],
           "fabs(y[0]-1.0) < 1e-12 && fabs(y[1]-2.718281828459045) < 1e-10",
           "fb_vdexp: exp(0)=1 exp(1)=e")
))
replacements.append((
    make_stub("fb_vcexp"),
    complex_c("fb_vcexp",
              ["0.0"], ["0.0"],
              "cabsf(y[0]-1.0f) < 1e-5f",
              "fb_vcexp: exp(0+0i)=1")
))
replacements.append((
    make_stub("fb_vzexp"),
    complex_z("fb_vzexp",
              ["0.0"], ["0.0"],
              "cabs(y[0]-1.0) < 1e-12",
              "fb_vzexp: exp(0+0i)=1")
))

replacements.append((
    make_stub("fb_vslog"),
    real_s("fb_vslog",
           ["1.0"],
           "fabsf(y[0]) < 1e-5f",
           "fb_vslog: log(1)=0")
))
replacements.append((
    make_stub("fb_vdlog"),
    real_d("fb_vdlog",
           ["1.0"],
           "fabs(y[0]) < 1e-12",
           "fb_vdlog: log(1)=0")
))
replacements.append((
    make_stub("fb_vclog"),
    complex_c("fb_vclog",
              ["1.0"], ["0.0"],
              "cabsf(y[0]) < 1e-5f",
              "fb_vclog: log(1+0i)=0")
))
replacements.append((
    make_stub("fb_vzlog"),
    complex_z("fb_vzlog",
              ["1.0"], ["0.0"],
              "cabs(y[0]) < 1e-12",
              "fb_vzlog: log(1+0i)=0")
))

replacements.append((
    make_stub("fb_vslog10"),
    real_s("fb_vslog10",
           ["1.0", "10.0"],
           "fabsf(y[0]) < 1e-5f && fabsf(y[1]-1.0f) < 1e-5f",
           "fb_vslog10: log10(1)=0 log10(10)=1")
))
replacements.append((
    make_stub("fb_vdlog10"),
    real_d("fb_vdlog10",
           ["1.0", "10.0"],
           "fabs(y[0]) < 1e-12 && fabs(y[1]-1.0) < 1e-12",
           "fb_vdlog10: log10(1)=0 log10(10)=1")
))
replacements.append((
    make_stub("fb_vclog10"),
    complex_c("fb_vclog10",
              ["1.0"], ["0.0"],
              "cabsf(y[0]) < 1e-5f",
              "fb_vclog10: log10(1+0i)=0")
))
replacements.append((
    make_stub("fb_vzlog10"),
    complex_z("fb_vzlog10",
              ["1.0"], ["0.0"],
              "cabs(y[0]) < 1e-12",
              "fb_vzlog10: log10(1+0i)=0")
))

replacements.append((
    make_stub("fb_vsexp2"),
    real_s("fb_vsexp2",
           ["0.0", "3.0"],
           "fabsf(y[0]-1.0f) < 1e-5f && fabsf(y[1]-8.0f) < 1e-5f",
           "fb_vsexp2: exp2(0)=1 exp2(3)=8")
))
replacements.append((
    make_stub("fb_vdexp2"),
    real_d("fb_vdexp2",
           ["0.0", "3.0"],
           "fabs(y[0]-1.0) < 1e-12 && fabs(y[1]-8.0) < 1e-12",
           "fb_vdexp2: exp2(0)=1 exp2(3)=8")
))
replacements.append((
    make_stub("fb_vcexp2"),
    complex_c("fb_vcexp2",
              ["0.0"], ["0.0"],
              "cabsf(y[0]-1.0f) < 1e-5f",
              "fb_vcexp2: exp2(0+0i)=1")
))
replacements.append((
    make_stub("fb_vzexp2"),
    complex_z("fb_vzexp2",
              ["0.0"], ["0.0"],
              "cabs(y[0]-1.0) < 1e-12",
              "fb_vzexp2: exp2(0+0i)=1")
))

replacements.append((
    make_stub("fb_vslog2"),
    real_s("fb_vslog2",
           ["1.0", "8.0"],
           "fabsf(y[0]) < 1e-5f && fabsf(y[1]-3.0f) < 1e-5f",
           "fb_vslog2: log2(1)=0 log2(8)=3")
))
replacements.append((
    make_stub("fb_vdlog2"),
    real_d("fb_vdlog2",
           ["1.0", "8.0"],
           "fabs(y[0]) < 1e-12 && fabs(y[1]-3.0) < 1e-12",
           "fb_vdlog2: log2(1)=0 log2(8)=3")
))
replacements.append((
    make_stub("fb_vclog2"),
    complex_c("fb_vclog2",
              ["1.0"], ["0.0"],
              "cabsf(y[0]) < 1e-5f",
              "fb_vclog2: log2(1+0i)=0")
))
replacements.append((
    make_stub("fb_vzlog2"),
    complex_z("fb_vzlog2",
              ["1.0"], ["0.0"],
              "cabs(y[0]) < 1e-12",
              "fb_vzlog2: log2(1+0i)=0")
))

# ─────────── POWER AND ROOT ───────────────────────────────────────────────────
# pow (two-arg)
replacements.append((
    make_stub("fb_vspow"),
    real2_s("fb_vspow",
            ["2.0", "3.0"], ["3.0", "2.0"],
            "fabsf(y[0]-8.0f) < 1e-4f && fabsf(y[1]-9.0f) < 1e-4f",
            "fb_vspow: 2^3=8 3^2=9")
))
replacements.append((
    make_stub("fb_vdpow"),
    real2_d("fb_vdpow",
            ["2.0", "3.0"], ["3.0", "2.0"],
            "fabs(y[0]-8.0) < 1e-10 && fabs(y[1]-9.0) < 1e-10",
            "fb_vdpow: 2^3=8 3^2=9")
))
replacements.append((
    make_stub("fb_vcpow"),
    complex2_c("fb_vcpow",
               ["2.0"], ["0.0"], ["3.0"], ["0.0"],
               "cabsf(y[0]-8.0f) < 1e-4f",
               "fb_vcpow: (2+0i)^(3+0i)=8")
))
replacements.append((
    make_stub("fb_vzpow"),
    complex2_z("fb_vzpow",
               ["2.0"], ["0.0"], ["3.0"], ["0.0"],
               "cabs(y[0]-8.0) < 1e-9",
               "fb_vzpow: (2+0i)^(3+0i)=8")
))

# sqrt
replacements.append((
    make_stub("fb_vssqrt"),
    real_s("fb_vssqrt",
           ["4.0", "9.0"],
           "fabsf(y[0]-2.0f) < 1e-5f && fabsf(y[1]-3.0f) < 1e-5f",
           "fb_vssqrt: sqrt(4)=2 sqrt(9)=3")
))
replacements.append((
    make_stub("fb_vdsqrt"),
    real_d("fb_vdsqrt",
           ["4.0", "9.0"],
           "fabs(y[0]-2.0) < 1e-12 && fabs(y[1]-3.0) < 1e-12",
           "fb_vdsqrt: sqrt(4)=2 sqrt(9)=3")
))
replacements.append((
    make_stub("fb_vcsqrt"),
    complex_c("fb_vcsqrt",
              ["4.0"], ["0.0"],
              "cabsf(y[0]-2.0f) < 1e-5f",
              "fb_vcsqrt: sqrt(4+0i)=2")
))
replacements.append((
    make_stub("fb_vzsqrt"),
    complex_z("fb_vzsqrt",
              ["4.0"], ["0.0"],
              "cabs(y[0]-2.0) < 1e-12",
              "fb_vzsqrt: sqrt(4+0i)=2")
))

# invsqrt = 1/sqrt
replacements.append((
    make_stub("fb_vsinvsqrt"),
    real_s("fb_vsinvsqrt",
           ["4.0"],
           "fabsf(y[0]-0.5f) < 1e-4f",
           "fb_vsinvsqrt: 1/sqrt(4)=0.5")
))
replacements.append((
    make_stub("fb_vdinvsqrt"),
    real_d("fb_vdinvsqrt",
           ["4.0"],
           "fabs(y[0]-0.5) < 1e-11",
           "fb_vdinvsqrt: 1/sqrt(4)=0.5")
))
replacements.append((
    make_stub("fb_vcinvsqrt"),
    complex_c("fb_vcinvsqrt",
              ["4.0"], ["0.0"],
              "cabsf(y[0]-0.5f) < 1e-4f",
              "fb_vcinvsqrt: 1/sqrt(4+0i)=0.5")
))
replacements.append((
    make_stub("fb_vzinvsqrt"),
    complex_z("fb_vzinvsqrt",
              ["4.0"], ["0.0"],
              "cabs(y[0]-0.5) < 1e-11",
              "fb_vzinvsqrt: 1/sqrt(4+0i)=0.5")
))

# cbrt
replacements.append((
    make_stub("fb_vscbrt"),
    real_s("fb_vscbrt",
           ["8.0"],
           "fabsf(y[0]-2.0f) < 1e-4f",
           "fb_vscbrt: cbrt(8)=2")
))
replacements.append((
    make_stub("fb_vdcbrt"),
    real_d("fb_vdcbrt",
           ["8.0"],
           "fabs(y[0]-2.0) < 1e-11",
           "fb_vdcbrt: cbrt(8)=2")
))
replacements.append((
    make_stub("fb_vccbrt"),
    complex_c("fb_vccbrt",
              ["8.0"], ["0.0"],
              "cabsf(y[0]-2.0f) < 1e-4f",
              "fb_vccbrt: cbrt(8+0i)=2")
))
replacements.append((
    make_stub("fb_vzcbrt"),
    complex_z("fb_vzcbrt",
              ["8.0"], ["0.0"],
              "cabs(y[0]-2.0) < 1e-11",
              "fb_vzcbrt: cbrt(8+0i)=2")
))

# invcbrt = 1/cbrt
replacements.append((
    make_stub("fb_vsinvcbrt"),
    real_s("fb_vsinvcbrt",
           ["8.0"],
           "fabsf(y[0]-0.5f) < 1e-4f",
           "fb_vsinvcbrt: 1/cbrt(8)=0.5")
))
replacements.append((
    make_stub("fb_vdinvcbrt"),
    real_d("fb_vdinvcbrt",
           ["8.0"],
           "fabs(y[0]-0.5) < 1e-11",
           "fb_vdinvcbrt: 1/cbrt(8)=0.5")
))
replacements.append((
    make_stub("fb_vcinvcbrt"),
    complex_c("fb_vcinvcbrt",
              ["8.0"], ["0.0"],
              "cabsf(y[0]-0.5f) < 1e-4f",
              "fb_vcinvcbrt: 1/cbrt(8+0i)=0.5")
))
replacements.append((
    make_stub("fb_vzinvcbrt"),
    complex_z("fb_vzinvcbrt",
              ["8.0"], ["0.0"],
              "cabs(y[0]-0.5) < 1e-11",
              "fb_vzinvcbrt: 1/cbrt(8+0i)=0.5")
))

# pow2o3 = x^(2/3)
replacements.append((
    make_stub("fb_vspow2o3"),
    real_s("fb_vspow2o3",
           ["8.0"],
           "fabsf(y[0]-4.0f) < 1e-4f",
           "fb_vspow2o3: 8^(2/3)=4")
))
replacements.append((
    make_stub("fb_vdpow2o3"),
    real_d("fb_vdpow2o3",
           ["8.0"],
           "fabs(y[0]-4.0) < 1e-10",
           "fb_vdpow2o3: 8^(2/3)=4")
))
replacements.append((
    make_stub("fb_vcpow2o3"),
    complex_c("fb_vcpow2o3",
              ["8.0"], ["0.0"],
              "cabsf(y[0]-4.0f) < 1e-4f",
              "fb_vcpow2o3: (8+0i)^(2/3)~4")
))
replacements.append((
    make_stub("fb_vzpow2o3"),
    complex_z("fb_vzpow2o3",
              ["8.0"], ["0.0"],
              "cabs(y[0]-4.0) < 1e-9",
              "fb_vzpow2o3: (8+0i)^(2/3)~4")
))

# pow3o2 = x^(3/2)
replacements.append((
    make_stub("fb_vspow3o2"),
    real_s("fb_vspow3o2",
           ["4.0"],
           "fabsf(y[0]-8.0f) < 1e-4f",
           "fb_vspow3o2: 4^(3/2)=8")
))
replacements.append((
    make_stub("fb_vdpow3o2"),
    real_d("fb_vdpow3o2",
           ["4.0"],
           "fabs(y[0]-8.0) < 1e-10",
           "fb_vdpow3o2: 4^(3/2)=8")
))
replacements.append((
    make_stub("fb_vcpow3o2"),
    complex_c("fb_vcpow3o2",
              ["4.0"], ["0.0"],
              "cabsf(y[0]-8.0f) < 1e-4f",
              "fb_vcpow3o2: (4+0i)^(3/2)=8")
))
replacements.append((
    make_stub("fb_vzpow3o2"),
    complex_z("fb_vzpow3o2",
              ["4.0"], ["0.0"],
              "cabs(y[0]-8.0) < 1e-9",
              "fb_vzpow3o2: (4+0i)^(3/2)=8")
))

# ─────────── SPECIAL: erf / erfc / erfinv ─────────────────────────────────────
replacements.append((
    make_stub("fb_vserf"),
    real_s("fb_vserf",
           ["0.0", "1.0"],
           "fabsf(y[0]) < 1e-5f && y[1] > 0.0f",
           "fb_vserf: erf(0)=0 erf(1)>0")
))
replacements.append((
    make_stub("fb_vderf"),
    real_d("fb_vderf",
           ["0.0", "1.0"],
           "fabs(y[0]) < 1e-12 && y[1] > 0.0",
           "fb_vderf: erf(0)=0 erf(1)>0")
))
replacements.append((
    make_stub("fb_vcerf"),
    complex_c("fb_vcerf",
              ["0.0"], ["0.0"],
              "cabsf(y[0]) < 1e-5f",
              "fb_vcerf: erf(0+0i)=0")
))
replacements.append((
    make_stub("fb_vzerf"),
    complex_z("fb_vzerf",
              ["0.0"], ["0.0"],
              "cabs(y[0]) < 1e-12",
              "fb_vzerf: erf(0+0i)=0")
))

replacements.append((
    make_stub("fb_vserfc"),
    real_s("fb_vserfc",
           ["0.0"],
           "fabsf(y[0]-1.0f) < 1e-5f",
           "fb_vserfc: erfc(0)=1")
))
replacements.append((
    make_stub("fb_vderfc"),
    real_d("fb_vderfc",
           ["0.0"],
           "fabs(y[0]-1.0) < 1e-12",
           "fb_vderfc: erfc(0)=1")
))
replacements.append((
    make_stub("fb_vcerfc"),
    complex_c("fb_vcerfc",
              ["0.0"], ["0.0"],
              "cabsf(y[0]-1.0f) < 1e-5f",
              "fb_vcerfc: erfc(0+0i)=1")
))
replacements.append((
    make_stub("fb_vzerfc"),
    complex_z("fb_vzerfc",
              ["0.0"], ["0.0"],
              "cabs(y[0]-1.0) < 1e-12",
              "fb_vzerfc: erfc(0+0i)=1")
))

replacements.append((
    make_stub("fb_vserfinv"),
    real_s("fb_vserfinv",
           ["0.0"],
           "fabsf(y[0]) < 1e-5f",
           "fb_vserfinv: erfinv(0)=0")
))
replacements.append((
    make_stub("fb_vderfinv"),
    real_d("fb_vderfinv",
           ["0.0"],
           "fabs(y[0]) < 1e-12",
           "fb_vderfinv: erfinv(0)=0")
))
replacements.append((
    make_stub("fb_vcerfinv"),
    complex_c("fb_vcerfinv",
              ["0.0"], ["0.0"],
              "cabsf(y[0]) < 1e-5f",
              "fb_vcerfinv: erfinv(0+0i)=0")
))
replacements.append((
    make_stub("fb_vzerfinv"),
    complex_z("fb_vzerfinv",
              ["0.0"], ["0.0"],
              "cabs(y[0]) < 1e-12",
              "fb_vzerfinv: erfinv(0+0i)=0")
))

# ─────────── SPECIAL: gamma / lgamma ─────────────────────────────────────────
replacements.append((
    make_stub("fb_vsgamma"),
    real_s("fb_vsgamma",
           ["1.0", "2.0"],
           "fabsf(y[0]-1.0f) < 1e-4f && fabsf(y[1]-1.0f) < 1e-4f",
           "fb_vsgamma: gamma(1)=1 gamma(2)=1")
))
replacements.append((
    make_stub("fb_vdgamma"),
    real_d("fb_vdgamma",
           ["1.0", "2.0"],
           "fabs(y[0]-1.0) < 1e-10 && fabs(y[1]-1.0) < 1e-10",
           "fb_vdgamma: gamma(1)=1 gamma(2)=1")
))
replacements.append((
    make_stub("fb_vcgamma"),
    complex_c("fb_vcgamma",
              ["1.0"], ["0.0"],
              "cabsf(y[0]-1.0f) < 1e-4f",
              "fb_vcgamma: gamma(1+0i)=1")
))
replacements.append((
    make_stub("fb_vzgamma"),
    complex_z("fb_vzgamma",
              ["1.0"], ["0.0"],
              "cabs(y[0]-1.0) < 1e-9",
              "fb_vzgamma: gamma(1+0i)=1")
))

replacements.append((
    make_stub("fb_vslgamma"),
    real_s("fb_vslgamma",
           ["1.0"],
           "fabsf(y[0]) < 1e-5f",
           "fb_vslgamma: lgamma(1)=0")
))
replacements.append((
    make_stub("fb_vdlgamma"),
    real_d("fb_vdlgamma",
           ["1.0"],
           "fabs(y[0]) < 1e-12",
           "fb_vdlgamma: lgamma(1)=0")
))
replacements.append((
    make_stub("fb_vclgamma"),
    complex_c("fb_vclgamma",
              ["1.0"], ["0.0"],
              "cabsf(y[0]) < 1e-5f",
              "fb_vclgamma: lgamma(1+0i)=0")
))
replacements.append((
    make_stub("fb_vzlgamma"),
    complex_z("fb_vzlgamma",
              ["1.0"], ["0.0"],
              "cabs(y[0]) < 1e-12",
              "fb_vzlgamma: lgamma(1+0i)=0")
))

# ─────────── SPECIAL: Bessel j0/j1/y0/y1 ────────────────────────────────────
# j0(0) = 1, j1(0) = 0, y0/y1 need positive x
replacements.append((
    make_stub("fb_vsj0"),
    real_s("fb_vsj0",
           ["0.0"],
           "fabsf(y[0]-1.0f) < 1e-4f",
           "fb_vsj0: j0(0)=1")
))
replacements.append((
    make_stub("fb_vdj0"),
    real_d("fb_vdj0",
           ["0.0"],
           "fabs(y[0]-1.0) < 1e-10",
           "fb_vdj0: j0(0)=1")
))
replacements.append((
    make_stub("fb_vcj0"),
    complex_c("fb_vcj0",
              ["0.0"], ["0.0"],
              "cabsf(y[0]-1.0f) < 1e-4f",
              "fb_vcj0: j0(0+0i)~1")
))
replacements.append((
    make_stub("fb_vzj0"),
    complex_z("fb_vzj0",
              ["0.0"], ["0.0"],
              "cabs(y[0]-1.0) < 1e-9",
              "fb_vzj0: j0(0+0i)~1")
))

replacements.append((
    make_stub("fb_vsj1"),
    real_s("fb_vsj1",
           ["0.0"],
           "fabsf(y[0]) < 1e-5f",
           "fb_vsj1: j1(0)=0")
))
replacements.append((
    make_stub("fb_vdj1"),
    real_d("fb_vdj1",
           ["0.0"],
           "fabs(y[0]) < 1e-12",
           "fb_vdj1: j1(0)=0")
))
replacements.append((
    make_stub("fb_vcj1"),
    complex_c("fb_vcj1",
              ["0.0"], ["0.0"],
              "cabsf(y[0]) < 1e-5f",
              "fb_vcj1: j1(0+0i)=0")
))
replacements.append((
    make_stub("fb_vzj1"),
    complex_z("fb_vzj1",
              ["0.0"], ["0.0"],
              "cabs(y[0]) < 1e-12",
              "fb_vzj1: j1(0+0i)=0")
))

# y0/y1: real-only (s/d), use x=1.0 (y0(1) ≈ 0.0883, y1(1) ≈ -0.1070)
replacements.append((
    make_stub("fb_vsy0"),
    real_s("fb_vsy0",
           ["1.0"],
           "isfinite(y[0])",
           "fb_vsy0: y0(1) is finite")
))
replacements.append((
    make_stub("fb_vdy0"),
    real_d("fb_vdy0",
           ["1.0"],
           "isfinite(y[0])",
           "fb_vdy0: y0(1) is finite")
))
replacements.append((
    make_stub("fb_vsy1"),
    real_s("fb_vsy1",
           ["1.0"],
           "isfinite(y[0])",
           "fb_vsy1: y1(1) is finite")
))
replacements.append((
    make_stub("fb_vdy1"),
    real_d("fb_vdy1",
           ["1.0"],
           "isfinite(y[0])",
           "fb_vdy1: y1(1) is finite")
))

# ─────────── IEEE-754 UTILITIES ───────────────────────────────────────────────
# These need extern declarations (no public header has them yet)
replacements.append((
    make_stub("fb_copysign"),
    '    TEST_CASE("fb_copysign");\n'
    '    {\n'
    '        double r = fb_copysign(3.5, -1.0);\n'
    '        ASSERT_TRUE(r == -3.5, "fb_copysign(3.5,-1)=-3.5");\n'
    '        double r2 = fb_copysign(-7.0, 2.0);\n'
    '        ASSERT_TRUE(r2 == 7.0, "fb_copysign(-7,2)=7");\n'
    '    }'
))
replacements.append((
    make_stub("fb_isdenormal"),
    '    TEST_CASE("fb_isdenormal");\n'
    '    {\n'
    '        ASSERT_TRUE(fb_isdenormal(5e-324) != 0, "fb_isdenormal: smallest denormal != 0");\n'
    '        ASSERT_TRUE(fb_isdenormal(1.0) == 0,    "fb_isdenormal: 1.0 is not denormal");\n'
    '    }'
))
replacements.append((
    make_stub("fb_isfinite"),
    '    TEST_CASE("fb_isfinite");\n'
    '    {\n'
    '        ASSERT_TRUE(fb_isfinite(1.0)      != 0, "fb_isfinite: 1.0 is finite");\n'
    '        ASSERT_TRUE(fb_isfinite(1.0/0.0)  == 0, "fb_isfinite: inf not finite");\n'
    '    }'
))
replacements.append((
    make_stub("fb_isinf"),
    '    TEST_CASE("fb_isinf");\n'
    '    {\n'
    '        ASSERT_TRUE(fb_isinf(1.0/0.0) != 0, "fb_isinf: inf");\n'
    '        ASSERT_TRUE(fb_isinf(1.0)     == 0, "fb_isinf: 1.0 not inf");\n'
    '    }'
))
replacements.append((
    make_stub("fb_isnan"),
    '    TEST_CASE("fb_isnan");\n'
    '    {\n'
    '        ASSERT_TRUE(fb_isnan(0.0/0.0) != 0, "fb_isnan: 0/0 is NaN");\n'
    '        ASSERT_TRUE(fb_isnan(1.0)     == 0, "fb_isnan: 1.0 not NaN");\n'
    '    }'
))
replacements.append((
    make_stub("fb_isnormal"),
    '    TEST_CASE("fb_isnormal");\n'
    '    {\n'
    '        ASSERT_TRUE(fb_isnormal(1.0)   != 0, "fb_isnormal: 1.0 is normal");\n'
    '        ASSERT_TRUE(fb_isnormal(0.0)   == 0, "fb_isnormal: 0.0 not normal");\n'
    '    }'
))

# ─────────── RUN ─────────────────────────────────────────────────────────────
with open(TEST_FILE, "r", encoding="utf-8") as f:
    src = f.read()

# ── 1. Add #include <fb_math.h> after the fb_stats.h include ─────────────────
INCLUDE_MARKER = "#include <fb_stats.h>"
if "#include <fb_math.h>" not in src:
    src = src.replace(
        INCLUDE_MARKER,
        INCLUDE_MARKER + "\n#include <fb_math.h>"
    )
    print("Added #include <fb_math.h>")

# ── 2. Add extern declarations for fb_is*/fb_copysign after the includes ──────
EXTERN_BLOCK = (
    "\n/* IEEE-754 utility externs (defined in src/utils/ieee754.c) */\n"
    "extern int    fb_isnan(double x);\n"
    "extern int    fb_isinf(double x);\n"
    "extern int    fb_isfinite(double x);\n"
    "extern int    fb_isnormal(double x);\n"
    "extern int    fb_isdenormal(double x);\n"
    "extern double fb_copysign(double x, double y);\n"
)
HELPER_MARKER = "/* Helper functions for fb_transform2 tests */"
if "extern int    fb_isnan" not in src:
    src = src.replace(HELPER_MARKER, EXTERN_BLOCK + "\n" + HELPER_MARKER)
    print("Added IEEE-754 extern declarations")

# ── 3. Replace stubs ──────────────────────────────────────────────────────────
ok = 0
fail = 0
for (old, new) in replacements:
    if old not in src:
        print(f"  MISS: {old[:60].strip()!r}")
        fail += 1
    else:
        src = src.replace(old, new, 1)
        ok += 1

with open(TEST_FILE, "w", encoding="utf-8") as f:
    f.write(src)

print(f"Replaced {ok}/{ok+fail} stubs successfully.")
if fail:
    sys.exit(1)
