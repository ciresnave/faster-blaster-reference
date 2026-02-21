# 🔬 Research Notes: Arbitrary Precision Math Options

**Date**: February 1, 2026  
**Topic**: GMP/MPFR Integration for High-Precision Validation  
**Status**: Research Complete - Ready for Phase 2

---

## Question Asked
How can we use arbitrary precision math (GMP/MPFR) to validate the numerical accuracy of our reference implementation across different precisions?

---

## Key Research Findings

### 1. GMP (GNU Multiple Precision) - High Precision Foundation

**Purpose**: Arbitrary-precision integer and rational arithmetic

**Key Characteristics**:
- ✅ Handles integers of unlimited size
- ✅ Rational number support (fraction representation)
- ✅ Well-established (30+ years, battle-tested)
- ✅ Free (LGPL v3 license)
- ⚠️ **Not designed for floating-point** (integers/rationals only)

**When to Use**:
- Exact rational computation (useful for some algorithms)
- Intermediate accumulation without rounding

**Example Use Case**:
```c
mpz_t large_integer;
mpz_init(large_integer);
mpz_set_str(large_integer, "123456789012345678901234567890", 10);
// Can now do exact arithmetic on 90-digit number
```

---

### 2. MPFR (Multiple Precision Floating-Point Rounding) - **PRIMARY CHOICE**

**Purpose**: Arbitrary-precision floating-point arithmetic with correct rounding

**Key Characteristics**:
- ✅ **Floating-point** (not integer-based)
- ✅ Arbitrary precision (configure at runtime: 64-bit, 128-bit, 256-bit, 512-bit, etc.)
- ✅ IEEE 754 compliance (correct rounding modes)
- ✅ Excellent documentation
- ✅ Free (LGPL v3 license)
- ✅ Built on top of GMP

**Why MPFR for Our Use Case**:
1. **Direct FP32 Comparison**: Set precision to 53-bit mantissa (IEEE 754 double) to validate FP32 behavior
2. **FP64 Validation**: Use 64-bit precision with custom exponent range
3. **Error Measurement**: Compare FP32/FP64 against 128-bit MPFR with correct rounding

**Example Use Case**:
```c
mpfr_t result;
mpfr_init2(result, 128);  // 128-bit precision
mpfr_set_d(result, 1.0, MPFR_RNDN);
mpfr_add_d(result, result, 1e-15, MPFR_RNDN);
// Now result has 128-bit precision representation
// Can compare against FP32 and FP64 versions
```

---

### 3. How to Use MPFR for Validation

**Three-Tier Validation Strategy**:

#### Tier 1: Double-Precision Reference (Current)
```
FP32 operation → FP64 result → MPFR comparison
  (lower prec)   (reference)    (exact ground truth)
```

#### Tier 2: Extended Precision Reference (Proposed - Phase 2)
```
FP32 operation → FP64 computation → MPFR (128-bit) comparison
```

**Validation Formula**:
```
error_from_flt_precision = abs(result_flt32 - result_mpfr_128bit) / abs(result_mpfr_128bit)
error_from_rounding_only = abs(result_flt64 - result_mpfr_128bit) / abs(result_mpfr_128bit)
```

#### Tier 3: Controlled Rounding Analysis (Phase 2+)
```
result_mpfr_rndn (round to nearest) 
result_mpfr_rndd (round down)
result_mpfr_rndu (round up)
result_mpfr_rndz (round toward zero)
// Compare all to FP32/FP64 to detect incorrect rounding behavior
```

---

## Installation & Setup

### Windows Installation

#### Option 1: VCPKG (Recommended)
```powershell
# Install both GMP and MPFR via vcpkg
vcpkg install gmp:x64-windows mpfr:x64-windows

# Your CMakeLists.txt will automatically find them
find_package(GMP REQUIRED)
find_package(MPFR REQUIRED)
target_link_libraries(your_target PRIVATE GMP::GMP MPFR::MPFR)
```

#### Option 2: Manual Build (Advanced)
```bash
# Download from GNU FTP
# https://gmplib.org/
# https://www.mpfr.org/

# Compile GMP first, then MPFR (depends on GMP)
# Takes 30-60 minutes on typical machine
```

#### Option 3: Pre-built Binaries
```
Pros: Fastest to get running
Cons: Need to find compatible versions
Resources: MPIR project provides Windows binaries
```

### CMakeLists.txt Integration
```cmake
# Add to your test CMakeLists.txt
find_package(GMP REQUIRED)
find_package(MPFR REQUIRED)

add_executable(test_with_mpfr
    test_framework.c
    test_blas_level1_mpfr.c  # New MPFR-based tests
)

target_link_libraries(test_with_mpfr 
    PRIVATE GMP::GMP MPFR::MPFR m
)
```

---

## Use Case 1: High-Precision Dot Product Validation

**Problem**: DDOT accumulates rounding errors. How much error is from algorithm vs. from FP64 precision?

**Solution with MPFR**:

```c
// Reference: MPFR with 256-bit precision
mpfr_t sum_ref;
mpfr_init2(sum_ref, 256);
mpfr_set_d(sum_ref, 0.0, MPFR_RNDN);

for (int i = 0; i < n; i++) {
    mpfr_t prod;
    mpfr_init2(prod, 256);
    mpfr_set_d(prod, x[i], MPFR_RNDN);
    mpfr_mul_d(prod, prod, y[i], MPFR_RNDN);
    mpfr_add(sum_ref, sum_ref, prod, MPFR_RNDN);
    mpfr_clear(prod);
}

// Get reference in FP64
double result_flt64 = mpfr_get_d(sum_ref, MPFR_RNDN);

// Call implementation
double result_impl = ddot(n, x, 1, y, 1);

// Measure error
double error = abs(result_impl - result_flt64) / abs(result_flt64);
```

**Insight**: Error << 1e-14 means algorithm is optimal for precision; error >> 1e-14 means improvement possible

---

## Use Case 2: Correct Rounding Verification

**Problem**: Does our SVD implementation round correctly?

**Solution with MPFR**:

```c
// Compute with all rounding modes
mpfr_t result_rndn, result_rndd, result_rndu, result_rndz;
mpfr_init2(result_rndn, 256);
mpfr_init2(result_rndd, 256);
// ... initialize others ...

// Compute reference
mpfr_svd_compute(..., result_rndn, MPFR_RNDN);
mpfr_svd_compute(..., result_rndd, MPFR_RNDD);
mpfr_svd_compute(..., result_rndu, MPFR_RNDU);
mpfr_svd_compute(..., result_rndz, MPFR_RNDZ);

// Check which rounding mode is used by our implementation
// If result_impl ≈ result_rndn: Our code uses round-to-nearest ✅
// If result_impl ≈ result_rndd: Our code uses round-down (unusual!) ⚠️
```

---

## Phase 2 Plan: MPFR Integration

### What (2-3 weeks)
1. **Week 1**: Install MPFR/GMP on all platforms
2. **Week 2**: Create test_blas_level1_mpfr.c (same tests but with MPFR reference)
3. **Week 3**: Expand to all BLAS operations with MPFR validation

### How
```
Existing tests (FP64 reference)
    ↓
    + MPFR layer (256-bit reference)
    ↓
Detailed error metrics (precision error vs. algorithm error)
```

### Output
```csv
test_name,precision,passed,failed,error_from_precision,error_from_algorithm
saxpy_basic,FP32,100,0,1.2e-7,0.3e-7
saxpy_basic,FP64,100,0,1.5e-15,0.1e-15
daxpy_basic,FP32,100,0,1.5e-7,0.4e-7
daxpy_basic,FP64,100,0,1.6e-15,0.2e-15
```

---

## Licensing & Legal

### GMP License
- **License**: LGPL v3
- **Allows**: Use in commercial/proprietary software
- **Requires**: Make available the improved GMP version (if modified)
- **Compatible**: Faster-blaster's GPL/LGPL licensing ✅

### MPFR License
- **License**: LGPL v3
- **Same terms as GMP**: Commercial use OK, modifications must be shared
- **Compatible**: Yes ✅

**Bottom Line**: You can use GMP + MPFR in faster-blaster without licensing conflicts.

---

## Alternatives Considered

### 1. Boost Multiprecision
**Pros**: C++ header-only library, easy integration  
**Cons**: Requires C++, slower than GMP/MPFR  
**Decision**: ❌ (We're C23, not C++)

### 2. Wolfram Mathematica/SageMath Integration
**Pros**: Extremely accurate, can verify symbolically  
**Cons**: External tool dependency, not C-native  
**Decision**: ❌ (Good for one-off verification, not CI/CD)

### 3. Intel Quad-Precision (QD) Library
**Pros**: Faster than arbitrary precision for 128-bit  
**Cons**: Fixed 128-bit, not arbitrary precision  
**Decision**: ⚠️ (Complement, not replacement)

### 4. Stay with FP64 Reference
**Pros**: Already working, no new dependencies  
**Cons**: Can't measure precision-error contribution  
**Decision**: ✅ Phase 1, upgrade to MPFR in Phase 2

---

## Recommended Action

### Phase 1 (This Week - 4 weeks)
- Use FP64 reference (no MPFR)
- Establishes baseline accuracy
- Validates implementation correctness
- **Dependency**: None

### Phase 2 (Weeks 5-8)
- Add MPFR as optional dependency
- Run parallel tests: FP64 vs MPFR-256bit
- Measure precision vs. algorithm error
- Improve algorithms where needed
- **Dependency**: vcpkg + GMP/MPFR packages

### Phase 2+ (Weeks 9+)
- Use MPFR for certifying accuracy bounds
- Document numerical error bounds for each operation
- Provide accuracy guarantees in specification

---

## Key Takeaway

**For Phase 1**: Current FP64 reference is sufficient for validation

**For Phase 2**: MPFR adds layer of precision analysis but is not critical

**Recommendation**: 
1. ✅ Complete Phase 1 with FP64 (what you're doing now)
2. ⏸️ Plan MPFR integration for Phase 2 if accuracy questions arise
3. 📋 Install MPFR early if you want it available (takes time)

---

## Resources

**GMP Documentation**: https://gmplib.org/  
**MPFR Documentation**: https://www.mpfr.org/  
**MPIR Project** (Windows support): https://github.com/BrianGladman/mpir  
**vcpkg Packages**: `vcpkg install gmp mpfr`

---

**Status**: ✅ Research Complete  
**Decision**: Use FP64 for Phase 1, defer MPFR to Phase 2  
**Next Action**: Begin Phase 1 testing (this week)

