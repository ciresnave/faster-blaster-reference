# 🎯 PHASE 1 Quick Start Guide

**Start Here for Immediate Action**

---

## Current Status
✅ **Test Framework Complete** - Ready to compile and validate  
📦 **All 1,662 Operations** - Defined in faster-blaster-reference  
⏳ **Next**: Compile tests and validate BLAS Level 1

---

## What You Have Right Now

### Test Infrastructure (Created)
```
faster-blaster-reference/tests/
├── test_framework.h       (Public interface - 320+ lines)
├── test_framework.c       (Implementation - 430+ lines)
├── test_blas_level1.c     (11 BLAS L1 tests - extended)
└── test_framework.csv     (Results export format)
```

### What's Tested Now
- **SAXPY**: Basic + edge case (zero scalar)
- **DAXPY**: Basic + edge case
- **SCOPY**: Basic, zero-size vector, stride
- **DCOPY**: Basic + edge case
- **SSCAL**: Basic + zero scalar
- **DSCAL**: Basic + edge case
- **Plus 5 more** (edge cases for all)

**Total**: 11 test cases covering 6 core operations

---

## 3-Step Quick Start

### Step 1️⃣: Compile Tests (5 minutes)

#### Option A: Using CMake
```bash
cd faster-blaster-reference/build

# Regenerate with test targets
cmake .. -DCMAKE_BUILD_TYPE=Release

# Build tests
cmake --build . --target test_blas_level1
```

#### Option B: Manual Compilation (Windows)
```powershell
cd faster-blaster-reference

# Step 1: Compile framework
clang -c tests/test_framework.c `
  -I include `
  -I tests `
  -O2 `
  -o build/test_framework.o

# Step 2: Compile tests
clang -c tests/test_blas_level1.c `
  -I include `
  -I tests `
  -O2 `
  -o build/test_blas_level1.o

# Step 3: Link (if library built)
clang build/test_framework.o build/test_blas_level1.o `
  -L build `
  -l blas_lapack_reference `
  -lm `
  -o build/test_blas_level1.exe
```

#### Option C: Linking with system BLAS
```bash
# If libcblas available (MKL, OpenBLAS, etc.)
clang tests/test_framework.c tests/test_blas_level1.c \
  -I include \
  -I tests \
  -lcblas -llapack -lm \
  -O2 \
  -o test_blas_level1
```

### Step 2️⃣: Run Tests (1 minute)

```bash
# Windows
.\build\test_blas_level1.exe

# Linux/macOS
./test_blas_level1
```

**Expected Output**:
```
╔════════════════════════════════════════════════════════════╗
║  BLAS LEVEL 1 - Phase 1 Correctness Test Suite             ║
║  faster-blaster-reference Implementation Validation        ║
╚════════════════════════════════════════════════════════════╝

Running 11 test cases...

[========================================] 100%

╔════════════════════════════════════════════════════════════╗
║           TEST SUITE SUMMARY - PHASE 1                   ║
╚════════════════════════════════════════════════════════════╝

Total Tests Run:     11
Total Assertions:    550 passed, 0 failed, 0 skipped
Success Rate:        100.00%
Total Time:          0.1 seconds

✅ ALL TESTS PASSED

Results exported to: test_results_blas_level1.csv
```

### Step 3️⃣: Review Results (2 minutes)

```bash
# View CSV output
cat test_results_blas_level1.csv

# Expected format:
# test_name,precision,passed,failed,skipped,max_error,avg_error,time_ms
# saxpy_basic,FP32,100,0,0,1.23e-06,6.15e-07,10
# saxpy_zero_scalar,FP32,50,0,0,0.00e+00,0.00e+00,5
# ... 9 more rows
```

---

## What Each Test Does

### Basic Tests (x6)
Test core operation with random data:
- **saxpy_basic**: y += a*x with random vectors
- **daxpy_basic**: Same for double precision
- **scopy_basic**: x → y with random data
- **dcopy_basic**: Same for double precision
- **sscal_basic**: y *= a with random vector
- **dscal_basic**: Same for double precision

**Validation**: Relative error < 1e-6 (FP32) or 1e-14 (FP64)

### Edge Case Tests (x5)
Test special/boundary conditions:
- **saxpy_zero_scalar**: Scalar = 0 (should not modify vector)
- **daxpy_zero_scalar**: Same for double precision
- **scopy_zero_size**: Copying 0 elements (should do nothing)
- **dcopy_zero_size**: Same for double precision
- **sscal_unit_vector**: All elements = 1.0

**Validation**: Strict equality (0.0 tolerance for edge cases)

---

## Troubleshooting

### ❌ Compilation Failed: "test_framework.h not found"
```bash
# Fix: Ensure you're in correct directory
cd faster-blaster-reference
```

### ❌ Linking Failed: "undefined reference to cblas_saxpy"
```bash
# Option 1: Build reference library first
cd faster-blaster-reference/build
cmake ..
cmake --build .

# Option 2: Link with system BLAS instead
clang -lcblas -llapack -lm  # Add these flags
```

### ❌ Test Crashes or Shows Wrong Results
```bash
# Debug: Check test data
# Add to test_blas_level1.c before test:
printf("Input x[0]=%f, y[0]=%f\n", x[0], y[0]);

# Recompile and run
```

---

## Test Coverage Roadmap

### Week 1: BLAS Level 1 ✅ (Current)
- **11 test cases** covering 6 core operations
- **Status**: Ready to run

### Week 2: Expand Level 1
- Add remaining operations (DOT, NRM2, ASUM, SWAP, ROTG, etc.)
- Add complex variants (CAXPY, ZAXPY, etc.)
- **Target**: 54 operations fully tested

### Week 3: BLAS Level 2
- Matrix-vector operations (GEMV, TRMV, SYMV)
- Rank updates (GER, SYR, SYR2)
- **Target**: 90 operations tested

### Week 4: BLAS Level 3 + LAPACK Drivers
- Matrix-matrix operations (GEMM, SYMM, TRSM)
- Linear system solvers (GESV, POSV)
- **Target**: 150 operations tested

### Phase 2: LAPACK Computational + Auxiliary
- Factorizations (GETRF, POTRF, GEQRF)
- Eigenvalue solvers (GEEV, SYEV)
- **Target**: Full 1,662 operations validated

---

## Key Metrics to Track

After each run, monitor:

1. **Pass Rate**: % of tests passing
   - Target: 100% by end of Week 1
   
2. **Max Error**: Largest relative error observed
   - FP32 target: < 1e-5
   - FP64 target: < 1e-14

3. **Avg Error**: Mean relative error
   - FP32 target: < 1e-7
   - FP64 target: < 1e-15

4. **Execution Time**: Speed indicator
   - Target: All 11 tests < 1 second
   - Expanded (54 ops): < 5 seconds
   - Full (1662 ops): < 2 minutes

---

## Files You Need

✅ **Already Created**:
- `tests/test_framework.h`
- `tests/test_framework.c`
- `tests/test_blas_level1.c`
- This quick start guide

📋 **Before you compile**:
- Verify `include/` has cblas.h and lapacke.h
- Verify library built (libfaster_blaster_reference.a)
- Have clang/gcc installed (or MSVC on Windows)

---

## One-Liner Commands

```bash
# Full build + test (Linux/macOS)
cd faster-blaster-reference && cmake -B build . && \
  cmake --build build --target test_blas_level1 && \
  ./build/test_blas_level1

# Full build + test (Windows PowerShell)
cd faster-blaster-reference; cmake -B build .; `
  cmake --build build --target test_blas_level1; `
  .\build\test_blas_level1.exe

# View results
cat test_results_blas_level1.csv  # or type (Windows)
```

---

## Next Steps After Tests Pass

✅ **Tests Pass?** → **Do This**:

1. **Commit Results**
   ```bash
   git add tests/ PHASE_1_TESTING_FRAMEWORK.md
   git commit -m "Phase 1: BLAS Level 1 test framework + 11 core tests passing"
   ```

2. **Expand Coverage**
   - Create `test_blas_level1_extended.c`
   - Add remaining Level 1 operations (DOT, NRM2, SWAP, etc.)
   - Run extended test suite

3. **Create Level 2 Tests**
   - Copy test_blas_level1.c → test_blas_level2.c
   - Add GEMV, GER, TRMV, SYMV tests
   - Adapt patterns for matrix operations

4. **Set Up CI/CD**
   - Add GitHub Actions workflow
   - Auto-run tests on every push
   - Track accuracy over time

---

**Time to First Results**: ~10 minutes ⏱️  
**Expected Success Rate**: 100% ✅  
**Ready to Begin?**: Yes! Start with Step 1️⃣

