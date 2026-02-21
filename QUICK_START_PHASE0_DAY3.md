# 🎯 Phase 0 Day 3 - Quick Start Command Reference

**Session Goal**: Implement 5 BLAS Level 1 operations with IEEE 754 precision support  
**Precision Infrastructure**: ✅ Complete (6 files, ~600 LOC)  
**Next**: 🔄 Implement SAXPY first

---

## 📂 File Locations (Quick Access)

```
faster-blaster-reference/
├── 📝 PHASE_0_DAY_3_PLAN.md ..................... [Original plan]
├── 📝 PHASE_0_DAY_3_STATUS.md ................... [Progress tracker]
├── 📝 PHASE_0_DAY_3_IMPLEMENTATION_CHECKLIST.md  [Task checklist]
├── 📝 SAXPY_IMPLEMENTATION_GUIDE.md ............. [Step-by-step SAXPY]
├── 📝 SESSION_SUMMARY_PHASE0_DAY3.md ........... [This session overview]
├── 📝 QUICK_START_PHASE0_DAY3.md ............... [THIS FILE]
│
├── include/blas_reference/
│   ├── precision_types.h ✅ Complete
│   ├── precision_config.h ✅ Complete
│   └── precision_dispatch.h ✅ Complete
│
├── src/precision/ ✅ Complete
│   ├── precision_types.c
│   ├── precision_config.c
│   ├── precision_dispatch.c
│   └── phase0_day3_test.c
│
└── src/blas/level1/ 🔄 Pending
    ├── saxpy.c ........................... [🔄 Next to create]
    ├── scopy.c ........................... [⏳ Coming later]
    ├── sscal.c ........................... [⏳ Coming later]
    ├── sdot.c ............................ [⏳ Coming later]
    └── snrm2.c ........................... [⏳ Coming later]
```

---

## 🚀 Quick Start (Copy-Paste Ready)

### Option A: Automated Setup (Recommended)

```bash
# Navigate to project
cd c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference

# Create build directory
mkdir -p build && cd build

# Configure with CMake
cmake .. -DCMAKE_BUILD_TYPE=Release -G "Unix Makefiles"

# Build library
cmake --build . --config Release -j

# Build tests
cmake --build . --config Release

# Run tests
ctest --verbose
```

### Option B: Manual File Creation

**1. Create SAXPY implementation** (`src/blas/level1/saxpy.c`):
```bash
# Copy the code from SAXPY_IMPLEMENTATION_GUIDE.md Step 1
# Save to: src/blas/level1/saxpy.c
```

**2. Create test file** (`tests/test_level1_saxpy.c`):
```bash
# Copy the code from SAXPY_IMPLEMENTATION_GUIDE.md Step 2
# Save to: tests/test_level1_saxpy.c
```

**3. Create test CMakeLists.txt** (if not exists):
```bash
# Create: tests/CMakeLists.txt
# Add contents from section "Step 3: Create Test Executable"
```

**4. Update main CMakeLists.txt**:
```bash
# Add to end of CMakeLists.txt (see SAXPY_IMPLEMENTATION_GUIDE.md Step 5)
```

**5. Build**:
```bash
cd build
cmake --build . --config Release -j
ctest --verbose
```

---

## 📊 Progress Status Dashboard

### Current Session Achievements

| Task                            | Status        | Time    | LOC    | Files |
| ------------------------------- | ------------- | ------- | ------ | ----- |
| **1. Precision Infrastructure** | ✅ COMPLETE    | 30 min  | 614    | 6     |
| **2. SAXPY Implementation**     | 🔄 PENDING     | 45 min  | ~150   | 1     |
| **3. SCOPY Implementation**     | ⏳ PENDING     | 30 min  | ~75    | 1     |
| **4. SSCAL Implementation**     | ⏳ PENDING     | 30 min  | ~75    | 1     |
| **5. SDOT Implementation**      | ⏳ PENDING     | 45 min  | ~100   | 1     |
| **6. SNRM2 Implementation**     | ⏳ PENDING     | 45 min  | ~125   | 1     |
| **7. Integration & Tests**      | ⏳ PENDING     | 60 min  | ~300   | 6     |
| **TOTAL**                       | 🔄 IN PROGRESS | 285 min | ~1,439 | 17    |

**Time Completed**: ~30 min / 285 min (10.5%)  
**Code Written**: ~614 LOC / ~1,439 LOC (42.6% - infrastructure heavy)  
**Estimated Remaining**: ~4 hours

---

## 🎯 Implementation Order (Strategic)

### Why This Order?

1. **SAXPY first** - Most fundamental, good for learning precision dispatch
2. **SCOPY second** - Simplest (just copy), builds confidence
3. **SSCAL third** - In-place modification, introduces variant
4. **SDOT fourth** - Return value, adds complexity
5. **SNRM2 last** - Numerical stability challenge, most complex

### Each Implementation Takes:

| Operation | Lines                | Time   | Complexity | Key Challenge     |
| --------- | -------------------- | ------ | ---------- | ----------------- |
| SAXPY     | ~75 each (FP32+FP64) | 45 min | Easy       | Stride handling   |
| SCOPY     | ~50 each             | 30 min | Very Easy  | Simple loop       |
| SSCAL     | ~50 each             | 30 min | Easy       | In-place logic    |
| SDOT      | ~75 each             | 45 min | Medium     | Return value      |
| SNRM2     | ~100 each            | 45 min | Hard       | Overflow handling |

---

## 🔗 Documentation Cross-Reference

### "Where do I find...?"

| Need                   | Document                                    | Section                           |
| ---------------------- | ------------------------------------------- | --------------------------------- |
| Overall plan           | `PHASE_0_DAY_3_PLAN.md`                     | Entire file                       |
| Task checklist         | `PHASE_0_DAY_3_IMPLEMENTATION_CHECKLIST.md` | Task breakdown                    |
| SAXPY step-by-step     | `SAXPY_IMPLEMENTATION_GUIDE.md`             | Steps 1-2, then build             |
| Precision architecture | `SESSION_SUMMARY_PHASE0_DAY3.md`            | "Precision Infrastructure Design" |
| Current status         | `PHASE_0_DAY_3_STATUS.md`                   | Progress tracking section         |
| Code style             | `.github/copilot-instructions.md`           | Development Patterns              |
| Full design spec       | `FASTER-BLASTER-OPERATIONS-SUPERSET.md`     | BLAS sections                     |

---

## 💻 Commands Cheat Sheet

### Build System

```bash
# Navigate to project root
cd c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference

# Create/clean build directory
mkdir -p build
cd build

# Configure CMake (one time)
cmake .. -DCMAKE_BUILD_TYPE=Release -G "Unix Makefiles"

# Rebuild library
cmake --build . --config Release -j

# Run tests
ctest --verbose                                # All tests
ctest --verbose -R saxpy                       # Just SAXPY tests
ctest --verbose --output-on-failure            # Show failures

# Clean build
cmake --build . --target clean
```

### File Operations

```bash
# List all source files
ls src/blas/level1/*.c
ls src/precision/*.c

# Check CMakeLists.txt has correct includes
grep -i "precision" CMakeLists.txt

# Count LOC (lines of code)
wc -l include/blas_reference/precision_types.h
wc -l src/precision/*.c
```

### Debugging

```bash
# Compile with verbose output
cmake --build . --verbose

# Check for warnings
cmake --build . 2>&1 | grep -i warning

# Inspect generated build files
cat build/CMakeFiles/blas_lapack_reference.dir/link.txt
```

---

## ✅ Before You Start

Verify these are in place:

- [ ] **Precision headers exist**:
  ```bash
  ls include/blas_reference/precision_*.h
  # Should show: precision_config.h, precision_dispatch.h, precision_types.h
  ```

- [ ] **Precision sources exist**:
  ```bash
  ls src/precision/*.c
  # Should show: precision_config.c, precision_dispatch.c, precision_types.c, phase0_day3_test.c
  ```

- [ ] **CMakeLists.txt has PRECISION_SOURCES**:
  ```bash
  grep "PRECISION_SOURCES" CMakeLists.txt
  # Should show lines with file(GLOB PRECISION_SOURCES ...)
  ```

- [ ] **Build directory ready**:
  ```bash
  mkdir -p build
  cd build
  cmake .. -DCMAKE_BUILD_TYPE=Release
  ```

If any are missing, refer to `SESSION_SUMMARY_PHASE0_DAY3.md` for the complete setup.

---

## 📋 Implementation Workflow (Each Operation)

For SAXPY, SCOPY, SSCAL, SDOT, SNRM2:

### 1️⃣ Create Implementation

```bash
# Open editor and create: src/blas/level1/[operation].c
# Copy template from SAXPY_IMPLEMENTATION_GUIDE.md
# Modify for specific operation
```

### 2️⃣ Create Tests

```bash
# Open editor and create: tests/test_level1_[operation].c
# Copy template from SAXPY_IMPLEMENTATION_GUIDE.md
# Add test cases for edge cases
```

### 3️⃣ Build & Test

```bash
cd build
cmake --build . --config Release -j
ctest --verbose -R [operation]
```

### 4️⃣ Verify

- ✅ Compiles with no warnings
- ✅ All tests pass
- ✅ Output matches expected results
- ✅ Handles edge cases (n=0, stride variations)

### 5️⃣ Document

- Add to `PHASE_0_DAY_3_IMPLEMENTATION_CHECKLIST.md`
- Mark task status as `✅ COMPLETE`
- Note any interesting implementation details

---

## 🎓 Learning Objectives

By end of Phase 0, you will have learned:

### ✅ Precision Infrastructure
- How precision dispatch system works
- Thread-local context management
- Function pointer dispatch for performance

### ✅ BLAS Implementation
- Fortran-compatible vs CBLAS interfaces
- Stride handling (positive, negative, zero)
- Edge case handling (n=0, n=1, large n)

### ✅ Testing Strategy
- Floating-point comparison with tolerance
- Spot-checking large vectors
- Edge case coverage
- Parameterized tests

### ✅ Build System Integration
- CMake glob patterns for source discovery
- Cross-platform compilation (Windows + Linux/Mac)
- CTest for automated testing

---

## ⏱️ Time Management

**Total Budget**: ~4 hours

- **Task 1** ✅: 30 min (Complete)
- **Task 2** 🔄: 45 min (Next)
- **Tasks 3-6** ⏳: 2h 10 min
- **Task 7** ⏳: 1h (Integration & final tests)

**Flexible sections** (can reduce if time is tight):
- Reduce test cases (keep essential cases)
- Skip MPFR variants (not needed for Phase 0)
- Minimize documentation (add later)

**Critical sections** (must complete):
- All 5 operations must compile
- Core functionality tests must pass
- Build system must integrate cleanly

---

## 🎯 Success Criteria (Phase 0 Complete)

When Phase 0 is done, you should have:

1. ✅ **5 BLAS Level 1 operations implemented**
   - SAXPY (y := α*x + y)
   - SCOPY (y := x)
   - SSCAL (x := α*x)
   - SDOT (dot := sum(x_i * y_i))
   - SNRM2 (norm := sqrt(sum(x_i²)))

2. ✅ **Both IEEE 754 precisions**
   - Single precision (float, 32-bit)
   - Double precision (double, 64-bit)

3. ✅ **Complete test coverage**
   - Basic correctness
   - Stride variations
   - Edge cases
   - Large vectors

4. ✅ **Integrated build system**
   - All 5 operations compile
   - Tests auto-discover and run via CTest
   - No compiler warnings

5. ✅ **Documentation**
   - Implementation guide (SAXPY_IMPLEMENTATION_GUIDE.md)
   - Progress tracking (PHASE_0_DAY_3_IMPLEMENTATION_CHECKLIST.md)
   - Status summary (PHASE_0_DAY_3_STATUS.md)

---

## 🚀 Next: Start SAXPY Implementation

1. **Read** `SAXPY_IMPLEMENTATION_GUIDE.md` (this session's guide)
2. **Create** `src/blas/level1/saxpy.c` (follow Step 1)
3. **Create** `tests/test_level1_saxpy.c` (follow Step 2)
4. **Build** `cmake --build . --config Release -j`
5. **Test** `ctest --verbose -R saxpy`
6. **Verify** All tests pass ✅

Estimated time: 45 minutes

---

**Current Time**: ~10:30 AM (session started ~10:00 AM infrastructure complete)  
**Expected Completion**: ~2:30 PM (4 hours total)

---

## 📞 Quick Help

**Q: Build error - CMake not found?**  
A: Install CMake 3.15+: `choco install cmake --version 3.30`

**Q: Compiler error - Clang not found?**  
A: Ensure MSYS2 MinGW64 Clang: `pacman -S mingw-w64-x86_64-clang`

**Q: Test not running?**  
A: Check tests subdirectory exists and has tests/CMakeLists.txt with `add_executable()` and `add_test()`

**Q: Stride handling confusing?**  
A: Stride example:
```c
incx = 2 means: step by 2 elements in x array
x = [a, b, c, d, e, f]
     0   2   4        // Process elements at indices 0, 2, 4
```

---

**Status**: Ready to implement! ✅  
**Next Action**: Create SAXPY files and run tests  
**Questions?** Refer to linked documentation files above

Good luck! 🚀

