# 🎯 Master Index: Phase 1 Testing Implementation

> Coverage/status note: this index is phase-specific documentation.
>
> For latest project-wide coverage metrics synced from regenerated reports, see `CURRENT_COVERAGE_STATUS.md`.

**Quick Navigation for Phase 1 Testing Framework**

---

## 📍 Start Here (Choose Your Path)

### 🚀 "I want to compile and run tests NOW"
→ Read: [PHASE_1_QUICK_START.md](PHASE_1_QUICK_START.md) (10 minutes)  
→ Copy: 3-step build command  
→ Execute: Compile → Run → View results  
→ **Time to first results: ~15 minutes**

### 📚 "I want to understand the architecture first"
→ Read: [PHASE_1_TESTING_FRAMEWORK.md](PHASE_1_TESTING_FRAMEWORK.md) (30 minutes)  
→ Topics: Framework design, test patterns, CI/CD integration  
→ **Comprehensive understanding: ~45 minutes**

### 📋 "I want the implementation plan"
→ Read: [PHASE_1_IMPLEMENTATION_PLAN.md](PHASE_1_IMPLEMENTATION_PLAN.md) (15 minutes)  
→ Topics: Timeline, success criteria, next steps  
→ **Management overview: ~20 minutes**

### 🔬 "I want to understand arbitrary precision math"
→ Read: [RESEARCH_NOTES_MPFR_INTEGRATION.md](RESEARCH_NOTES_MPFR_INTEGRATION.md) (20 minutes)  
→ Topics: GMP/MPFR options, Phase 2 planning  
→ **Future planning: ~30 minutes**

---

## 📁 Files Delivered Today

### Test Framework Code (750+ lines)
```
tests/
├── test_framework.h       Public interface (320+ lines)
├── test_framework.c       Implementation (430+ lines)
└── test_blas_level1.c     BLAS L1 tests (400+ lines, extensible)
```

**What they do**:
- `test_framework.h/c`: Core infrastructure for all 1,662 tests
  - IEEE 754 edge case handling
  - Relative error computation
  - Deterministic RNG
  - CSV export
  - Progress visualization

- `test_blas_level1.c`: 11 test cases for BLAS Level 1
  - SAXPY/DAXPY (vector addition)
  - SCOPY/DCOPY (vector copy)
  - SSCAL/DSCAL (vector scaling)
  - Basic + edge case tests
  - Template pattern for other operations

### Documentation (3,700+ words)
```
├── PHASE_1_QUICK_START.md (1,200 words)
│   └─ 3-step quick start, troubleshooting, one-liners
│
├── PHASE_1_TESTING_FRAMEWORK.md (2,500 words)
│   └─ Architecture, patterns, CI/CD integration
│
├── PHASE_1_IMPLEMENTATION_PLAN.md (1,000 words)
│   └─ Timeline, success criteria, next steps
│
└── RESEARCH_NOTES_MPFR_INTEGRATION.md (1,000 words)
    └─ GMP/MPFR options, Phase 2 planning
```

---

## 🔄 Workflow: How to Use This

### Day 1: Quick Start (15 minutes)
1. **Read**: PHASE_1_QUICK_START.md
2. **Copy**: Build command for your OS
3. **Execute**: Compile tests
4. **Result**: ✅ Executable ready

### Day 2: Run Tests (5 minutes)
1. **Execute**: Run test_blas_level1
2. **Review**: CSV output
3. **Verify**: All 11 tests pass
4. **Result**: ✅ Baseline established

### Day 3: Understand (30 minutes)
1. **Read**: PHASE_1_TESTING_FRAMEWORK.md
2. **Understand**: Framework design
3. **Review**: Test patterns
4. **Result**: ✅ Ready to extend

### Days 4-5: Expand (Varies)
1. **Create**: test_blas_level1_extended.c
2. **Add**: Remaining Level 1 operations (DOT, NRM2, ASUM, SWAP, etc.)
3. **Extend**: Complex number tests (CAXPY, ZAXPY)
4. **Result**: ✅ All 54 Level 1 operations tested

### Week 2-4: Scale Up
1. **Create**: test_blas_level2.c, test_blas_level3.c
2. **Expand**: All 174 BLAS operations
3. **Result**: ✅ Complete BLAS validation suite

---

## 📊 What Gets Tested

### Phase 1a: BLAS Level 1 (Current Week)
```
54 operations across:
- Vector operations: AXPY, COPY, SCALE, DOT, NRM2, ASUM, AMAX
- Rotation: ROTG, ROTMG, ROT, ROTM
- Swap operations
- Precision variants: S (FP32), D (FP64)
Target: ✅ All 54 passing
```

### Phase 1b: BLAS Level 2 (Week 2)
```
90 operations across:
- General matrix-vector: GEMV, GER, GERU, GERC
- Symmetric/Hermitian: SYMV, SYR, SYR2, HEMV, HER, HER2
- Triangular: TRMV, TRSV
- Banded and packed variants
Target: ✅ All 90 passing
```

### Phase 1c: BLAS Level 3 (Week 3)
```
30 operations across:
- General matrix-matrix: GEMM
- Symmetric/Hermitian: SYMM, HEMM, SYRK, SYRK2, HERK, HERK2
- Triangular: TRMM, TRSM
- Batched and strided variants
Target: ✅ All 30 passing
```

### Phase 1d: LAPACK (Week 4)
```
1488 operations across:
- Drivers: GESV, POSV, GELS, GEEV, SYEV, GESVD (first set)
- Computational: Factorizations, decompositions
- Auxiliary: Utilities and helpers
Target: ✅ Core drivers tested, foundation for others
```

---

## ✅ Success Criteria

### By End of Week 1
- [ ] Tests compile without errors
- [ ] 11 BLAS Level 1 tests pass
- [ ] All assertions pass (550+)
- [ ] CSV export working
- [ ] Error margins < 1e-6 (FP32), < 1e-14 (FP64)

### By End of Phase 1 (Week 4)
- [ ] 174 BLAS operations validated
- [ ] 100% pass rate across all tests
- [ ] Error metrics documented
- [ ] CI/CD pipeline prepared
- [ ] Performance baseline measured

### By End of Phase 2 (Week 8)
- [ ] LAPACK drivers validated
- [ ] Backend integration tested
- [ ] faster-blaster backends certified
- [ ] MPFR precision analysis (optional)

---

## 🛠️ Build Commands

### Windows (One-Liner)
```powershell
cd faster-blaster-reference; cmake -B build -G "Visual Studio 17 2022"; cmake --build build --target test_blas_level1 --config Release; .\build\Release\test_blas_level1.exe
```

### Linux/macOS (One-Liner)
```bash
cd faster-blaster-reference && cmake -B build . && cmake --build build --target test_blas_level1 && ./build/test_blas_level1
```

### Manual Compilation (Debugging)
```bash
# Step 1: Compile framework
gcc -c tests/test_framework.c -I include -I tests -O2 -o build/test_framework.o

# Step 2: Compile tests
gcc -c tests/test_blas_level1.c -I include -I tests -O2 -o build/test_blas_level1.o

# Step 3: Link
gcc build/test_framework.o build/test_blas_level1.o -L build -lcblas -llapack -lm -O2 -o test_blas_level1

# Step 4: Run
./test_blas_level1
```

---

## 📈 Metrics to Track

### Test Pass Rate
```
Week 1: 11/11 (100%) - BLAS L1 core
Week 2: 43/54 (80%) → 54/54 (100%) - All L1
Week 3: 90/90 (100%) - BLAS L2
Week 4: 30/30 (100%) - BLAS L3
```

### Error Margins
```
FP32: Track max error (target: < 1e-5)
FP64: Track max error (target: < 1e-14)
Avg:  Track average error across all operations
```

### Execution Time
```
Week 1: 11 tests → < 1 second
Week 2: 54 tests → < 3 seconds
Week 3: 144 tests → < 8 seconds
Week 4: 174 tests → < 10 seconds
```

---

## 🤔 FAQ

### Q: How long to first test results?
**A**: 10-15 minutes (compile + run)

### Q: What if tests fail?
**A**: Check [PHASE_1_QUICK_START.md](PHASE_1_QUICK_START.md) troubleshooting section

### Q: Can I run tests on Windows/Mac/Linux?
**A**: Yes, all three supported with appropriate build commands

### Q: What about complex numbers (CAXPY, etc.)?
**A**: Planned for Days 4-5 of Week 1 (extending Level 1 tests)

### Q: When do we test LAPACK?
**A**: Week 4 for core drivers, Phase 2 for full coverage

### Q: How does this connect to faster-blaster?
**A**: Phase 2 uses these tests to validate faster-blaster backends

---

## 🎓 Learning Path

**If you're new to this project**:
1. Read this master index (you are here) ✓
2. Read PHASE_1_QUICK_START.md
3. Compile and run tests
4. Read PHASE_1_TESTING_FRAMEWORK.md
5. Review test code (test_blas_level1.c)
6. Extend tests to all Level 1 operations

**If you're familiar with BLAS**:
1. Read PHASE_1_QUICK_START.md
2. Compile tests
3. Review test patterns in test_blas_level1.c
4. Start creating test_blas_level2.c

**If you want complete context**:
1. Read all 4 markdown files (3,700+ words)
2. Review test code
3. Check Copilot instructions for full specification

---

## 🚀 Your Next Action

**Right now?** Pick one:

- 🏃 **Fast Track** (15 min): Read [PHASE_1_QUICK_START.md](PHASE_1_QUICK_START.md) → Compile tests
- 🚶 **Moderate** (45 min): Read [PHASE_1_TESTING_FRAMEWORK.md](PHASE_1_TESTING_FRAMEWORK.md) → Compile tests
- 📖 **Thorough** (2 hrs): Read all 4 docs → Compile tests → Review code

**Best approach**: Start with PHASE_1_QUICK_START.md, then circle back to others as needed.

---

## 📞 Quick Reference

| Need         | File                 | Time   | Content                     |
| ------------ | -------------------- | ------ | --------------------------- |
| Quick start  | QUICK_START          | 10 min | 3 steps to first results    |
| Architecture | FRAMEWORK            | 30 min | Design + patterns           |
| Plan         | IMPLEMENTATION_PLAN  | 15 min | Timeline + criteria         |
| Research     | RESEARCH_NOTES       | 20 min | GMP/MPFR options            |
| Full context | Copilot instructions | 60 min | 3,442 operations documented |

---

**Ready to begin?** 

→ **Next step**: [PHASE_1_QUICK_START.md](PHASE_1_QUICK_START.md)

Time to first test results: ⏱️ **~10-15 minutes**

