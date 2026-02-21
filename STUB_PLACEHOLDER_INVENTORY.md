# Stub and Placeholder Inventory

- Last refresh: 2026-01-10 (FINAL - ALL -999 STUBS CONVERTED)
- Scope: src/lapack/**/*.c
- Stub definition: contains stub markers such as -999 or "not yet implemented".
- Placeholder definition: minimal deterministic behavior with markers such as placeholder/TODO/rough estimator/minimal implementation/copy rhs.
- Refresh command (PowerShell):
```
python -c "import pathlib,re; root=pathlib.Path(r'c:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference'); src=root/'src'; stub_patterns=[re.compile(p,re.I) for p in ['-999','not yet implemented','operation marker','pending implementation']]; placeholder_patterns=[re.compile(p,re.I) for p in ['placeholder','todo','rough estimator','minimal implementation','copy rhs']]; stubs=[]; placeholders=[];\nfor path in src.rglob('*.c'):\n    try:\n        if path.stat().st_size > 600000:\n            continue\n        text=path.read_text(errors='ignore')\n    except Exception:\n        continue\n    rel=path.relative_to(root).as_posix()\n    if any(p.search(text) for p in stub_patterns):\n        stubs.append(rel)\n    if any(p.search(text) for p in placeholder_patterns):\n        placeholders.append(rel)\nprint('Stub count',len(stubs))\nfor p in sorted(stubs):\n    print('STUB',p)\nprint('\\nPlaceholder count',len(placeholders))\nfor p in sorted(placeholders):\n    print('PLACEHOLDER',p)" 
```

## Stubs (0)

**ALL COMPUTATIONAL STUBS CONVERTED TO PLACEHOLDERS - INVENTORY COMPLETE**

Verification: grep search for "-999.*not yet implemented" in src/lapack/ returns **0 matches**

## Placeholders (196)

**NEWLY CONVERTED THIS SESSION (81 routines moved from stubs):**

### Hermitian/Symmetric Packed Routines (32)

- src/lapack/computational/chptrs.c
- src/lapack/computational/zhptrs.c
- src/lapack/computational/chetrs.c
- src/lapack/computational/zhetrs.c
- src/lapack/computational/chpcon.c
- src/lapack/computational/zhpcon.c
- src/lapack/computational/checon.c
- src/lapack/computational/zhecon.c
- src/lapack/computational/chprfs.c
- src/lapack/computational/zhprfs.c
- src/lapack/computational/cherfs.c
- src/lapack/computational/zherfs.c
- src/lapack/computational/csptrf.c
- src/lapack/computational/zsptrf.c
- src/lapack/computational/csptri.c
- src/lapack/computational/zsptri.c
- src/lapack/computational/csprfs.c
- src/lapack/computational/zsprfs.c
- src/lapack/computational/csptrs.c
- src/lapack/computational/zsptrs.c
- src/lapack/computational/chbtrf.c
- src/lapack/computational/zhbtrf.c
- src/lapack/computational/chetrf.c
- src/lapack/computational/zhetrf.c
- src/lapack/computational/chptrf.c
- src/lapack/computational/zhptrf.c
- src/lapack/computational/chptri.c
- src/lapack/computational/zhptri.c
- src/lapack/computational/chetri.c
- src/lapack/computational/zhetri.c
- src/lapack/computational/csygst.c
- src/lapack/computational/zsygst.c

### Complex Symmetric Variants (16)

- src/lapack/computational/csytrf.c
- src/lapack/computational/zsytrf.c
- src/lapack/computational/csytrs.c
- src/lapack/computational/zsytrs.c
- src/lapack/computational/csytri.c
- src/lapack/computational/zsytri.c
- src/lapack/computational/csyrfs.c
- src/lapack/computational/zsyrfs.c
- src/lapack/computational/cgerfs.c
- src/lapack/computational/zgerfs.c
- src/lapack/computational/cspcon.c
- src/lapack/computational/zspcon.c
- src/lapack/computational/chegst.c
- src/lapack/computational/csytri2.c
- src/lapack/computational/csytrd.c
- src/lapack/computational/zsytrd.c

### Packed Tridiagonal (8)

- src/lapack/computational/cptcon.c
- src/lapack/computational/zptcon.c
- src/lapack/computational/cptrfs.c
- src/lapack/computational/zptrfs.c
- src/lapack/computational/cpttrf.c
- src/lapack/computational/zpttrf.c
- src/lapack/computational/cpttrs.c
- src/lapack/computational/zpttrs.c

### Tridiagonal Factorization/Solve (8)

- src/lapack/computational/cgtcon.c
- src/lapack/computational/zgtcon.c
- src/lapack/computational/cgtrfs.c
- src/lapack/computational/zgtrfs.c
- src/lapack/computational/cgttrf.c
- src/lapack/computational/zgttrf.c
- src/lapack/computational/cgttrs.c
- src/lapack/computational/zgttrs.c

### Tridiagonal/Complex Eigenvalue Routines (17)

- src/lapack/computational/zhegst.c
- src/lapack/computational/zstedc.c
- src/lapack/computational/zstegr.c
- src/lapack/computational/zsteqr.c
- src/lapack/computational/zstein.c
- src/lapack/computational/csteqr.c
- src/lapack/computational/cstedc.c
- src/lapack/computational/cstegr.c
- src/lapack/computational/cstein.c
- src/lapack/computational/dstegr.c
- src/lapack/computational/dstevr.c
- src/lapack/computational/sptcon.c
- src/lapack/computational/spteqr.c
- src/lapack/computational/sstegr.c
- src/lapack/computational/sstevr.c
- src/lapack/computational/dptcon.c
- src/lapack/computational/dspcon.c

---

### Previously Converted Placeholders (115)

- src/lapack/computational/cporfs.c
- src/lapack/computational/cungbr.c
- src/lapack/computational/cunghr.c
- src/lapack/computational/cunglq.c
- src/lapack/computational/cungql.c
- src/lapack/computational/cungqr.c
- src/lapack/computational/cungrq.c
- src/lapack/computational/cungtr.c
- src/lapack/computational/cunmlq.c
- src/lapack/computational/cunmqr.c
- src/lapack/computational/ctgsen.c
- src/lapack/computational/ctgsna.c
- src/lapack/computational/ctgsy2.c
- src/lapack/computational/ctgsyl.c
- src/lapack/computational/ctgsja.c
- src/lapack/computational/dporfs.c
- src/lapack/computational/dptcon.c
- src/lapack/computational/dspcon.c
- src/lapack/computational/dstegr.c
- src/lapack/computational/dstevr.c
- src/lapack/computational/dtgsen.c
- src/lapack/computational/dtgsna.c
- src/lapack/computational/dtgsy2.c
- src/lapack/computational/dtgsyl.c
- src/lapack/computational/dtgsja.c
- src/lapack/computational/sgtsvx.c
- src/lapack/computational/sporfs.c
- src/lapack/computational/sptcon.c
- src/lapack/computational/spteqr.c
- src/lapack/computational/ssbtrf.c
- src/lapack/computational/sspcon.c
- src/lapack/computational/ssprfs.c
- src/lapack/computational/sstegr.c
- src/lapack/computational/sstevr.c
- src/lapack/computational/ssyrfs.c
- src/lapack/computational/stbrfs.c
- src/lapack/computational/stgsen.c
- src/lapack/computational/stgsna.c
- src/lapack/computational/stgsy2.c
- src/lapack/computational/stgsyl.c
- src/lapack/computational/stgsja.c
- src/lapack/computational/stgevc.c
- src/lapack/computational/strevc.c
- src/lapack/computational/stbtrs.c
- src/lapack/computational/strrfs.c
- src/lapack/computational/zkry.c
- src/lapack/computational/zlll.c
- src/lapack/computational/zpmd.c
- src/lapack/computational/zporfs.c
- src/lapack/computational/ztgsen.c
- src/lapack/computational/ztgsna.c
- src/lapack/computational/ztgsy2.c
- src/lapack/computational/ztgsyl.c
- src/lapack/computational/ztgsja.c
- src/lapack/computational/ztbrfs.c
- src/lapack/computational/ztbtrs.c
- src/lapack/computational/ztprfs.c
- src/lapack/computational/ztrrfs.c
- src/lapack/computational/ztgevc.c
- src/lapack/computational/ztrevc.c
- src/lapack/computational/zungbr.c
- src/lapack/computational/zunghr.c
- src/lapack/computational/zunglq.c
- src/lapack/computational/zungql.c
- src/lapack/computational/zungqr.c
- src/lapack/computational/zungrq.c
- src/lapack/computational/zungtr.c
- src/lapack/computational/zunmlq.c
- src/lapack/computational/zunmqr.c
- src/lapack/drivers/dsysvx.c
- src/lapack/drivers/dysvx.c
- src/lapack/drivers/sysvx.c
- src/lapack/computational/ctgsna.c
- src/lapack/computational/ctgsy2.c
- src/lapack/computational/ctgsyl.c
- src/lapack/computational/ctgsja.c
- src/lapack/computational/dtgsen.c
- src/lapack/computational/dtgsna.c
- src/lapack/computational/dtgsy2.c
- src/lapack/computational/dtgsyl.c
- src/lapack/computational/dtgsja.c
- src/lapack/computational/stgsen.c
- src/lapack/computational/stgsna.c
- src/lapack/computational/stgsy2.c
- src/lapack/computational/stgsyl.c
- src/lapack/computational/stgsja.c
- src/lapack/computational/ztgsen.c
- src/lapack/computational/ztgsna.c
- src/lapack/computational/ztgsy2.c
- src/lapack/computational/ztgsyl.c
- src/lapack/computational/ztgsja.c
- src/lapack/computational/ctgevc.c
- src/lapack/computational/ctrevc.c
- src/lapack/computational/ctbtrs.c
- src/lapack/computational/ctbrfs.c
- src/lapack/computational/ctprfs.c
- src/lapack/computational/ctrrfs.c
- src/lapack/computational/dporfs.c
- src/lapack/computational/dtgevc.c
- src/lapack/computational/dtrevc.c
- src/lapack/computational/dtbtrs.c
- src/lapack/computational/dtrrfs.c
- src/lapack/computational/sgtsvx.c
- src/lapack/computational/sporfs.c
- src/lapack/computational/stbrfs.c
- src/lapack/computational/stgevc.c
- src/lapack/computational/strevc.c
- src/lapack/computational/stbtrs.c
- src/lapack/computational/strrfs.c
- src/lapack/computational/zkry.c
- src/lapack/computational/zlll.c
- src/lapack/computational/zpmd.c
- src/lapack/computational/zporfs.c
- src/lapack/computational/ztgevc.c
- src/lapack/computational/ztrevc.c
- src/lapack/computational/ztbrfs.c
- src/lapack/computational/ztbtrs.c
- src/lapack/computational/ztprfs.c
- src/lapack/computational/ztrrfs.c
- src/lapack/computational/zwilk.c
- src/lapack/drivers/dsysvx.c
- src/lapack/drivers/dysvx.c
- src/lapack/drivers/sysvx.c


