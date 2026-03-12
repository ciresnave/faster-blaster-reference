HEADER = "include/scalapack_reference.h"

MISSING_EXPORTS = [
    "void blacs_get_(",
    "void blacs_gridinit_(",
    "void blacs_gridinfo_(",
    "void blacs_gridexit_(",
    "void blacs_exit_(",
    "void descinit_(",
    "int numroc_(",
    "void pcher2_(",
    "void pzher2_(",
    "void pcher2k_(",
    "void pzher2k_(",
    "void pcdot(",
    "void pzdot(",
    "void pcger(",
    "void pzger(",
    "void pcsymm(",
    "void pzsymm(",
    "void pcsymv(",
    "void pzsymv(",
    "void pcsyr(",
    "void pzsyr(",
    "void pcsyr2(",
    "void pzsyr2(",
    "void pcsyrk(",
    "void pzsyrk(",
]

with open(HEADER, "r", encoding="utf-8-sig") as f:
    lines = f.readlines()

replaced = 0
new_lines = []
for line in lines:
    stripped = line.lstrip()
    matched = False
    for sig in MISSING_EXPORTS:
        if stripped.startswith(sig) and not stripped.startswith("FBR_EXPORT"):
            # Only at column 0 (no indent)
            if line.rstrip("\n") == stripped.rstrip("\n"):
                line = "FBR_EXPORT " + line
                replaced += 1
                matched = True
                break
    new_lines.append(line)

with open(HEADER, "w", encoding="utf-8") as f:
    f.writelines(new_lines)

print("Added FBR_EXPORT to " + str(replaced) + " declarations in header")
