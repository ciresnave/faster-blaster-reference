import re

SCALAPACK_REF = "src/scalapack/scalapack_reference.c"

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

with open(SCALAPACK_REF, "r", encoding="utf-8") as f:
    content = f.read()

replaced = 0
for sig in MISSING_EXPORTS:
    lines = content.split("\n")
    new_lines = []
    for line in lines:
        stripped = line.lstrip()
        if (stripped.startswith(sig) and
                not line.strip().startswith("FBR_EXPORT") and
                not line.strip().startswith("//") and
                not line.strip().startswith("*") and
                line == stripped):  # column 0 only
            line = "FBR_EXPORT " + line
            replaced += 1
        new_lines.append(line)
    content = "\n".join(new_lines)

with open(SCALAPACK_REF, "w", encoding="utf-8") as f:
    f.write(content)

print(f"Added FBR_EXPORT to {replaced} functions")
