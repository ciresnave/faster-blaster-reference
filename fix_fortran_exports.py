"""
fix_fortran_exports.py
Add FBR_EXPORT to Fortran-convention (_suffix) and extended BLAS function
definitions in src/blas/level1/ that are missing the export attribute.
"""
import re
import os

L1_DIR = os.path.join(os.path.dirname(__file__), "src", "blas", "level1")

# Pattern: a function definition line that:
#  - Starts at column 0 (no indentation)
#  - Has a C return type (including _Complex variants)
#  - Function name ends with _ or is an extended BLAS symbol without cblas_ prefix
#  - Is NOT already preceded by FBR_EXPORT

# We match lines of the form:
#   <type> <name>_(  OR  void saxpby(  etc.
# where <type> may span into a following line for _Complex types.

# Extended BLAS symbols that tests reference directly (no cblas_, no trailing _)
EXTENDED_SYMS = {
    "saxpby", "daxpby", "caxpby", "zaxpby",
    "saxpy_batch", "daxpy_batch", "caxpy_batch", "zaxpy_batch",
    "saxpy_batch_strided", "daxpy_batch_strided", "caxpy_batch_strided", "zaxpy_batch_strided",
    "scopy_batch", "dcopy_batch", "ccopy_batch", "zcopy_batch",
    "scopy_batch_strided", "dcopy_batch_strided", "ccopy_batch_strided", "zcopy_batch_strided",
}

# Regex for function definitions at column 0 that need export:
# Captures: possibly multi-word return type + function name ending in _( or extended name(
DEF_PATTERN = re.compile(
    r'^'                        # start of line
    r'(?!FBR_EXPORT)'           # not already exported
    r'(?!static\s)'             # not static
    r'(?!//|/\*)'               # not in a comment
    r'(?P<ret>'
        r'(?:(?:float|double|int|void)\s+(?:_Complex\s+)?)'  # real or complex return
    r')'
    r'(?P<name>\w+_)\s*\(',     # name ending in _
    re.MULTILINE
)

EXT_PATTERN = re.compile(
    r'^'
    r'(?!FBR_EXPORT)'
    r'(?!static\s)'
    r'(?!//|/\*)'
    r'(?P<ret>(?:float|double|int|void)\s+)'
    r'(?P<name>' + '|'.join(re.escape(s) for s in sorted(EXTENDED_SYMS)) + r')\s*\(',
    re.MULTILINE
)


def fix_file(path: str) -> int:
    with open(path, "r", encoding="utf-8") as f:
        content = f.read()

    new_content = content
    count = 0

    # Fix Fortran _ functions
    def add_export_fortran(m):
        return "FBR_EXPORT " + m.group(0)

    new_content2 = DEF_PATTERN.sub(add_export_fortran, new_content)
    count += new_content2.count("FBR_EXPORT") - new_content.count("FBR_EXPORT")
    new_content = new_content2

    # Fix extended BLAS symbols
    fixed = EXT_PATTERN.sub(add_export_fortran, new_content)
    added = fixed.count("FBR_EXPORT") - new_content.count("FBR_EXPORT")
    count += added
    new_content = fixed

    if count > 0:
        with open(path, "w", encoding="utf-8") as f:
            f.write(new_content)
        print(f"  Fixed {count} export(s) in {os.path.basename(path)}")
    return count


total = 0
for fname in os.listdir(L1_DIR):
    if fname.endswith(".c"):
        total += fix_file(os.path.join(L1_DIR, fname))

print(f"\nTotal exports added: {total}")
