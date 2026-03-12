import os
import re

BASE = r"C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference"

# Files with the n=0 quick-return bug
FILES_HSEQR = [
    r"src\lapack\computational\chseqr.c",
    r"src\lapack\computational\dhseqr.c",
    r"src\lapack\computational\shseqr.c",
    r"src\lapack\computational\zhseqr.c",
]

# Pattern: after the n < 0 check, before the !a check
N0_QR = "  if (*n == 0) return;  /* Quick-return: empty matrix */\n"

fixed = 0
for rel_path in FILES_HSEQR:
    path = os.path.join(BASE, rel_path)
    with open(path, "r", encoding="utf-8-sig") as f:
        content = f.read()
    
    # Find "if (*n == 0)" already there?
    if "*n == 0" in content:
        print(f"ALREADY HAS n=0 check: {rel_path}")
        continue
    
    # Insert quick-return after the n < 0 validation block
    # Find: "if (!n || *n < 0) {" block and insert after its closing brace + newline
    old = "  /* Validate inputs */\n  if (!n || *n < 0) {"
    new = "  /* Validate inputs */\n  if (!n || *n < 0) {"
    
    # Instead, find "    return;\n  }\n\n  if (!a" and insert before that
    insertion_point = "  if (!a || !lda || *lda < 1) {"
    if insertion_point in content:
        content = content.replace(insertion_point, N0_QR + "  " + insertion_point.lstrip(), 1)
        with open(path, "w", encoding="utf-8") as f:
            f.write(content)
        print(f"Fixed: {rel_path}")
        fixed += 1
    else:
        # Try alternative: find "return;\n  }\n" followed by "\n  if (!" and insert there
        # Look for the end of the n-check block
        m = re.search(r"if \(\*n < 0\) \{[^}]+\}\n\n", content)
        if m:
            end = m.end()
            content = content[:end] + N0_QR + content[end:]
            with open(path, "w", encoding="utf-8") as f:
                f.write(content)
            print(f"Fixed (alternative): {rel_path}")
            fixed += 1
        else:
            print(f"COULD NOT FIX: {rel_path} - pattern not found")

print(f"Fixed {fixed} files")
