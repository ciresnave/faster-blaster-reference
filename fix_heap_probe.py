#!/usr/bin/env python3
"""Replace heap_check_at with a 128-block sweep version."""
import re, sys

path = "tests/test_judge_missing.c"
with open(path, "r", encoding="utf-8") as f:
    content = f.read()

norm = content.replace("\r\n", "\n")

# Find the start of the old function
start_marker = "/* Heap validation macro for debugging heap corruption */"
end_marker = "}\n\n\n#define MAKE_CFLOAT"  # unique ending context

idx_start = norm.find(start_marker)
if idx_start < 0:
    print("ERROR: start marker not found")
    sys.exit(1)

# Find the closing brace of the function followed by the next section
fn_end = norm.find("\n}\n", idx_start)
if fn_end < 0:
    print("ERROR: cannot find function end")
    sys.exit(1)
fn_end += 3  # include the closing `}\n`

old_text = norm[idx_start:fn_end]
print("Found old function, length:", len(old_text))
print("Preview:", repr(old_text[:80]))

new_text = """/* Heap validation: sweep 128 x 48-byte allocs to exhaust LFH subsegment */
static inline void heap_check_at(const char *label) {
    if (!HeapValidate(GetProcessHeap(), 0, NULL)) {
        fprintf(stderr, "[HEAP CORRUPT: HeapValidate] at: %s\\n", label);
        fflush(stderr); abort();
    }
    void *ptrs[128];
    for (int _i = 0; _i < 128; _i++) {
        ptrs[_i] = malloc(48);
        if (!ptrs[_i]) {
            fprintf(stderr, "[HEAP CORRUPT: sweep malloc #%d failed] at: %s\\n", _i, label);
            fflush(stderr);
            for (int _j = 0; _j < _i; _j++) free(ptrs[_j]);
            abort();
        }
        memset(ptrs[_i], 0xAB, 48);
    }
    for (int _i = 0; _i < 128; _i++) free(ptrs[_i]);
    fprintf(stderr, "[HEAP OK - swept 128] at: %s\\n", label);
    fflush(stderr);
}
"""

new_norm = norm[:idx_start] + new_text + norm[fn_end:]

# Restore CRLF if original had it
if "\r\n" in content:
    new_norm = new_norm.replace("\n", "\r\n")

with open(path, "w", encoding="utf-8") as f:
    f.write(new_norm)

print("Done. New function length:", len(new_text))
