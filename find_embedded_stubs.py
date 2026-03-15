import os, re

# Find functions whose entire body is *info = 0 (possible with void casts)
stub_pattern = re.compile(
    r'FBR_EXPORT\s+\w[\w\s*]*\s+(\w+_\??)\s*\([^)]*\)\s*\{([^}]*)\}',
    re.DOTALL
)

def is_stub_body(body):
    """Return True if body is just *info=0 with no real computation."""
    lines = [l.strip() for l in body.strip().split('\n') if l.strip()]
    if not lines:
        return False
    # Must have exactly info=0 line
    has_info = any('*info = 0' in l or '*info=0' in l for l in lines)
    if not has_info:
        return False
    # All lines must be: void casts, *info=0, comments, or empty
    for l in lines:
        if l.startswith('//') or l.startswith('/*') or l.startswith('*'):
            continue
        if re.match(r'\(void\)\w+;', l):
            continue
        if '*info = 0' in l or '*info=0' in l:
            continue
        # Any other line = not a stub
        return False
    return True

src_dir = r'c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src'
stubs_found = []
for root, dirs, files in os.walk(src_dir):
    for fname in files:
        if not fname.endswith('.c'):
            continue
        path = os.path.join(root, fname)
        with open(path, encoding='utf-8', errors='replace') as f:
            content = f.read()
        for m in stub_pattern.finditer(content):
            fname_match = m.group(1)
            body = m.group(2)
            if is_stub_body(body):
                rel = path.replace(src_dir, 'src')
                stubs_found.append((rel, fname_match))

print(f"Found {len(stubs_found)} embedded stubs:")
for path, fn in sorted(stubs_found):
    print(f"  {path}: {fn}")
