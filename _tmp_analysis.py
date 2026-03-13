import os, re

has_real_impl = []
truly_stub = []

for fn in os.listdir("src/lapack/computational"):
    if not fn.endswith(".c"):
        continue
    path = os.path.join("src/lapack/computational", fn)
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        content = f.read()
    
    if "not yet implemented" not in content and "info = -999" not in content:
        continue
    
    basename = fn[:-2]
    underscore_has_real = False
    
    for m in re.finditer(r"void\s+" + re.escape(basename) + r"_\s*\([^)]*\)\s*\{", content):
        start = m.end()
        depth = 1
        pos = start
        while pos < len(content) and depth > 0:
            if content[pos] == "{": depth += 1
            elif content[pos] == "}": depth -= 1
            pos += 1
        body = content[start:pos-1]
        if "info = -999" not in body and "not yet implemented" not in body:
            underscore_has_real = True
        break
    
    if underscore_has_real:
        has_real_impl.append(fn)
    else:
        truly_stub.append(fn)

print(f"Has real _ impl but broken alias: {len(has_real_impl)}")
print(f"Truly no implementation: {len(truly_stub)}")
print()
print("Real impl (broken alias):")
for fn in sorted(has_real_impl):
    print(f"  {fn}")
print()
print("Truly no impl:")
for fn in sorted(truly_stub):
    print(f"  {fn}")
