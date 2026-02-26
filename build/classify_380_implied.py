import re
from pathlib import Path
from collections import Counter, defaultdict

spec = Path(r"c:/Users/cires/OneDrive/Documents/projects/faster-blaster/FASTER-BLASTER-OPERATIONS-SUPERSET.md").read_text(encoding='utf-8', errors='replace')
missing = [x.strip().lower() for x in Path('build/appendix_missing_in_reference.txt').read_text(encoding='utf-8').splitlines() if x.strip()]
bl = [x for x in missing if x.startswith(('p','s','d','c','z')) and not x.startswith(('cblas_','mkl_','fb_'))]

# collect wildcard tokens from spec (backticked + plain-like patterns)
wc_tokens = set()
wc_tokens.update(t.lower() for t in re.findall(r'`([^`]*\?[^`]*)`', spec))
wc_tokens.update(t.lower() for t in re.findall(r'\b[a-z][a-z0-9_]*\?[a-z0-9_]*\b', spec))
wc_tokens.update(t.lower() for t in re.findall(r'\b\?[a-z0-9_]+\b', spec))

# compile regexes replacing ? with one precision character
wc_regexes = []
for tok in wc_tokens:
    pat = '^' + re.escape(tok).replace('\\?', '[sdcz]') + '$'
    wc_regexes.append((tok, re.compile(pat)))

results = {}
by_source = defaultdict(list)
for op in bl:
    # explicit mention (as token/backtick/word)
    explicit = bool(re.search(rf'`{re.escape(op)}`|\b{re.escape(op)}\b', spec))

    implied_by = []
    for tok, rgx in wc_regexes:
        if rgx.match(op):
            implied_by.append(tok)

    if explicit:
        cls = 'explicit'
    elif implied_by:
        cls = 'wildcard_implied'
    else:
        cls = 'not_implied'

    results[op] = (cls, implied_by)
    by_source[cls].append(op)

print(f'TOTAL_380_BUCKET={len(bl)}')
for k in ('explicit','wildcard_implied','not_implied'):
    print(f'{k.upper()}={len(by_source[k])}')

print('NOT_IMPLIED_SAMPLE_START')
for op in by_source['not_implied'][:80]:
    print(op)
print('NOT_IMPLIED_SAMPLE_END')

# also show top wildcard sources
source_count = Counter()
for op in by_source['wildcard_implied']:
    for src in results[op][1]:
        source_count[src] += 1

print('TOP_WILDCARD_SOURCES_START')
for src,c in source_count.most_common(20):
    print(f'{src}\t{c}')
print('TOP_WILDCARD_SOURCES_END')

out = Path('build/inspect_380_implied_breakdown.txt')
with out.open('w', encoding='utf-8') as f:
    f.write(f'TOTAL={len(bl)}\n')
    f.write(f'EXPLICIT={len(by_source["explicit"])}\n')
    f.write(f'WILDCARD_IMPLIED={len(by_source["wildcard_implied"])}\n')
    f.write(f'NOT_IMPLIED={len(by_source["not_implied"])}\n\n')
    f.write('[NOT_IMPLIED]\n')
    for op in by_source['not_implied']:
        f.write(op+'\n')
    f.write('\n[EXPLICIT]\n')
    for op in by_source['explicit']:
        f.write(op+'\n')
    f.write('\n[WILDCARD_IMPLIED]\n')
    for op in by_source['wildcard_implied']:
        f.write(op+'\n')
print(f'WROTE={out}')
