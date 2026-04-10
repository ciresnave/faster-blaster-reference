import re
import os

filepath = 'C:/Users/cires/OneDrive/Documents/projects/faster-blaster/FASTER-BLASTER-OPERATIONS-SUPERSET.md'
with open(filepath, 'r', encoding='utf-8') as f:
    text = f.read()

# Pattern for `1. \`OP_NAME\``
pattern1 = r'^\s*\d+\.\s+`([A-Z0-9_a-z]+)`'
ops1 = set(re.findall(pattern1, text, re.MULTILINE))

# Look for other patterns, e.g. bullet points: `- \`OP_NAME\``
pattern2 = r'^\s*-\s+`([A-Z0-9_a-z]+)`'
ops2 = set(re.findall(pattern2, text, re.MULTILINE))

# Try a very generic pattern: any inline code block on its own line that looks like an op
# Actually, just search all words in backticks that start with alphabets, and filter
all_backticks = re.findall(r'`([a-zA-Z][A-Za-z0-9_]+)`', text)

print(f"Numbered list format: {len(ops1)} unique ops")
print(f"Bullet list format: {len(ops2)} unique ops")
print(f"Total inline code tokens: {len(set(all_backticks))}")

# Let's see some bullet list ops
print("\nBullet ops sample:", list(ops2)[:10])

# Let's count by section if possible
import re
sections = re.split(r'^##\s+(.*)$', text, flags=re.MULTILINE)
# sections[0] is everything before the first h2.
# Then sections[1] is title, sections[2] is content, etc.

for i in range(1, len(sections), 2):
    title = sections[i]
    content = sections[i+1]
    sec_ops = set(re.findall(pattern1, content, re.MULTILINE)) | set(re.findall(pattern2, content, re.MULTILINE))
    print(f"Section {title}: {len(sec_ops)} ops")

