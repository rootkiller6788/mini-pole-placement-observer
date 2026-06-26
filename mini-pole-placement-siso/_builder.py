import os, sys

BASE = "."
def w(path, content):
    full = os.path.join(BASE, path)
    os.makedirs(os.path.dirname(full), exist_ok=True)
    with open(full, "w", encoding="utf-8") as f:
        f.write(content)
    n = content.count("\n")
    print(f"  wrote {path} ({n} lines)")
    return n

total = 0

print("=== Building mini-pole-placement-siso ===")
