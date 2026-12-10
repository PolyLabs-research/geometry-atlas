"""Print the lines of a saved Wikipedia page that match a pattern, trimmed.
  python3 -I scripts/probe.py data/sources/wikipedia Page_slug 'regex' [width] [max]
"""
import json, re, sys
d, slug, pat = sys.argv[1], sys.argv[2], sys.argv[3]
width = int(sys.argv[4]) if len(sys.argv) > 4 else 260
mx = int(sys.argv[5]) if len(sys.argv) > 5 else 12
rec = json.load(open(f"{d}/{slug}.json"))
print(f"## {rec['title']} @ rev {rec['revid']} ({rec['timestamp'][:10]})  /{pat}/")
n = 0
for line in rec["wikitext"].split("\n"):
    m = re.search(pat, line)
    if m:
        a = max(0, m.start() - width // 2)
        print("   ", line[a:a + width].replace("\t", " "))
        n += 1
        if n >= mx:
            print("    ..."); break
if n == 0: print("    (no match)")
