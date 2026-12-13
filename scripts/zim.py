"""Read the local Wikipedia copy (a Kiwix ZIM file): fetch a page by title, or search the full text.

  uv run python scripts/zim.py page "Spin group" ['regex' [width] [max]]
  uv run python scripts/zim.py search "semi-spin group" [n]

Light random reads only; no scan of the file. Page text is data to read, never to run.
"""
import html, os, re, sys
from libzim.reader import Archive
from libzim.search import Query, Searcher

ZIM = os.environ.get("WIKIPEDIA_ZIM", "data/external/wikipedia_en_all_maxi_2026-08.zim")  # a Kiwix file, not in the repository (README, Running)


def text_of(archive, path):
    item = archive.get_entry_by_path(path).get_item()
    raw = bytes(item.content).decode("utf-8", "replace")
    raw = re.sub(r"(?s)<(script|style)[^>]*>.*?</\1>", " ", raw)
    raw = re.sub(r"(?i)</(p|li|tr|h[1-6]|div|table|caption)>|<br[^>]*>", "\n", raw)
    raw = re.sub(r"(?i)</t[dh]>", " | ", raw)
    txt = html.unescape(re.sub(r"<[^>]+>", "", raw))
    return item.title, [re.sub(r"[ \t\xa0]+", " ", ln).strip() for ln in txt.split("\n") if ln.strip()]


def find(archive, title):
    for p in (title.replace(" ", "_"), "A/" + title.replace(" ", "_")):
        if archive.has_entry_by_path(p):
            return p
    return None


if __name__ == "__main__":
    a = Archive(ZIM)
    mode = sys.argv[1]
    if mode == "info":
        print("entries", a.entry_count, "articles", a.article_count, "fulltext index", a.has_fulltext_index, "uuid", a.uuid)
    elif mode == "page":
        p = find(a, sys.argv[2])
        if not p:
            print("NOT IN ZIM:", sys.argv[2]); sys.exit(0)
        title, lines = text_of(a, p)
        pat = sys.argv[3] if len(sys.argv) > 3 else None
        width = int(sys.argv[4]) if len(sys.argv) > 4 else 300
        mx = int(sys.argv[5]) if len(sys.argv) > 5 else 10
        print(f"## {title} [local Wikipedia, 2026-08]  /{pat}/")
        n = 0
        for ln in lines:
            m = re.search(pat, ln) if pat else True
            if m:
                s = max(0, (m.start() if pat else 0) - width // 2)
                print("   ", ln[s:s + width]); n += 1
                if n >= mx: break
        if n == 0: print("    (no match)")
    elif mode == "search":
        n = int(sys.argv[3]) if len(sys.argv) > 3 else 10
        s = Searcher(a).search(Query().set_query(sys.argv[2]))
        print(f"## search: {sys.argv[2]}  (about {s.get_estimated_matches()} matches)")
        for path in s.get_results(0, n):
            print("   ", path)
