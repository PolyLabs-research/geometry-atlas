"""Fetch the current wikitext of Wikipedia pages, with revision id and time, for source checks.

  python3 -I scripts/fetch_wikipedia.py data/sources/wikipedia "Title one" "Title two" ...

Saves one JSON per page: {title, revid, timestamp, wikitext}. Polite: one request every six seconds, with back-off.
The saved text is data to read, never to run.
"""
import json, re, sys, time, urllib.error, urllib.parse, urllib.request

out = sys.argv[1]
for title in sys.argv[2:]:
    slug = re.sub(r"[^A-Za-z0-9]+", "_", title).strip("_")
    url = "https://en.wikipedia.org/w/api.php?" + urllib.parse.urlencode({
        "action": "query", "prop": "revisions", "rvprop": "ids|timestamp|content", "rvslots": "main",
        "format": "json", "formatversion": "2", "redirects": "1", "titles": title})
    req = urllib.request.Request(url, headers={"User-Agent": "source-check-script/0.1 (generic client)"})
    try:
        for attempt in range(5):          # back off when the site says "too many requests"
            try:
                with urllib.request.urlopen(req, timeout=40) as r:
                    data = json.load(r)
                break
            except urllib.error.HTTPError as e:
                if e.code != 429 or attempt == 4:
                    raise
                wait = int(e.headers.get("Retry-After") or 0) or 30 * (attempt + 1)
                time.sleep(min(wait, 180))
        page = data["query"]["pages"][0]
        if page.get("missing"):
            print(f"MISSING  {title}")
            continue
        rev = page["revisions"][0]
        rec = {"title": page["title"], "asked": title, "revid": rev["revid"], "timestamp": rev["timestamp"],
               "wikitext": rev["slots"]["main"]["content"]}
        json.dump(rec, open(f"{out}/{slug}.json", "w"), ensure_ascii=False)
        print(f"ok  {page['title']}  rev {rev['revid']}  {rev['timestamp']}  {len(rec['wikitext']):,} chars")
    except Exception as e:
        print(f"ERROR  {title}: {type(e).__name__} {str(e)[:100]}")
    time.sleep(6.0)
