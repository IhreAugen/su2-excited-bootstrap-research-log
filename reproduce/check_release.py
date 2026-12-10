"""Validate release documentation, local links and supplied source syntax."""
from pathlib import Path
from urllib.parse import unquote, urlsplit
from hashlib import sha256
import ast
import json
import re

ROOT = Path(__file__).resolve().parents[1]


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def main():
    docs = list(ROOT.glob("*.md"))
    for name in ("docs", "research", "results"):
        docs += list((ROOT/name).glob("*.md"))
    count = 0
    for path in docs:
        text = path.read_text(encoding="utf-8")
        require(not any(x in text for x in ("sandbox:", "file://", "", "")),
                "nonportable link or renderer token in "+str(path.relative_to(ROOT)))
        require("\\[" not in text and "\\]" not in text,
                "use GitHub math blocks: "+str(path.relative_to(ROOT)))
        fences = [line for line in text.splitlines() if line.startswith("```")]
        require(len(fences) % 2 == 0, "unbalanced fence: "+str(path.relative_to(ROOT)))
        for label, url in re.findall(r"\[([^\]]+)\]\(([^)]+)\)", text):
            if url.startswith(("https://", "http://", "mailto:", "#")):
                continue
            target = (path.parent/unquote(urlsplit(url).path)).resolve()
            require(target.is_relative_to(ROOT), "link outside package: "+url)
            require(target.exists(), "broken link in "+str(path.relative_to(ROOT))+": "+url)
            count += 1
    pyfiles = list((ROOT/"reproduce").glob("*.py"))
    for path in pyfiles:
        ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    manifest_count = 0
    manifest = ROOT/"manifest.json"
    if manifest.exists():
        data = json.loads(manifest.read_text(encoding="utf-8"))
        for row in data["files"]:
            path = (ROOT/row["path"]).resolve()
            require(path.is_relative_to(ROOT) and path.is_file(), "invalid manifest path")
            blob = path.read_bytes()
            require(len(blob) == row["bytes"] and sha256(blob).hexdigest() == row["sha256"],
                    "release hash mismatch: "+row["path"])
            manifest_count += 1
    print(json.dumps({"status": "PASS", "markdown_documents": len(docs),
                      "local_links": count, "new_python_files_parsed": len(pyfiles),
                      "release_manifest_entries": manifest_count,
                      "scope": "Static link, math-delimiter and syntax checks; not a live GitHub rendering test"}))


if __name__ == "__main__":
    main()
