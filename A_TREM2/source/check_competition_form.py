"""Read the public NOGIN challenge page and record its form controls and links."""
import argparse
import hashlib
import json
from html.parser import HTMLParser
from pathlib import Path
from urllib.request import Request, urlopen


class PublicForm(HTMLParser):
    def __init__(self):
        super().__init__()
        self.controls = []
        self.links = []
        self.heading_parts = []
        self.text_parts = []
        self.heading = False
        self.ignored = False

    def handle_starttag(self, tag, attrs):
        values = dict(attrs)
        if tag in ("script", "style"):
            self.ignored = True
        elif tag == "h1":
            self.heading = True
        elif tag == "a" and values.get("href"):
            self.links.append(values["href"])
        elif tag in ("input", "textarea"):
            self.controls.append({
                "name": values.get("name"), "type": values.get("type", tag),
                "accept": values.get("accept"), "multiple": "multiple" in values,
                "maxlength": values.get("maxlength"), "html_required": "required" in values,
            })

    def handle_endtag(self, tag):
        if tag in ("script", "style"):
            self.ignored = False
        elif tag == "h1":
            self.heading = False

    def handle_data(self, data):
        text = data.strip()
        if text and not self.ignored:
            self.text_parts.append(text)
            if self.heading:
                self.heading_parts.append(text)


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--url", default="https://noginai.com/challenge")
    args.add_argument("--html", type=Path, help="Optionally inspect a saved HTML response")
    args.add_argument("--output", type=Path, default=Path("results/nogin_form_snapshot.json"))
    config = args.parse_args()
    if config.html:
        raw = config.html.read_bytes()
        source = {"url": config.url, "input": "local HTML"}
    else:
        request = Request(config.url, headers={"User-Agent": "Mozilla/5.0"})
        with urlopen(request, timeout=30) as response:
            raw = response.read()
            source = {"url": config.url, "resolved_url": response.geturl(), "http_status": response.status}
    form = PublicForm()
    form.feed(raw.decode("utf-8"))
    body = " ".join(form.text_parts)
    report = {
        "source": source, "bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest(),
        "heading": " ".join(form.heading_parts), "controls": form.controls,
        "file_size_label_present_50_MB": "50MB" in body.replace(" ", ""),
        "links": list(dict.fromkeys(form.links)),
        "terms_in_visible_page_text": {
            term: term.casefold() in body.casefold()
            for term in ["阿尔茨海默", "TREM2", "二硫键", "氨基丁酸", "甲基化", "血脑屏障", "原创", "截止"]
        },
    }
    config.output.parent.mkdir(parents=True, exist_ok=True)
    config.output.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
