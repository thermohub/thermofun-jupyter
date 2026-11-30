"""Copy the tutorials of ThermoFun into this folder as notebooks.

The tutorials live in the ThermoFun repository (docs/tutorials), as MyST Markdown notebooks that run at each build of
its documentation site. This script takes them from GitHub, or from a local clone, and writes:

- one .ipynb for each tutorial, without the hidden check cells of the site and without the paragraph of the site that
  offers the notebook; a link to another notebook is a relative path, so that it opens in the same Jupyter (also on
  mybinder, where a mybinder link would start a second server); any other link goes to the file on GitHub;
- the data files that the tutorials read (aq17-thermofun.json, minimal.yaml, mineral-methods.yaml).

Do not edit the notebooks here: change the tutorial in ThermoFun, then run this script again.

    python get-tutorials.py                       # from GitHub, branch master
    python get-tutorials.py --ref v2.0.0          # another branch or tag: take the one of your ThermoFun
    python get-tutorials.py --from ~/git/thermofun
    python get-tutorials.py --execute             # also run them, to keep the outputs (needs that ThermoFun)

Needs jupytext (pip install jupytext); --execute also needs nbconvert and ipykernel.
"""

import argparse
import json
import pathlib
import re
import subprocess
import sys
import urllib.request

REPOSITORY = "thermohub/thermofun"
FOLDER = "docs/tutorials"
HERE = pathlib.Path(__file__).resolve().parent
INDEX = "../how-to-use-thermofun-examples.ipynb"   # at the root of thermofun-jupyter
OFFER = "This page is the Jupyter notebook"          # the paragraph of the site that offers the notebook


class GitHub:
    def __init__(self, ref):
        self.ref = ref

    def _get(self, url):
        request = urllib.request.Request(url, headers={"User-Agent": "thermofun-jupyter"})
        with urllib.request.urlopen(request, timeout=60) as response:
            return response.read()

    def list(self):
        """Name and path of each file of the folder; a link (symlink) gives the path of its target."""
        url = "https://api.github.com/repos/%s/contents/%s?ref=%s" % (REPOSITORY, FOLDER, self.ref)
        files = {}
        for entry in json.loads(self._get(url)):
            path = entry["path"]
            target = None
            if entry["type"] == "symlink":
                target = json.loads(self._get(entry["url"]))["target"]
            elif entry["type"] == "file" and entry.get("size", 0) < 300 and not entry["name"].endswith(".md"):
                text = self.read(path).decode("utf-8", "replace").strip()   # a link can come as a file with its target as text
                if text.startswith("../") and "\n" not in text:
                    target = text
            if target:
                path = _normal(FOLDER + "/" + target)
            if entry["type"] in ("file", "symlink"):
                files[entry["name"]] = path
        return files

    def read(self, path):
        return self._get("https://raw.githubusercontent.com/%s/%s/%s" % (REPOSITORY, self.ref, path))


class Clone:
    def __init__(self, root):
        self.root = pathlib.Path(root).expanduser().resolve()

    def list(self):
        return {p.name: str(p.resolve().relative_to(self.root)) for p in (self.root / FOLDER).iterdir() if p.is_file()}

    def read(self, path):
        return (self.root / path).read_bytes()


def _normal(path):
    parts = []
    for part in path.split("/"):
        if part == "..":
            parts.pop()
        elif part not in ("", "."):
            parts.append(part)
    return "/".join(parts)


def _links(text, ref):
    """A link to another tutorial opens its notebook, by a relative path; any other relative link goes to GitHub."""
    def replace(match):
        target, anchor = match[1], match[2] or ""
        if re.fullmatch(r"\d\d-[a-z0-9-]+\.md", target):
            return "](%s)" % (target[:-3] + ".ipynb")   # an anchor of the site does not fit a notebook: dropped
        return "](https://github.com/%s/blob/%s/%s%s)" % (REPOSITORY, ref, _normal(FOLDER + "/" + target), anchor)
    return re.sub(r"\]\((?!https?:|#|mailto:)([^)#\s]+)(#[^)\s]*)?\)", replace, text)


def notebook(text, ref):
    import jupytext
    import nbformat
    nb = jupytext.reads(text, fmt="myst")
    nb.cells = [c for c in nb.cells if "remove-cell" not in c.metadata.get("tags", [])]
    for cell in nb.cells:
        if cell.cell_type == "markdown":
            paragraphs = [p for p in cell.source.split("\n\n") if not p.startswith(OFFER)]
            cell.source = _links("\n\n".join(paragraphs), ref)
    nb.cells.append(nbformat.v4.new_markdown_cell("**Back:** [all examples](%s)." % INDEX))
    nb.metadata.pop("jupytext", None)
    nb.metadata["thermofun_tutorial"] = {"repository": REPOSITORY, "ref": ref, "path": FOLDER}
    return nb


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--ref", default="master", help="branch or tag of ThermoFun (default: master)")
    parser.add_argument("--from", dest="clone", help="a local clone of ThermoFun, in place of GitHub")
    parser.add_argument("--execute", action="store_true", help="run each notebook and keep its outputs")
    args = parser.parse_args(argv)

    import jupytext
    source = Clone(args.clone) if args.clone else GitHub(args.ref)
    files = source.list()
    tutorials = sorted(name for name in files if re.fullmatch(r"\d\d-[a-z0-9-]+\.md", name))
    if not tutorials:
        sys.exit("No tutorials in %s of %s" % (FOLDER, args.clone or args.ref))

    for old in HERE.glob("[0-9][0-9]-*.ipynb"):
        old.unlink()
    for name, path in files.items():
        if name.endswith((".json", ".yaml")):
            (HERE / name).write_bytes(source.read(path))
            print("data    ", name)
    for name in tutorials:
        nb = notebook(source.read(files[name]).decode("utf-8"), args.ref)
        out = HERE / (name[:-3] + ".ipynb")
        if args.execute:
            from nbconvert.preprocessors import ExecutePreprocessor
            ExecutePreprocessor(timeout=600, kernel_name="python3").preprocess(nb, {"metadata": {"path": str(HERE)}})
        jupytext.write(nb, out, fmt="ipynb")
        print("notebook", out.name)


if __name__ == "__main__":
    main()
