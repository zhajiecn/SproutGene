"""Check project metadata without importing the desktop app or its dependencies."""
import ast
import json
import re
from pathlib import Path
from urllib.parse import unquote, urlsplit

import yaml

ROOT = Path(__file__).resolve().parents[1]
APP = ROOT / "sproutgene/ui/license_assets/Application"


def read(path):
    return (ROOT / path).read_text(encoding="utf-8")


def check_license():
    for source, bundled in (("LICENSE", "LICENSE.txt"), ("USER_AGREEMENT.md", "USER_AGREEMENT.md")):
        if (ROOT / source).read_bytes() != (APP / bundled).read_bytes():
            raise ValueError(f"Bundled {bundled} differs from {source}")

    scope = json.loads(read(APP / "LICENSE_SCOPE.json"))
    citation = yaml.safe_load(read("CITATION.cff"))
    metadata = {}
    for node in ast.parse(read("sproutgene/__init__.py")).body:
        if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name):
            name = node.targets[0].id
            if name in {"__version__", "__license__", "__copyright_holder__", "__author__", "__email__"}:
                metadata[name] = ast.literal_eval(node.value)
    for key in ("version", "license"):
        if not citation[key] == scope[key] == metadata[f"__{key}__"]:
            raise ValueError(f"Conflicting {key} in CITATION.cff, license scope or package")
    if scope["public_copyright_holder"] != metadata["__copyright_holder__"]:
        raise ValueError("Copyright holder differs between license scope and package")
    author = citation["authors"][0]
    if f"{author['given-names']} {author['family-names']}" != metadata["__author__"]:
        raise ValueError("Lead author differs between citation and package")
    if author["email"] != metadata["__email__"]:
        raise ValueError("Contact email differs between citation and package")


def check_windows():
    scope = json.loads(read(APP / "LICENSE_SCOPE.json"))
    version = scope["version"]
    resource = read("installer/windows/version.txt")
    revision = re.search(r"StringStruct\('FileVersion', '([0-9.]+)'", resource).group(1)
    if (f'BUILD = "{revision}"' not in read("sproutgene/platform/windows_build.py")
            or f"SproutGene-{revision}-Windows-x64.zip" not in read(".github/workflows/windows.yml")
            or f"SproutGene-{revision}-Windows-x64-Setup" not in read("installer/windows/SproutGene.iss")
            or revision.rsplit(".", 1)[0] != version
            or f"StringStruct('ProductVersion', '{version}')" not in resource
            or f'BuildVersion "{revision}"' not in read("installer/windows/SproutGene.iss")
            or "filevers=" + str(tuple(map(int, revision.split(".")))) not in resource):
        raise ValueError("Inconsistent Windows file and installer versions")
    for name in ("docs/install-windows.md", "docs/install-windows-zh-CN.md",
                 "docs/windows-x64-test.txt", "installer/windows/Installation.txt"):
        if revision not in read(name):
            raise ValueError(f"Missing Windows revision in {name}")
    for module in (ROOT / "sproutgene/platform").glob("windows*.py"):
        if module.relative_to(ROOT).as_posix() not in scope["own_expression_application_module_paths"]:
            raise ValueError(f"Missing Windows source scope for {module.name}")


def check_links():
    for name in ("README.md", "README_zh-CN.md", "CONTRIBUTING.md", "SECURITY.md",
                 "CHANGELOG.md", "docs/macos-preview.md", "docs/windows-build.md",
                 "docs/install-windows-zh-CN.md", "docs/install-windows.md"):
        doc = ROOT / name
        for target in re.findall(r'\]\(([^)]+)\)|<img[^>]+src="([^"]+)"', read(doc)):
            link = urlsplit(target[0] or target[1])
            if not link.scheme and link.path and not (doc.parent / unquote(link.path)).exists():
                raise FileNotFoundError(f"{name} links to missing {link.path}")


def check_forms():
    directory = ROOT / ".github/ISSUE_TEMPLATE"
    for name in ("config.yml", "bug_report.yml", "feature_request.yml"):
        path = directory / name
        form = yaml.safe_load(read(path))
        if path.name == "config.yml":
            if not isinstance(form.get("blank_issues_enabled"), bool):
                raise ValueError("blank_issues_enabled must be a boolean")
            continue
        if not all(form.get(key) for key in ("name", "description", "body")):
            raise ValueError(f"Missing form metadata in {path.name}")
        ids = [field["id"] for field in form["body"] if "id" in field]
        if len(ids) != len(set(ids)):
            raise ValueError(f"Duplicate field ID in {path.name}")


if __name__ == "__main__":
    check_license()
    check_windows()
    check_links()
    check_forms()
