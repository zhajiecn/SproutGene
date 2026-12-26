"""Pass only two public synthetic projects between isolated desktop CI jobs."""
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile
import zlib

from Bio import SeqIO
from sproutgene.core.design_workspace import DesignWorkspace, PrimerEntity
from sproutgene.core.sgene_format import export_sgene, import_sgene_document

ROOT = Path(__file__).resolve().parents[1]
LABEL = "跨原点 α · 复核"


def semantic(raw):
    value = json.loads(raw)
    del value["created"]
    return value


def exchange(turn, packet, folder):
    """A creates, B edits and creates, A checks and edits, B checks."""
    if turn not in range(4):
        raise ValueError("Invalid transfer step")
    incoming = json.loads(zlib.decompress(bytes.fromhex(packet))) if packet else []
    if len(incoming) != (0, 2, 4, 2)[turn]:
        raise ValueError("Missing or duplicated transfer")
    result = []
    for index, key in enumerate(("circular", "workspace")):
        local = folder / (key + " 本地.sgene")
        if key == "circular":
            record = SeqIO.read(ROOT / "tests/fixtures/circular_cross_origin.gb", "genbank")
            assert len(record.features[1].location.parts) == 2
            record.features[1].qualifiers["sg_color"] = ["#27BE89"]
            primer = PrimerEntity("primer-1", "F", str(record.seq[5:25]), 5, 25, 1, "v1")
            export_sgene(record, str(local), design_workspace=DesignWorkspace(primers=(primer,)))
        else:
            doc = import_sgene_document(str(ROOT / "sproutgene/ui/help_assets/examples/rna.sgene"))
            assert doc[0] is None and doc[2].fish_targets
            export_sgene(doc[0], str(local), project=doc[1], design_workspace=doc[2])
        original = local.read_text(encoding="utf-8")
        if turn in (0, 1):
            result.insert(index, original)
        if turn == 0:
            continue
        for batch in range(len(incoming) // 2):
            source = folder / f"{key} 传入 {batch}.sgene"
            source.write_bytes(incoming[batch * 2 + index].encode("utf-8"))
            doc = import_sgene_document(str(source))
            if index == 0:
                assert doc[0].features[1].qualifiers["sg_color"] == ["#27BE89"]
                assert doc[2].primers == (primer,)
            expected = semantic(original)
            edited = turn == 3 or (turn == 2 and batch == 1)
            if edited and index == 0:
                expected["features"][1]["qualifiers"]["label"] = [LABEL]
            if semantic(source.read_bytes()) != expected:
                raise ValueError(f"Incoming content mismatch {key}/{batch}")
            if not edited and index == 0:
                doc[0].features[1].qualifiers["label"] = [LABEL]
                expected["features"][1]["qualifiers"]["label"] = [LABEL]
            target = folder / f"{key} 返回 {batch}.sgene"
            export_sgene(doc[0], str(target), project=doc[1], design_workspace=doc[2])
            raw = target.read_text(encoding="utf-8")
            if semantic(raw) != expected:
                raise ValueError(f"Reopened content mismatch {key}/{batch}")
            if not edited:
                result.append(raw)
            print("Verified", sys.platform, turn, key, batch, "edited" if edited else "original",
                  hashlib.sha256(json.dumps(expected, sort_keys=True).encode()).hexdigest())
    return zlib.compress(json.dumps(result, ensure_ascii=False).encode()).hex()


if __name__ == "__main__":
    tmp = ROOT / ".local/windows/tmp"
    tmp.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=tmp) as folder:
        packet = exchange(int(sys.argv[1]), os.environ.get("TRANSFER", ""), Path(folder))
    with open(os.environ["GITHUB_OUTPUT"], "a", encoding="utf-8") as f:
        f.write(f"packet={packet}\n")
