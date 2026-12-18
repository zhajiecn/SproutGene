"""LLM 模块修复回归测试"""

import pytest
from Bio import SeqIO

from sproutgene.llm.engine import LLMEngine
from sproutgene.llm.executor import execute_plan
from sproutgene.llm.validator import validate_plan


class TestParseResponse:
    def test_non_dict_raises(self):
        e = LLMEngine("ollama")
        with pytest.raises(ValueError):
            e._parse_response('["not", "a", "dict"]')
        with pytest.raises(ValueError):
            e._parse_response('"just a string"')

    def test_valid_json(self):
        e = LLMEngine("ollama")
        plan = e._parse_response('{"method": "gibson_assembly"}')
        assert plan["method"] == "gibson_assembly"


class TestValidatePlan:
    @staticmethod
    def _ctx():
        return {"enzymes_summary": "BamHI: 23\nEcoRI: 221"}

    def test_unknown_enzyme_invalid(self):
        plan = {
            "method": "restriction_ligation",
            "enzymes": ["Nope"],
            "insert": {"gene": "X", "estimated_length": 100},
        }
        status, issues = validate_plan(plan, self._ctx())
        assert status == "invalid"
        assert any("Nope" in i for i in issues)

    def test_missing_length_invalid(self):
        plan = {
            "method": "restriction_ligation",
            "enzymes": ["BamHI"],
            "insert": {"gene": "X"},
        }
        status, _ = validate_plan(plan, self._ctx())
        assert status == "invalid"

    def test_unknown_method_invalid_and_does_not_mutate_plan(self):
        plan = {
            "method": "weird",
            "enzymes": ["BamHI"],
            "insert": {"gene": "X", "estimated_length": 100},
        }
        status, issues = validate_plan(plan, self._ctx())
        assert status == "invalid"
        assert any("weird" in i for i in issues)
        assert plan["method"] == "weird"

    def test_valid_plan(self):
        plan = {
            "method": "restriction_ligation",
            "enzymes": ["BamHI"],
            "insert": {"gene": "X", "estimated_length": 100, "sequence": "ATG" * 33},
        }
        status, issues = validate_plan(plan, self._ctx())
        assert status == "valid"
        assert issues == []


class TestExecutePlan:
    def test_zero_based_display(self):
        rec = SeqIO.read("test_plasmid.gb", "genbank")
        plan = {
            "method": "restriction_ligation",
            "enzymes": ["EcoRI"],
            "insert": {"gene": "X", "estimated_length": 100},
            "vector": "p",
        }
        res = execute_plan(plan, rec, [("EcoRI", [220])])
        assert res["success"] is True
        assert "EcoRI: 220" in res["message"]
        assert "EcoRI: 221" not in res["message"]
        assert res.get("estimate_only") is True

    def test_linear_topology_does_not_crash(self):
        from Bio.Seq import Seq
        from Bio.SeqRecord import SeqRecord
        rec = SeqRecord(
            Seq("A" * 100), id="x",
            annotations={"topology": "linear"},
        )
        plan = {
            "method": "restriction_ligation",
            "enzymes": ["EcoRI"],
            "insert": {"gene": "X", "estimated_length": 10},
        }
        res = execute_plan(plan, rec, [("EcoRI", [5])])
        assert res["success"] is True
