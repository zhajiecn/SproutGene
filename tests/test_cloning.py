"""测试 Gibson Assembly 和克隆模拟"""

import pytest
from pydna.dseqrecord import Dseqrecord
from pydna.assembly2 import Assembly, assemble


class TestGibsonAssembly:
    """Gibson Assembly 模拟测试"""

    def test_basic_assembly(self):
        """基本 Gibson 组装：环状载体 + 线性插入 → 环状产物"""
        A = "TTAAGAAGGAGATATACCGGATCC"  # 左同源臂
        B = "ACCTCGAGTAATGAGTTAACTTAAG"  # 右同源臂

        vector = Dseqrecord(A + B, name="vector", circular=True)
        insert = Dseqrecord(A + "T" * 200 + B, name="insert", circular=False)

        asm = Assembly([vector, insert], limit=15)
        products = asm.get_circular_assemblies()

        assert len(products) > 0, "应至少有一个环状产物"

    def test_assembly_product_circular(self):
        """产物应为环状"""
        A = "TTAAGAAGGAGATATACCGGATCC"
        B = "ACCTCGAGTAATGAGTTAACTTAAG"

        vector = Dseqrecord(A + B, name="vector", circular=True)
        insert = Dseqrecord(A + "T" * 200 + B, name="insert", circular=False)

        asm = Assembly([vector, insert], limit=15)
        products = asm.get_circular_assemblies()
        product = assemble([vector, insert], products[0])

        assert product.circular is True

    def test_assembly_product_length(self):
        """产物长度应等于预期"""
        A = "TTAAGAAGGAGATATACCGGATCC"
        B = "ACCTCGAGTAATGAGTTAACTTAAG"

        vector = Dseqrecord(A + B, name="vector", circular=True)
        insert = Dseqrecord(A + "T" * 200 + B, name="insert", circular=False)

        asm = Assembly([vector, insert], limit=15)
        products = asm.get_circular_assemblies()
        product = assemble([vector, insert], products[0])

        # 产物 = 载体 + 插入 - 重叠区域 = 49 + 249 - 49 = 249
        expected = len(insert)
        assert len(product) == expected

    def test_no_overlap_no_assembly(self):
        """无重叠时不应产生产物"""
        vector = Dseqrecord("A" * 100, name="vec", circular=True)
        insert = Dseqrecord("T" * 100, name="ins", circular=False)

        asm = Assembly([vector, insert], limit=15)
        products = asm.get_circular_assemblies()

        assert len(products) == 0

    def test_linear_fragments(self):
        """两个线性片段应能通过重叠组装"""
        overlap = "GATCGATCTAGCTAGCTAGCA"  # 22 bp 唯一序列
        other = "ACGTACGTACGTACGTACGTAC"   # 22 bp 唯一序列
        frag1 = Dseqrecord(overlap + other, name="f1", circular=False)
        frag2 = Dseqrecord(other + overlap, name="f2", circular=False)

        asm = Assembly([frag1, frag2], limit=20)
        products = asm.get_circular_assemblies()

        assert len(products) > 0


class TestDseqrecordBasics:
    """pydna Dseqrecord 基础操作"""

    def test_create_linear(self):
        """创建线性序列"""
        rec = Dseqrecord("ATGC", name="test", circular=False)
        assert len(rec) == 4
        assert rec.circular is False

    def test_create_circular(self):
        """创建环状序列"""
        rec = Dseqrecord("ATGC", name="test", circular=True)
        assert rec.circular is True

    def test_sequence_case(self):
        """Dseqrecord 保留序列的原始大小写"""
        rec = Dseqrecord("ATGC")
        assert str(rec.seq) == "ATGC"
