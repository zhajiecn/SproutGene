"""Original application-side codecs for documented Primer3 text records."""
from __future__ import annotations

from dataclasses import dataclass
from math import isfinite
import re
import uuid

from sproutgene.core.primer3_engine import Primer3EngineError, Primer3IncompleteError


def serialize_record(values: dict) -> str:
    lines = []
    for key, value in values.items():
        if not re.fullmatch(r"[A-Z][A-Z0-9_]*", key):
            raise ValueError("无效文本协议字段")
        if isinstance(value, float):
            if not isfinite(value):
                raise ValueError("计算参数必须为有限数")
            value = format(value, ".17g")
        value = str(value)
        if any(c in value for c in "\r\n\x00"):
            raise ValueError("协议值不能包含换行或空字符")
        lines.append(f"{key}={value}")
    return "\n".join([*lines, "=", ""])


def parse_record(output: str) -> dict[str, str]:
    fields = {}
    terminated = False
    for line in output.splitlines():
        if not line:
            continue
        if terminated:
            raise Primer3IncompleteError("结果不完整：引擎返回额外／重复记录")
        if line == "=":
            terminated = True
            continue
        if "=" not in line:
            raise Primer3IncompleteError("结果不完整：引擎输出不是键值记录")
        key, value = line.split("=", 1)
        if not re.fullmatch(r"[A-Z][A-Z0-9_]*", key) or key in fields or "\x00" in value:
            raise Primer3IncompleteError("结果不完整：引擎输出字段无效／重复")
        fields[key] = value
    if not terminated or not fields:
        raise Primer3IncompleteError("结果不完整：引擎输出未完整终止")
    return fields


def finite_number(fields: dict, key: str) -> float:
    try:
        value = float(fields[key])
        if not isfinite(value):
            raise ValueError("non-finite")
        return value
    except (KeyError, ValueError, TypeError) as exc:
        raise Primer3IncompleteError(f"结果不完整：无效数值 {key}") from exc


def integer(fields: dict, key: str) -> int:
    try:
        value = fields[key]
        if not re.fullmatch(r"-?\d+", value):
            raise ValueError("not integer")
        return int(value)
    except (KeyError, ValueError, TypeError) as exc:
        raise Primer3IncompleteError(f"结果不完整：无效整数 {key}") from exc


def normalize_template(template: str) -> str:
    if not isinstance(template, str):
        raise TypeError("模板必须为 DNA 字符串")
    normalized = "".join(template.split()).upper()
    if not normalized or set(normalized) - set("ACGTNRYWSKMBDHV"):
        raise ValueError("模板必须为 DNA 序列，不能含协议／非 DNA 字符")
    if len(normalized) > 1_048_576:
        raise Primer3IncompleteError("结果不完整：模板超过 1,048,576 nt 的资源上限")
    return normalized


@dataclass(frozen=True)
class DesignRequest:
    template: str
    profile: str
    global_arguments: tuple[tuple[str, object], ...]
    request_id: str

    @property
    def parameters(self) -> dict:
        return dict(self.global_arguments)


def build_design_request(
    template: str, *, profile="gui", product_min=100, product_max=500, num_return=3,
    tm_min=55.0, tm_opt=60.0, tm_max=65.0, gc_min=40.0, gc_max=65.0,
    primer_opt_size=20, target=None,
) -> DesignRequest:
    template = normalize_template(template)
    if profile not in {"gui", "sdk"}:
        raise ValueError("未知引物设计配置")
    for name, value in (("product_min", product_min), ("product_max", product_max),
                        ("num_return", num_return), ("primer_opt_size", primer_opt_size)):
        if type(value) is not int or value <= 0:
            raise ValueError(f"{name} 必须为正整数")
    if product_min > product_max or num_return > 1000:
        raise ValueError("产物范围无效或候选数量超过 1000")
    for value in (tm_min, tm_opt, tm_max, gc_min, gc_max):
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not isfinite(value):
            raise ValueError("Tm 和 GC 参数必须为有限数")
    if not tm_min <= tm_opt <= tm_max or not 0 <= gc_min <= gc_max <= 100:
        raise ValueError("Tm 或 GC 范围无效")
    minimum, maximum = ((18, 25) if profile == "gui"
                        else (max(15, primer_opt_size - 2), min(30, primer_opt_size + 5)))
    if not minimum <= primer_opt_size <= maximum:
        raise ValueError("最优引物长度不在允许范围内")
    args = {
        "PRIMER_TASK": "generic", "PRIMER_FIRST_BASE_INDEX": 0,
        "PRIMER_OPT_SIZE": primer_opt_size, "PRIMER_MIN_SIZE": minimum,
        "PRIMER_MAX_SIZE": maximum, "PRIMER_MIN_TM": float(tm_min),
        "PRIMER_OPT_TM": float(tm_opt), "PRIMER_MAX_TM": float(tm_max),
        "PRIMER_MIN_GC": float(gc_min), "PRIMER_MAX_GC": float(gc_max),
        "PRIMER_PRODUCT_SIZE_RANGE": f"{product_min}-{product_max}",
        "PRIMER_NUM_RETURN": num_return,
        "PRIMER_TM_FORMULA": 1, "PRIMER_SALT_CORRECTIONS": 1,
        "PRIMER_SALT_MONOVALENT": 50.0, "PRIMER_SALT_DIVALENT": 1.5,
        "PRIMER_DNTP_CONC": 0.6, "PRIMER_DNA_CONC": 50.0,
        "PRIMER_DMSO_CONC": 0.0, "PRIMER_DMSO_FACTOR": 0.6,
        "PRIMER_FORMAMIDE_CONC": 0.0,
        "PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT": 1,
        "PRIMER_THERMODYNAMIC_TEMPLATE_ALIGNMENT": 0,
        "PRIMER_EXPLAIN_FLAG": 1,
    }
    if target is not None:
        start, length = target
        if (type(start) is not int or type(length) is not int or length <= 0
                or start < minimum or len(template) - start - length < minimum):
            raise ValueError("选区两侧均需完整容纳一条引物")
        end = start + length
        low, high = max(product_min, length + 2 * minimum), min(len(template), product_max)
        if low > high:
            raise ValueError("产物范围与选区和可用侧翼长度不相容")
        args.update(SEQUENCE_TARGET=f"{start},{length}",
                    SEQUENCE_PRIMER_PAIR_OK_REGION_LIST=f"0,{start},{end},{len(template)-end}",
                    PRIMER_PRODUCT_SIZE_RANGE=f"{low}-{high}")
    return DesignRequest(template, profile, tuple(args.items()), uuid.uuid4().hex)


_COMPLEMENT = str.maketrans("ACGTNRYWSKMBDHV", "TGCANYRWSMKVHDB")


def parse_design(output: str, request: DesignRequest) -> dict:
    fields = parse_record(output)
    if fields.get("SEQUENCE_ID") != request.request_id:
        raise Primer3IncompleteError("结果不完整：引擎结果不属于本次请求")
    if fields.get("PRIMER_ERROR"):
        raise Primer3EngineError("Primer3 参数／模板错误: " + fields["PRIMER_ERROR"][:2000])
    count = integer(fields, "PRIMER_PAIR_NUM_RETURNED")
    if not 0 <= count <= request.parameters["PRIMER_NUM_RETURN"]:
        raise Primer3IncompleteError("结果不完整：候选数量不符合请求")
    result = dict(fields)
    for key in ("PRIMER_PAIR_NUM_RETURNED", "PRIMER_LEFT_NUM_RETURNED", "PRIMER_RIGHT_NUM_RETURNED"):
        result[key] = integer(fields, key)
    for index in range(count):
        starts = {}
        for side in ("LEFT", "RIGHT"):
            prefix = f"PRIMER_{side}_{index}"
            try:
                coordinate = fields[prefix].split(",")
                if len(coordinate) != 2 or any(not re.fullmatch(r"\d+", x) for x in coordinate):
                    raise ValueError("coordinate")
                position, length = map(int, coordinate)
                sequence = fields[prefix + "_SEQUENCE"]
                if length != len(sequence) or not sequence or set(sequence) - set("ACGT"):
                    raise ValueError("sequence")
                start = position if side == "LEFT" else position - length + 1
                end = start + length
                if not 0 <= start < end <= len(request.template):
                    raise ValueError("bounds")
                expected = request.template[start:end]
                if side == "RIGHT":
                    expected = expected.translate(_COMPLEMENT)[::-1]
                if sequence != expected:
                    raise ValueError("binding")
                starts[side] = position
                result[prefix] = [position, length]
                for suffix in ("_TM", "_GC_PERCENT"):
                    result[prefix + suffix] = finite_number(fields, prefix + suffix)
                if not 0 <= result[prefix + "_GC_PERCENT"] <= 100:
                    raise ValueError("GC")
            except (KeyError, ValueError, TypeError) as exc:
                raise Primer3IncompleteError(f"结果不完整：候选 {index + 1} 的序列／坐标不一致") from exc
        size_key = f"PRIMER_PAIR_{index}_PRODUCT_SIZE"
        result[size_key] = integer(fields, size_key)
        if result[size_key] != starts["RIGHT"] - starts["LEFT"] + 1:
            raise Primer3IncompleteError("结果不完整：产物长度与引物坐标不符")
        if "SEQUENCE_TARGET" in request.parameters:
            begin, length = map(int, request.parameters["SEQUENCE_TARGET"].split(","))
            low, high = map(int, request.parameters["PRIMER_PRODUCT_SIZE_RANGE"].split("-"))
            f, fl = result[f"PRIMER_LEFT_{index}"]
            last, rl = result[f"PRIMER_RIGHT_{index}"]
            if f + fl > begin or last - rl + 1 < begin + length or not low <= result[size_key] <= high:
                raise Primer3IncompleteError("候选不满足选区外侧或产物长度要求")
        penalty = f"PRIMER_PAIR_{index}_PENALTY"
        result[penalty] = finite_number(fields, penalty)
    return result
