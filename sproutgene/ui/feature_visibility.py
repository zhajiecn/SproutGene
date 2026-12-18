"""Shared feature-type display rules; biological annotations remain intact."""


def feature_type_name(feature) -> str:
    return getattr(feature, "type", "") or "（未指定类型）"


def normalize_hidden_types(values) -> frozenset[str]:
    if not isinstance(values, (list, tuple, set, frozenset)):
        return frozenset()
    return frozenset(value for value in values if isinstance(value, str) and value)
