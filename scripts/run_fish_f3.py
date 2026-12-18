#!/usr/bin/env python3
"""Select a reproducible FISH probe set from F1 plus provenance-bound F2 reports."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sproutgene.core.fish_selection import SelectionRules, select_probe_set


def threshold(value):
    if value == 'off':
        return None
    try:
        number = int(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError('阈值必须为正整数或 off') from exc
    if number < 1:
        raise argparse.ArgumentTypeError('阈值必须为正整数或 off')
    return number


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('f1_report', type=Path)
    parser.add_argument('--f2', type=Path, action='append', default=[])
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--target-count', type=int, default=48)
    parser.add_argument('--minimum-count', type=int, default=24)
    parser.add_argument('--min-gap', type=int, default=2)
    parser.add_argument('--lock', action='append', default=[])
    parser.add_argument('--exclude', action='append', default=[])
    parser.add_argument('--tm-mode', choices=['disabled', 'reference_only'], default='disabled')
    parser.add_argument('--max-shared-offtarget-probes', type=int)
    parser.add_argument('--pair-reject-at-nt', type=threshold, default=8)
    parser.add_argument('--self-reject-at-nt', type=threshold, default=8)
    parser.add_argument('--hairpin-reject-at-nt', type=threshold, default=6)
    args = parser.parse_args(argv)
    rules = SelectionRules(target_count=args.target_count, minimum_count=args.minimum_count,
                           min_gap_nt=args.min_gap, locked_ids=tuple(args.lock), excluded_ids=tuple(args.exclude),
                           tm_mode=args.tm_mode, max_shared_offtarget_probes=args.max_shared_offtarget_probes,
                           pair_reject_at_nt=args.pair_reject_at_nt, self_reject_at_nt=args.self_reject_at_nt,
                           hairpin_reject_at_nt=args.hairpin_reject_at_nt)
    result = select_probe_set(json.loads(args.f1_report.read_text()),
                              [json.loads(path.read_text()) for path in args.f2], rules)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result.to_dict(), ensure_ascii=False, indent=2, sort_keys=True,
                                      allow_nan=False) + '\n')
    print(json.dumps({'result_id': result.result_id, 'selection_status': result.selection_status,
                      'design_status': result.status, 'count': len(result.selected_ids),
                      'shortfall': result.metrics['shortfall'], 'output': str(args.output)}, ensure_ascii=False))
    return 0 if result.selection_status == 'complete' else 2


if __name__ == '__main__':
    raise SystemExit(main())
