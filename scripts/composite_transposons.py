#!/usr/bin/env python3
"""
Composite transposons -- CLAUDE.md Stage 3's "two ISs, same family, same
orientation, <30 kb apart, enclosing the core" rule, as a general detector
rather than the two names already hardcoded in --vehicle_ends.

CLASSIFY_CONTEXT's vehicle_class already answers this for ONE named pair
(ISEsa1/ISEsa2, the relBE lineage's own vehicle). This script answers it
for ANY pair: two same-family, same-strand IS calls in mge_hits.tsv, one on
each side of the bait, close enough together to be one structure -- so a
different, not-yet-named composite vehicle shows up instead of silently
going uncounted.

  composite_transposons.py --mge results/mge_hits.tsv \
                            --out results/composite_transposons.tsv

Distance is measured edge to edge in the window's own coordinates
(win_start/win_end), not via offset_from_bait, which only decides which
side of the bait an element is on.
"""
import argparse, csv, os, sys
from collections import defaultdict, Counter


def read_tsv(path):
    with open(path, newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def status(row):
    """INTACT iff ISEsa1/ISEsa2's own 'complete' convention; anything
    partial, a fragment, or clipped at the window edge is DECAYED --
    the window edge case matters because a decaying copy that also runs
    off the extracted window looks identical to a clean truncation
    otherwise."""
    if row.get('cov_class') != 'complete':
        return 'DECAYED'
    if row.get('is_fragment', 'no') == 'yes':
        return 'DECAYED'
    if row.get('clipped_at_window_edge', 'no') not in ('no', '-', ''):
        return 'DECAYED'
    return 'INTACT'


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--mge', required=True, help='results/mge_hits.tsv')
    p.add_argument('--out', required=True)
    p.add_argument('--max-distance', type=int, default=30000,
                   help="CLAUDE.md Stage 3's own '<30 kb apart' rule")
    a = p.parse_args()

    rows = read_tsv(a.mge)
    by_locus = defaultdict(list)
    for r in rows:
        name = (r.get('element') or '').strip()
        if name in ('', '-'):
            continue
        by_locus[r['locus_id']].append(r)

    out_rows = []
    for lid, elems in by_locus.items():
        by_family = defaultdict(list)
        for e in elems:
            by_family[e['family']].append(e)
        for family, members in by_family.items():
            if len(members) < 2:
                continue
            upstream = [m for m in members if int(m['offset_from_bait']) < 0]
            downstream = [m for m in members if int(m['offset_from_bait']) >= 0]
            for u in upstream:
                for d in downstream:
                    if u['strand'] != d['strand']:
                        continue  # same orientation, per the Stage 3 rule
                    dist = int(d['win_start']) - int(u['win_end'])
                    if dist < 0 or dist > a.max_distance:
                        continue
                    us, ds = status(u), status(d)
                    vehicle_status = ('BOTH-INTACT' if us == 'INTACT' and ds == 'INTACT' else
                                       'BOTH-DECAYED' if us == 'DECAYED' and ds == 'DECAYED' else
                                       'ONE-DECAYED')
                    out_rows.append({
                        'locus_id': lid, 'family': family, 'strand': u['strand'],
                        'upstream_element': u['element'], 'upstream_status': us,
                        'upstream_offset': u['offset_from_bait'],
                        'downstream_element': d['element'], 'downstream_status': ds,
                        'downstream_offset': d['offset_from_bait'],
                        'distance_bp': dist, 'vehicle_status': vehicle_status,
                    })

    hdr = ['locus_id', 'family', 'strand',
           'upstream_element', 'upstream_status', 'upstream_offset',
           'downstream_element', 'downstream_status', 'downstream_offset',
           'distance_bp', 'vehicle_status']
    os.makedirs(os.path.dirname(a.out) or '.', exist_ok=True)
    with open(a.out, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=hdr, delimiter='\t')
        w.writeheader()
        for r in out_rows:
            w.writerow(r)

    n_loci = len({r['locus_id'] for r in out_rows})
    print(f'{len(out_rows)} composite-transposon candidate(s) across {n_loci} loci -> {a.out}')
    if out_rows:
        fam_counts = Counter((r['family'], r['upstream_element'], r['downstream_element'])
                             for r in out_rows)
        print('  by family/pair:')
        for (fam, u, d), n in fam_counts.most_common():
            print(f'    {fam}: {u} .. {d}  x{n}')
        vs_counts = Counter(r['vehicle_status'] for r in out_rows)
        print('  by vehicle_status:', dict(vs_counts))


if __name__ == '__main__':
    main()
