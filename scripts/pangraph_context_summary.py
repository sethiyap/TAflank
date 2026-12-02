#!/usr/bin/env python3
"""
One row per UNIQUE context (a pangraph_groups.tsv group), numbered, plus a
two-sheet Excel workbook listing every locus in each context -- built from
pangraph's blocks.

  pangraph_context_summary.py --graph results/pangraph/graph.json \
                               --groups results/pangraph_groups.tsv \
                               --pairwise results/pangraph_pairwise.tsv \
                               --context results/context.tsv \
                               --outdir figures --out-xlsx results/pangraph_context_summary.xlsx

Medoid-representative logic: the member whose worst-case shared_frac to the
rest of its group is largest is drawn as that context's one representative
row.

Row order: cluster_order() (seq_blocks.py) on each context's medoid, using
the same pairwise shared_up_bp/shared_down_bp that decides the blocks'
colours -- "similar" means "the block colours line up", not a gene/IS
architecture axis, so contexts whose medoids actually share sequence (e.g.
CP028197/MF344582 at shared_frac 0.60, despite one being VEHICLE-INTACT and
the other VEHICLE-DECAYED) end up adjacent rather than separated by vehicle
class. The context NUMBER stays size-ranked regardless (it is each
context's stable identity, used in the xlsx), so numbers will not always
run in sequence top to bottom.
"""
import argparse, os, sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fetch_metadata import short_organism  # noqa: E402
from seq_blocks import cluster_order, colour_for, CORE_COLOUR, \
    PRIVATE_COLOUR, read_tsv, savefig_capped, cap_fig_dpi  # noqa: E402
from pangraph_blocks import load_graph, locus_walk, core_range, \
    build_blocks_from_walk  # noqa: E402


def medoid(members, pairs):
    """Same rule as context_summary.py's: the member whose worst (minimum)
    shared_frac to any other member in the group is the LARGEST."""
    if len(members) == 1:
        return members[0]
    best, best_score = None, -1.0
    for m in sorted(members):
        worst = min(pairs.get(tuple(sorted((m, o))), 0.0)
                   for o in members if o != m)
        if worst > best_score:
            best, best_score = m, worst
    return best


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--graph', required=True)
    p.add_argument('--groups', required=True,
                   help='results/pangraph_groups.tsv (groups.py '
                        '--pairwise pangraph_pairwise.tsv)')
    p.add_argument('--pairwise', required=True,
                   help='results/pangraph_pairwise.tsv (pangraph_blocks.py)')
    p.add_argument('--context', default='')
    p.add_argument('--summary', default='',
                   help='results/summary.tsv (collate.py) -- adds '
                        'plasmidfinder_replicons to the Loci sheet')
    p.add_argument('--replicons', default='',
                   help='results/replicons.tsv (collate.py) -- the raw '
                        'per-hit PlasmidFinder rows, appended to the Loci '
                        'sheet as one joined plasmidfinder_detail column '
                        '(a locus can carry >1 hit, e.g. CP006642 has 3)')
    p.add_argument('--outdir', default='figures')
    p.add_argument('--out-xlsx', required=True)
    p.add_argument('--flank', type=int, default=20000,
                   help='x-axis scale/ticks only, see pangraph_blocks.py')
    p.add_argument('--row-scale', type=float, default=0.5,
                   help='row HEIGHT multiplier, see context_summary.py\'s '
                        'own --row-scale for the full explanation')
    p.add_argument('--bait-name', default='relB+relE',
                   help='figure text only (title/axis/anchor annotation) -- '
                        'never affects any table or offset')
    a = p.parse_args()

    graph = load_graph(a.graph)
    walks, flank_up = locus_walk(graph)
    loci = sorted(walks)
    if not loci:
        sys.exit(f'no paths in {a.graph}')

    block_members = defaultdict(set)
    for lid, entries in walks.items():
        for bid, _, _, _ in entries:
            block_members[bid].add(lid)
    block_members = {k: frozenset(v) for k, v in block_members.items()}

    core_lo, core_hi = core_range(walks)
    blocks_up, blocks_down = build_blocks_from_walk(
        walks, block_members, core_lo, core_hi)

    groups_rows = read_tsv(a.groups)
    if not groups_rows:
        sys.exit(f'no rows in {a.groups}')
    # Key contexts by their ACTUAL member set, not group_id -- see
    # context_summary.py's identical comment: every singleton shares the
    # literal group_id 'SINGLETON'.
    by_members = {}
    group_meta = {}
    for r in groups_rows:
        key = frozenset(r['group_members'].split(','))
        by_members[key] = sorted(key)
        group_meta[key] = r

    pairwise_rows = read_tsv(a.pairwise)
    shared_frac = {(r['locus_a'], r['locus_b']): float(r['shared_frac'])
                  for r in pairwise_rows}
    mutual = {}
    for r in pairwise_rows:
        la, lb = r['locus_a'], r['locus_b']
        mutual[(min(la, lb), max(la, lb))] = {
            'up': float(r['shared_up_bp']), 'down': float(r['shared_down_bp'])}

    ctx = {}
    if a.context and os.path.exists(a.context):
        ctx = {r['locus_id']: r for r in read_tsv(a.context)}
    summary = {}
    if a.summary and os.path.exists(a.summary):
        summary = {r['locus_id']: r for r in read_tsv(a.summary)}
    # keyed by ACCESSION, not locus_id -- replicons.tsv is typed on the
    # whole parent replicon (CLAUDE.md note 1), one row per PlasmidFinder
    # hit, so a locus with >1 hit (e.g. CP006642: IncFIB(K)/IncN/IncX1) is
    # several rows here, joined into one cell per locus below.
    replicons_by_acc = defaultdict(list)
    if a.replicons and os.path.exists(a.replicons):
        for r in read_tsv(a.replicons):
            # labelled field=value, not a bare colon-joined tuple -- a reader
            # of the sheet should not have to hold the column order in mind
            # to know which number is identity vs. coverage vs. length.
            replicons_by_acc[r['accession']].append(
                f"replicon={r['replicon']} identity%={r['pident']} "
                f"coverage%={r['qcovs']} length={r['length']}bp "
                f"pos={r['start']}-{r['end']} strand={r['strand']}")

    def org_of(l):
        return short_organism(ctx.get(l, {}).get('organism', '') if ctx else '')

    keys = sorted(by_members, key=lambda k: (-len(by_members[k]), by_members[k]))
    contexts = []
    for i, key in enumerate(keys, 1):
        members = by_members[key]
        rep = medoid(members, shared_frac)
        contexts.append({
            'number': i, 'members': members, 'rep': rep,
            'colour': group_meta[key]['group_colour'],
            'weakest': group_meta[key].get('weakest_internal_pair', '1.000'),
        })

    # Context NUMBER (above) stays size-ranked -- it is each context's
    # identity, referenced in the xlsx and across runs, and is unaffected by
    # which figure (all/shared/singletons, below) a context ends up drawn
    # in. Figure ROW ORDER is a separate, per-figure concern computed inside
    # render_contexts() -- see its own comment.

    # ---------------- Excel workbook ----------------
    import openpyxl
    from openpyxl.styles import Font, PatternFill
    from openpyxl.utils import get_column_letter

    wb = openpyxl.Workbook()
    ws1 = wb.active
    ws1.title = 'Contexts'
    hdr1 = ['context_number', 'n_loci', 'representative_locus',
           'representative_accession', 'representative_organism',
           'weakest_internal_shared_frac', 'members']
    ws1.append(hdr1)
    for c in ws1[1]:
        c.font = Font(bold=True)
    for c in contexts:
        ws1.append([
            c['number'], len(c['members']), c['rep'],
            c['rep'].split('__')[0], org_of(c['rep']),
            c['weakest'], ', '.join(m.split('__')[0] for m in c['members']),
        ])
        ws1.cell(row=ws1.max_row, column=1).fill = PatternFill(
            'solid', fgColor=c['colour'].lstrip('#'))
    for i, w in enumerate((14, 8, 34, 14, 22, 16, 50), 1):
        ws1.column_dimensions[get_column_letter(i)].width = w

    ws2 = wb.create_sheet('Loci')
    ctx_hdr = ['accession', 'organism', 'genus', 'replicon_type',
              'vehicle_class', 'core_class', 'cargo_families', 'n_is',
              'plasmidfinder_replicons', 'plasmidfinder_detail']
    ws2.append(['context_number', 'is_representative', 'locus_id'] + ctx_hdr)
    for c in ws2[1]:
        c.font = Font(bold=True)
    loci_to_ctx = {m: c for c in contexts for m in c['members']}
    for l in loci:
        c = loci_to_ctx.get(l)
        # plasmidfinder_replicons comes from summary.tsv (collate.py), not
        # context.tsv -- merged here so ctx_hdr can list both by name.
        # plasmidfinder_detail is keyed by accession, not locus_id, since
        # replicons.tsv is typed on the whole parent replicon.
        acc = l.split('__')[0]
        row = {**ctx.get(l, {}), **summary.get(l, {}),
              'plasmidfinder_detail': '; '.join(replicons_by_acc.get(acc, []))}
        ws2.append([
            c['number'] if c else '', 'yes' if c and c['rep'] == l else 'no', l,
        ] + [row.get(k, '') for k in ctx_hdr])
        if c:
            ws2.cell(row=ws2.max_row, column=1).fill = PatternFill(
                'solid', fgColor=c['colour'].lstrip('#'))
    for i, w in enumerate((14, 15, 34, 12, 34, 14, 14, 14, 24, 6, 28, 70), 1):
        ws2.column_dimensions[get_column_letter(i)].width = w
    ws2.freeze_panes = 'A2'
    ws1.freeze_panes = 'A2'

    os.makedirs(os.path.dirname(a.out_xlsx) or '.', exist_ok=True)
    wb.save(a.out_xlsx)
    print(f'{len(contexts)} contexts ({len(loci)} loci) -> {a.out_xlsx}')

    # ---------------- figure: one row per context ----------------
    # Split into three views: everything (unchanged filename, for anyone
    # already pointing at it), contexts SHARED by >=2 loci (the comparable,
    # interesting ones -- usually a small fraction and the one worth
    # reading closely), and SINGLETONS (private to exactly one locus --
    # bulk, lower-priority, but kept as its own complete reference rather
    # than dropped). Splitting this way, rather than paginating by count
    # like colour_blocks.py's main figure, is possible here because context
    # rows are already far fewer than loci (each context can represent many
    # loci), so the "shared" figure alone is usually short enough to read.
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    # See context_summary.py's identical lines for why label_fontsize must
    # scale alongside PITCH/H rather than staying fixed.
    PITCH, H = 1.0 * a.row_scale, 0.94 * a.row_scale
    label_fontsize = 7.2 * (0.5 + 0.5 * a.row_scale)

    def render_contexts(ctx_subset, out_stem, kind_label):
        # Figure ROW ORDER (independent of context NUMBER, which stays
        # size-ranked across the whole run): cluster_order() on each
        # context's medoid, using the same shared-bp data that decides the
        # blocks' own colours -- "similar" here means "shares sequence
        # with", the thing the figure is actually showing, not a gene/IS
        # architecture that colour_blocks.py's own figure reads for.
        # Recomputed per subset so each figure's own rows cluster among
        # themselves, not inherit gaps from contexts excluded from it.
        n_loci_subset = sum(len(c['members']) for c in ctx_subset)
        rep_to_ctx = {c['rep']: c for c in ctx_subset}
        draw_order = cluster_order(list(rep_to_ctx), mutual, a.flank)
        contexts_drawn = [rep_to_ctx[rep] for rep in draw_order]

        fig_h = PITCH * len(ctx_subset) + 2.2
        fig, ax = plt.subplots(figsize=(14, fig_h))
        cap_fig_dpi(fig)

        label_rows = []   # (y, text object, swatch colour) -- swatch is
                           # placed AFTER the text is rendered and measured,
                           # see below
        for i, c in enumerate(contexts_drawn):
            y = (len(ctx_subset) - 1 - i) * PITCH
            rep = c['rep']
            for side, bl in (('up', blocks_up[rep]), ('down', blocks_down[rep])):
                for d0, d1, mem in bl:
                    x0 = -d1 if side == 'up' else d0
                    x1 = -d0 if side == 'up' else d1
                    if x1 <= x0:
                        continue
                    fc, _ = colour_for(mem)
                    ax.add_patch(Rectangle((x0, y - H / 2), x1 - x0, H,
                                           facecolor=fc, edgecolor='white',
                                           lw=0.4, zorder=2))
            ax.add_patch(Rectangle((core_lo, y - H / 2), core_hi - core_lo, H,
                                   facecolor=CORE_COLOUR, edgecolor='white',
                                   lw=0.5, zorder=3))
            acc = rep.split('__')[0]
            n = len(c['members'])
            MAX_SHOWN = 10
            accs = [m.split('__')[0] for m in c['members']]
            shown = [f'{x}*' if n > 1 and x == acc else x for x in accs[:MAX_SHOWN]]
            mem_str = ', '.join(shown)
            if len(accs) > MAX_SHOWN:
                mem_str += f', +{len(accs) - MAX_SHOWN} more'
            # Right-anchored just left of the plotted data, so the text grows
            # LEFTWARD and can never collide with the arrows/blocks to its right
            # regardless of how long the member list is -- the same convention
            # colour_blocks.py/pangraph_annotated.py use for their row labels.
            # The swatch (below) is placed by MEASURING this text's rendered
            # width, not a fixed data-unit offset guess, which is what put the
            # swatch on top of the text itself in an earlier version of this
            # figure.
            label_obj = ax.text(-a.flank * 1.02, y,
                    f"Context {c['number']:02d}  (n={n})\n{mem_str}",
                    ha='right', va='center', fontsize=label_fontsize,
                    linespacing=1.3)
            label_rows.append((y, label_obj, c['colour']))

        ax.annotate(f'{a.bait_name}\n(the anchor)',
                   ((core_lo + core_hi) / 2, (len(ctx_subset) - 1) * PITCH + 0.75),
                   ha='center', va='bottom', fontsize=8, fontweight='bold',
                   color='#b5620a',
                   arrowprops=dict(arrowstyle='-', lw=0.8, color='#b5620a'),
                   xytext=((core_lo + core_hi) / 2, (len(ctx_subset) - 1) * PITCH + 1.3))
        ax.axvline(0, color='#999999', lw=0.6, ls=':', zorder=1)
        ax.set_xlim(-a.flank * 1.32, a.flank * 1.12)
        ax.set_ylim(-0.8, (len(ctx_subset) - 1) * PITCH + 1.9)

        # Context-group swatch, placed a MEASURED gap to the left of each
        # label's own rendered width -- see the comment where label_obj is
        # created above.
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        for y, label_obj, colour in label_rows:
            bbox = label_obj.get_window_extent(renderer=renderer)
            y_px = ax.transData.transform((0, y))[1]
            inv = ax.transData.inverted()
            (x_right, _) = inv.transform((bbox.x0 - 6, y_px))   # 6 px gap
            x_left = x_right - a.flank * 0.045                  # fixed swatch width
            ax.add_patch(Rectangle((x_left, y - 0.26 * a.row_scale),
                                   x_right - x_left, 0.52 * a.row_scale,
                                   facecolor=colour, edgecolor='black',
                                   lw=0.5, clip_on=False))

        step = 5000
        ticks = list(range(-a.flank, a.flank + 1, step))
        ax.set_xticks(ticks)
        ax.set_xticklabels([f'{v/1000:+.0f} kb' if v else '0' for v in ticks],
                           fontsize=8)
        ax.set_yticks([])
        for sp in ('top', 'right', 'left'):
            ax.spines[sp].set_visible(False)
        ax.set_xlabel(f'distance from {a.bait_name} start (bp)', fontsize=9)
        ax.set_title(
            f'{len(ctx_subset)} {kind_label} contexts summarising '
            f'{n_loci_subset} loci (pangraph)\n'
            'one row = one context, drawn from its medoid (most-typical) '
            f'member; see {os.path.basename(a.out_xlsx)} for every locus '
            'in each context\n'
            'block colour = pangraph sequence identity (same colour = same set '
            'of loci sharing that exact block); pale pink = private to this '
            'context; left-edge swatch = context-group colour\n'
            'row order = shared sequence (same signal as the block colours) -- '
            'contexts with numbers out of sequence sit next to the one they '
            'share the most DNA with, not ranked by size top to bottom',
            fontsize=10, pad=16)

        legend_items = [
            ('sequence: shared (colour = which loci share it)',
             dict(facecolor='#6baed6')),
            ('sequence: private (unique to this context)',
             dict(facecolor=PRIVATE_COLOUR)),
            (f'sequence: core ({a.bait_name})', dict(facecolor=CORE_COLOUR)),
            ('left-edge swatch = context group (pangraph_groups.tsv), '
             'not a sequence block', dict(facecolor='#999999')),
        ]
        for i, (label, spec) in enumerate(legend_items):
            yy = -1.4 - i * 0.4
            xx = -a.flank * 1.30
            ax.add_patch(Rectangle((xx, yy - 0.12), a.flank * 0.04, 0.24,
                                   edgecolor='black', lw=0.4, clip_on=False,
                                   **spec))
            ax.text(xx + a.flank * 0.06, yy, label, fontsize=6.5, va='center',
                   clip_on=False)

        os.makedirs(a.outdir, exist_ok=True)
        savefig_capped(fig, os.path.join(a.outdir, f'{out_stem}.png'),
                      dpi=200, bbox_inches='tight')
        savefig_capped(fig, os.path.join(a.outdir, f'{out_stem}.svg'),
                      bbox_inches='tight')
        plt.close(fig)
        print(f'-> {a.outdir}/{out_stem}.png  .svg  '
             f'({len(ctx_subset)} contexts, {n_loci_subset} loci)')

    shared_contexts = [c for c in contexts if len(c['members']) >= 2]
    singleton_contexts = [c for c in contexts if len(c['members']) == 1]
    render_contexts(contexts, 'pangraph_context_summary', 'unique')
    if shared_contexts:
        render_contexts(shared_contexts, 'pangraph_context_summary_shared',
                        'shared (>=2 loci)')
    if singleton_contexts:
        render_contexts(singleton_contexts,
                        'pangraph_context_summary_singletons',
                        'singleton (1 locus each)')


if __name__ == '__main__':
    main()
