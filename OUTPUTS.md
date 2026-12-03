# What every TAflank output means

One page per table. For each one: what it is, one row of real output, and what
every column holds. Everything here was read off an actual run of the 16
records, not written from the schema.

Read any table with column names rather than numbers:

```bash
python3 scripts/tsvcols.py <file>                      # list its columns
python3 scripts/tsvcols.py <file> <column> <column>    # show those columns
```

`cut -f<numbers>` is unsafe on these tables — adding a column silently shifts
every later number, so a view that looks right returns the wrong data.

---

## Start here: `run_report.txt`

The whole run on one page: how many hits went in, what each filter removed, and
what came out of every layer. If a number anywhere else looks wrong, this is
where you find out which stage it went wrong at. `run_report.tsv` is the same
content, machine-readable.

```bash
cat results/run_report.txt
```

---

## The deliverables

### `summary.tsv` — one row per relBE copy, everything joined

The table to hand someone who wants the answer without the workings.

| column | meaning |
|---|---|
| `locus_id` | `{accession}__{contig}__{copy}__{strand}` — the key every other table joins on. One row per copy, never merged; paralogous loci must stay separate. |
| `accession` / `lab_alias` | NCBI accession, and the name used in the lab or on the deck (`pEC422_1`) |
| `organism` | source organism as NCBI states it |
| `replicon_type` | `plasmid` or `chromosome` |
| `replicon_name` | the replicon's own name from the record (`pGMI14-002_1`) |
| `plasmidfinder_replicons` | Inc type(s) called by PlasmidFinder, e.g. `IncHI2`. This is **measured**, and it has corrected the deck: CP028197 and CP028537 are IncHI2, not IncFIB. |
| `replicon_len` / `topology` | full length of the parent replicon, and `circular`/`linear` |
| `window_len`, `flank_up`, `flank_dn` | how much sequence was actually obtained — not what was requested |
| `truncated_up` / `truncated_dn` | `yes` if the replicon ran out before the full flank. Recorded, never a reason to drop a locus. |
| `n_is` | IS elements found in the window |
| `n_is_complete` | of those, ≥90% of the reference element's length |
| `n_is_fragment` | <50% coverage |
| `n_is_fragment_clipped` | fragments that are only short because the window edge cut them — **not** evidence of decay |
| `n_is_fragment_real` | `n_is_fragment` minus the clipped ones. **This is the number the Stage 5 test counts.** |
| `is_elements` | comma-separated names, in position order |
| `has_ISEsa1` / `has_ISEsa2` | the two candidate vehicle ends |
| `nested_events` | `X>Y` means X sits inside Y — a later insertion that broke an earlier one |

### `mge_hits.tsv` — one row per IS element call

The MGE layer, every locus pooled. Per-locus copies are in `is/*.is.tsv` with
identical columns.

| column | meaning |
|---|---|
| `element` / `family` / `group` | ISfinder name, e.g. `ISEsa1` / `ISNCY` / `IS1202`. The **element** name is the vehicle; the family alone cannot identify it. |
| `win_start` / `win_end` | position in the window (1-based) |
| `length` / `strand` | aligned length, orientation |
| `pident` | % identity to the ISfinder reference |
| `query_cov` | % of the reference element covered |
| `cov_class` | `complete` ≥90%, `partial` 50–90%, `fragment` <50% |
| `is_fragment` | `yes` when `query_cov < 50`. A plain coverage statement — read it with the next three columns. |
| `clipped_at_window_edge` | `no` / `left` / `right` / `both` |
| `clip_cause` | **`-`** a real remnant in open DNA (evidence); **`window`** our ±20 kb cut sliced it (not evidence); **`replicon`** the replicon genuinely ends there (real truncation) |
| `clipped_missing_bp` | how much of the element lies beyond the edge |
| `offset_from_bait` | bp from the left edge of the bait. **Negative = upstream, positive = downstream.** This is the number the decisive test plots. |
| `sub_start` / `sub_end` / `slen` | which part of the reference element matched, and its full length |
| `nested_in` / `interrupts` | the element this one sits inside, if any |
| `DR_seq` / `DR_len` | the target-site duplication found at this call's boundaries, joined in from `results/junctions.tsv` (`relbe_junctions.py`) — empty when no clean boundary pair was searched, or none was found |
| `DR_same_locus_group` / `DR_same_locus_group_size` | set only when this exact `DR_seq` recurs in `>=2` loci (CLAUDE.md's "distinct DRs across loci = independent events") — a lone, unrepeated match leaves these blank |

**No length cutoff is applied anywhere in this layer.** The whole
ancestral-vehicle argument rests on a 64 bp ISEsa1 remnant, so a minimum length
would destroy the evidence. `is_min_length` is asserted to stay 0.

### `context.tsv` — one row per locus, the vehicle verdict

| column | meaning |
|---|---|
| `vehicle_class` | **VEHICLE-INTACT** both ends present and intact · **VEHICLE-DECAYED** both present, one broken — *the informative class* · **VEHICLE-HALF** one end left · **VEHICLE-ABSENT** neither; relBE arrived some other way |
| `vehicle_ends` | which of the ends were found |
| `vehicle_interrupted` | an end broken by a later insertion |
| `vehicle_edge_clipped` | an end whose true coverage is **unknown** because the window cut it. Such an end does not drive a VEHICLE-DECAYED call; it means widen the window. |
| `core_class` | the SECOND, independent axis -- CORE-INTACT / CORE-DEGRADED / CORE-PARTIAL / CORE-ABSENT for cytb/czc/relB/relE/hok_gef, computed the same way as `vehicle_class` but never looking at ISEsa1/ISEsa2. A locus can be VEHICLE-HALF with CORE-INTACT (CP010512) -- the two never collapse into one label. |
| `core_genes_present` | which of the five were found |
| `core_edge_clipped` | same meaning as `vehicle_edge_clipped`, for the core genes |
| `n_is`, `n_is_fragment`, `n_is_fragment_real` | as in `summary.tsv` |
| `cargo_families` | which cargo families are present |
| `has_czc` / `has_cytb` / `has_hok_gef` | the genes the core is defined by, plus the second TA system |
| `czc_offset` / `hok_gef_offset` | their offsets. `czc` sits at **−1184** in every carrier — exactly, not approximately. |
| `metal_module` | `yes` when both `czc` and `cytb` are present |

Cargo presence is **recorded, never a membership test**. Requiring `czc` would
discard CP028197; `Cytb/b6` is absent from pEC422_1 altogether.

### `blocks/*.blocks.tsv` — the figure's input

One drawable feature per row: IS calls, annotated CDSs, and cargo hits on a
shared coordinate system.

| column | meaning |
|---|---|
| `feature_type` | `IS` / `CDS` / `cargo` |
| `name` / `family` | what to label it |
| `start` / `end` / `strand` | window coordinates |
| `offset_from_bait` | same convention as above — what to plot against |
| `cov_class`, `is_fragment`, `clipped_at_window_edge`, `nested_in` | carried through from the IS layer so the figure can mark a decayed element differently from one the window merely cut |
| `colour_key` | **what to colour by** |
| `colour_source` | `isfinder` or `annotation`. Two tiers: the ISfinder **element name** wins wherever a feature overlaps an IS call by ≥50%, the annotation name otherwise. Without this, gene-family clustering merges ISEsa1 with other ISNCY transposases and the figure misreports the vehicle. |
| `annot_source` | `bakta`, `genbank` or `none` — where the CDS calls came from |

### `replicons.tsv` — PlasmidFinder replicon typing

Run on the **whole parent replicon**, not the window: Inc replication genes are
rarely within 20 kb of relBE, so a window-only run returns almost nothing.

| column | meaning |
|---|---|
| `accession` | parent record |
| `replicon` | the Inc type, e.g. `IncHI2`, `IncFIB(K)` |
| `taxon_group` | which part of the PlasmidFinder database the hit came from, read off the hit's own header. The mirror holds 9 groups: `enterobacteriales` (159 sequences) plus the Gram-positive sets `Inc18`, `Rep1`–`Rep3`, `RepA_N`, `RepL`, `Rep_trans`, `NT_Rep`. |
| `pident` / `qcovs` | identity and coverage of the rep gene. Acman thresholds: coverage ≥80, identity ≥95. |
| `start` / `end` / `strand` | where on the replicon |

**Known gap.** The whole database is searched at once, so there is no
"unsupported taxon" branch: PlasmidFinder covers no Cyanobacteria,
Actinobacteria or *Helicobacter*, and a record from one of those simply returns
**zero rows** — currently indistinguishable from a plasmid that genuinely
carries no recognised rep gene. For the 16 Enterobacteriaceae records this does
not arise, but the TADB3 set spans those taxa, so the two cases need separating
before Stage 4.

---

## The workings — how the hits were narrowed

### `blast/01_raw.tsv` → `blast/02_tier_a.tsv`

Identical BLAST `outfmt 6` columns before and after the sequence filter, so you
can `diff` them and see precisely which matches were removed and why. `01_raw`
carries the exact `blastn` command as a header comment.

### `bait_hits.tsv` — every BLAST hit, classified

Standard BLAST columns (`pident`, `length`, `qstart`…`bitscore`, `qlen`, `slen`,
`stitle`) plus:

| column | meaning |
|---|---|
| `sacc` | subject accession. **Not `sseqid`** — with `-parse_seqids` that renders as `gb|CP018961.1|`. |
| `qcov` | % of the bait covered **by this one HSP** (there is no grouping by accession) |
| `strand`, `hit_start`, `hit_end` | orientation and position on the subject |
| `cov_relB` / `cov_relE` | % of each named bait part covered. Present only when `--subregions` is given; reporting only, it changes no decision. |
| `tier_a` | **FULL** ≥95% identity and ≥95% coverage · **PARALOGUE** <85% identity, the RelE/ParE superfamily background · **ORPHAN_\*** one named part survived · **PARTIAL** neither |
| `reason` | why, in words — every rejection is logged, never silent |

### `filter_summary.tsv` — the cascade audited

`stage`, `category`, `n`, `disposition`. Four columns that account for every
input hit through every filter, so no record disappears unexplained.

### `record_metadata.tsv` — what each hit sits on

NCBI `esummary` fields (`title`, `organism`, `taxid`, `slen`, `topology`,
`strain`, `biosample`…) plus TAflank's own calls:

| column | meaning |
|---|---|
| `replicon_type` | `plasmid` / `chromosome` / `unknown` |
| `replicon_type_evidence` | **how it was decided** — `esummary_genome` means NCBI stated it outright; `title_plasmid`, `title_complete_genome` etc. mean it was read off the description. Needed because CP021960, a 5.6 Mb circular chromosome, returns `genome: None`. |
| `is_complete` | complete record vs draft assembly |

### `loci_selected.tsv` — which hits became loci, and why not

Every Tier A hit with the Tier B decision attached: `selected` (`yes`/`no`) and
`deselect_reason`. Also `topology_evidence` — an unknown topology defaults to
**linear**, because wrapping a record whose topology you do not know fabricates
a junction that does not exist.

### `loci.tsv` — one row per extracted window

| column | meaning |
|---|---|
| `hit_start_orig` / `hit_end_orig` / `strand_orig` | where the bait was in the original record, before reorientation |
| `reoriented` | every window is flipped so relB is on `+` first. All offsets depend on this. |
| `window_len`, `flank_up`, `flank_dn` | what was actually obtained per side |
| `bait_in_window` | where the bait sits in the extracted window (`20001-20527` for a full ±20 kb) |
| `truncated_up` / `truncated_dn` | the requested flank was not achieved on that side |
| `wrapped` | the window crosses the origin of a circular replicon — handled with a modulo, so this is **not** truncation |
| `whole_replicon` | the window is the entire replicon, which is a better description than "truncated at both ends" |
| `source_interval` | true coordinates in the parent record |

### `cargo/*.cargo.tsv` — context genes

| column | meaning |
|---|---|
| `family` | one of 12 curated families (`cytb`, `czc`, `relB`, `relE`, `hok_gef`, `tra`, `qnr`, `intI`, `mer`, `ars`, `sil`, `ter`) |
| `source` | **the record the reference gene came from.** The most informative column in the file: for CP028197, `cytb`/`czc`/`relB`/`relE` are 100% identical to copies from four different records across three genera — which is what shows the block moved horizontally as one unit. |
| `pident` / `cov` | identity, and % of the reference gene covered |
| `clipped_at_window_edge`, `clip_cause`, `clipped_missing_bp` | as in the IS layer. A gene across the boundary reports low `cov` because we stopped looking, not because it is broken. |
| `offset_from_bait` | position relative to the bait |

This is deliberately **not** an annotation pass — 12 families answer the context
question in milliseconds. Full annotation is Bakta's job.

### `pf/*.pf.tsv`

Per-record PlasmidFinder hits, same columns as `replicons.tsv`.

### `bakta/*.gff3`

Full annotation of each window, when `BAKTA=true`. Optional, and complementary
to the IS layer rather than an alternative: Bakta names IS elements by **family
only** ("ISNCY family transposase"), so it cannot identify the vehicle —
ISfinder does that by homology. Both feed `blocks/`, where the element name wins
on ≥50% overlap.

Install it with `qsub env/gadi_bakta_setup.sh`; see RUNBOOK STEP 9b.

Without it, `annot_source` reads `genbank` and the CDS track comes from the
parent record's own annotation. That works for 15 of the 16 records; **LT991956
has 0 CDS features** and needs Bakta before it can contribute a gene track.

---

### `results/gene_families.tsv` — CDS clustered by sequence

One row per CDS, from `scripts/gene_families.py`. This is what lets the figure
colour the CDS track by homology instead of by product name.

| column | meaning |
|---|---|
| `locus_id`, `gene_id` | the CDS; `gene_id` is Bakta's locus tag |
| `start`, `end`, `strand` | window coordinates, joinable to `blocks/*.blocks.tsv` |
| `aa_len` | translated protein length |
| `family_id` | `F` + 8 hex of a SHA-1 of the representative sequence |
| `family_size` | CDS in the family, counting repeats within a locus |
| `family_n_loci` | **how many distinct loci carry it** — the useful one |
| `is_representative` | `yes` on the one sequence the id is derived from |
| `product` | Bakta's product name, kept for reading, not used for grouping |
| `uniref50` | Bakta's UniRef50 cross-reference where it assigned one |
| `internal_stop` | `yes` would mean the translation is wrong; expect `no` |

`family_id` is **content-addressed on purpose**. A cluster index renumbers
whenever the dataset grows, so every colour in every figure would shuffle
between runs and nothing would be comparable. A hash of the representative
sequence keeps a family's identity stable as loci are added.

`family_n_loci = 1` means the family is specific to one window. Those are the
grey CDS in the figure.

Note `uniref50` is an independent, coarser grouping (UniRef50 is 50% identity;
these families are 90%). It is useful as a cross-check, not as a substitute.

### `results/junctions.tsv` — target-site duplications

One row per IS call, from `scripts/relbe_junctions.py`, run automatically as
`RELBE_JUNCTIONS` every pipeline run (unconditional — cheap, stdlib, and
feeds `COLOUR_BLOCKS`'s TSD-marker overlay as well as standing on its own).

| column | meaning |
|---|---|
| `locus_id`, `element`, `family` | the IS call |
| `win_start`, `win_end`, `strand` | its window coordinates |
| `tsd_expected` | `no` for IS110/IS481/IS200-605 -- these are site-specific, not staggered-cut, and are not expected to leave a classic TSD |
| `dr_seq`, `dr_len`, `dr_id` | the candidate TSD, its length, and %identity between the two flanks at that length |
| `same_dr_group`, `same_dr_group_size`, `same_dr_colour` | set only when this exact TSD recurs in >=2 loci |
| `left_flank`, `right_flank` | the raw sequence searched, for checking a call by eye |
| `excluded_reason` | why no search was attempted: `window_edge:<side>`, `touches:<element>:<side>`, or `fragment_internal:<side>` |

A lone, unrepeated TSD (`same_dr_group` empty) is not strong evidence by
itself -- most candidate TSDs are 2-5 bp, and a short match recurring once is
closer to chance than confirmation. The figure marks only the grouped ones.

`results/junctions_profile.tsv` (`--out-profile`) has the %identity at every
tested length for every searched boundary, for checking how close a call that
didn't quite clear the threshold actually came.

### `results/structural_groups.tsv` — same-history grouping

One row per locus, from `scripts/structural_groups.py`, run automatically as
`STRUCTURAL_GROUPS` every pipeline run — same reasoning as `RELBE_JUNCTIONS`
above, and it feeds `COLOUR_BLOCKS`'s grouping-swatch overlay.

| column | meaning |
|---|---|
| `locus_id` | the locus |
| `group_id` | `G` + 6 hex of a hash of the shared element set, or `SINGLETON` |
| `group_colour` | hex colour, shared by every locus in the group |
| `group_size` | how many loci are in this group |
| `group_members` | all of them, comma-separated |
| `shared_core` | which vehicle/core elements every member has in common |
| `weakest_internal_pair` | the lowest pairwise Jaccard inside the group |
| `chained` | `yes` if that weakest pair is below the threshold -- the group formed by chaining through a third locus, not because every pair in it is actually similar |

`results/structural_pairs.tsv` (written with `--out-pairs`) has every
pairwise score, for checking a specific pair without re-running anything.

### `results/composite_transposons.tsv` — any IS pair bracketing the bait

One row per candidate, from `scripts/composite_transposons.py`, run
automatically as `COMPOSITE_TRANSPOSONS` every pipeline run (same
unconditional treatment as `STRUCTURAL_GROUPS`/`RELBE_JUNCTIONS` above).
`context.tsv`'s `vehicle_class` already answers "is the vehicle intact" for
the ONE named pair in `--vehicle_ends` (ISEsa1/ISEsa2 for the relBE
lineage); this generalizes the same question to ANY pair, so a different,
not-yet-named composite vehicle shows up here instead of silently going
uncounted. CLAUDE.md Stage 3's own rule: two IS calls, same family, same
strand, one on each side of the bait (`offset_from_bait` <0 and ≥0), ≤30 kb
apart edge to edge.

| column | meaning |
|---|---|
| `locus_id` | the locus |
| `family` | the shared IS family |
| `strand` | shared strand (same-orientation is required to count as a pair) |
| `upstream_element`, `downstream_element` | the two IS names |
| `upstream_status`, `downstream_status` | INTACT (`cov_class`=complete, not a fragment, not clipped at the window edge) or DECAYED |
| `upstream_offset`, `downstream_offset` | each one's `offset_from_bait` |
| `distance_bp` | gap between them, edge to edge, in the window's own coordinates |
| `vehicle_status` | BOTH-INTACT / ONE-DECAYED / BOTH-DECAYED |

A locus with more than one same-family copy on a side can produce more than
one candidate row — that is a locus worth a second look by eye, not a bug.

### `results/pangraph/graph.json` — the sequence-homology alignment graph

pangraph's own output (Noll, Molari & Neher 2023; `scripts/build_pangraph_graph.py`
runs `pangraph build` over every extracted locus window in one call). Every
input genome is represented as an explicit ordered walk over shared blocks,
each block with its own strand — a true N-way alignment graph, not a pairwise
approximation chained outward from the core. This is the **sole**
sequence-homology method now (an earlier pairwise `dc-megablast` cross-check,
"flanker", was retired once this proved to subsume it — it could not
represent inversions/rearrangements the way pangraph's graph does).

All pangraph tables below live under `results/pangraph/` (and their figures
under `figures/pangraph/`) — one subfolder, kept apart from `colour_blocks.py`'s
own outputs (`figures/colour_blocks/`) and every other top-level table, since
the two methods answer different questions (sequence identity vs gene
identity) and used to sit flat, intermixed with everything else.

### `results/pangraph/pangraph_pairwise.tsv` — pairwise shared-sequence fraction

One row per locus pair, derived from the graph's blocks by
`scripts/pangraph_blocks.py`. Always produced, independent of `run_viz` — a
plain TSV, not a figure.

| column | meaning |
|---|---|
| `locus_a`, `locus_b` | the pair |
| `shared_frac` | fraction of total block length the pair has in common |

### `results/pangraph/pangraph_groups.tsv` — sequence-identity grouping

One row per locus, from `scripts/groups.py` (generic union-find threshold
grouping, reused from `structural_groups.py`'s pattern) run on
`pangraph_pairwise.tsv` at `--min-similarity 0.85`. Same column shape as
`structural_groups.tsv` above, but grouped by **shared sequence**, not by
shared gene/element names — an independent, apples-to-apples second
classification to set beside it.

### `results/pangraph/pangraph_blocks.tsv`, `pangraph_context_groups.tsv`

The drawable block table and the up-/downstream context groupings behind
`figures/pangraph/pangraph_blocks.png`. One row per block per locus, with the
core (relB/relE span) at offset zero, exactly as `blocks/*.blocks.tsv` uses
the core as coordinate zero for gene calls.

### `figures/pangraph/pangraph_blocks.png`, `pangraph_annotated.png`, `pangraph_context_summary.{png,xlsx}`, `pangraph_context_summary_annotated.png`

Four pangraph-based figures:

- **`pangraph_blocks.png`** — pure sequence-homology blocks, one row per
  locus, coloured by content-addressed block identity
  (`scripts/pangraph_blocks.py`, `--row-scale` default 0.5 packs rows to
  roughly half height so more loci fit in one legible figure).
- **`pangraph_annotated.png`** — the same sequence-homology background with
  `colour_blocks.py`'s gene/IS/cargo arrows overlaid on top at the same
  coordinate (`scripts/pangraph_annotated.py`), one row per locus. Bakta's
  calls appear here, via `blocks/*.blocks.tsv`, whenever `--run_bakta true`;
  this figure never runs Bakta itself.
- **`pangraph_context_summary.png`** (+ the companion
  `results/pangraph/pangraph_context_summary.xlsx` two-sheet workbook) —
  one row per UNIQUE context, loci collapsed by shared up-/downstream
  context group, for a one-screen view of which loci share a history on
  each side of the core independently.
- **`pangraph_context_summary_annotated.png`** — `pangraph_context_summary.png`'s
  one-row-per-context layout with `pangraph_annotated.png`'s gene/IS/cargo
  arrows drawn on each row's medoid (most-typical) locus instead of a plain
  block (`scripts/pangraph_context_summary_annotated.py`) — the reduced row count
  of the summary and the per-locus detail of the annotated figure together.

All four mark a target-site duplication confirmed shared with another
locus as a small triangle at the element's two edges (colour = which exact
repeat, from `results/junctions.tsv`; a lone, unrepeated match is not
marked), and a replicon type + Inc-type badge beside each row/label (from
`results/context.tsv` + `results/summary.tsv`'s `plasmidfinder_replicons`).

### `figures/colour_blocks/is_matrix.tsv` — IS presence matrix

One row per locus, one column per IS element, produced by
`scripts/colour_blocks.py` alongside the figures (`figures/colour_blocks/`,
run automatically as `COLOUR_BLOCKS` — see above).

| column | meaning |
|---|---|
| `locus_id` | the locus |
| `vehicle_class` | VEHICLE-INTACT / VEHICLE-DECAYED / VEHICLE-HALF / VEHICLE-ABSENT, carried over from `context.tsv` |
| one column per element | `complete`, `partial`, `fragment`, or `0` for absent |

**The second line is not data.** It is a `family` row naming the ISfinder
family of each column, so the matrix can be collapsed to family level without
re-deriving it. Skip it when loading: `awk 'NR!=2'`, or `skiprows=[1]` in
pandas.

Columns are grouped by **IS family**, families ordered by how widely they
occur, and elements within a family by how many loci carry them. Where a
locus carries more than one copy of an element, the cell reports the **best**
one, so `fragment` in a cell means every copy in that locus is a fragment.

This is the input to the Jaccard distance + PERMANOVA grouping (Stage 6),
which asks whether neighbourhood content tracks host species or plasmid
backbone.

## Conventions that apply to every table

- **One record per copy.** Loci are named `{accession}__{contig}__{copy}__{strand}` and paralogous relE-family loci never collapse into one row.
- **Reorientation first.** Every window is flipped so relB is on `+` before anything else runs. All offsets assume it.
- **Negative offsets are upstream**, positive downstream, measured from the left edge of the bait.
- **Nothing is silently dropped.** Contig-truncated loci and fragmentary IS hits are kept and flagged. Truncation is itself a signal — the blaNDM study lost 2,269 contigs because the insertion hotspot breaks assemblies. Fragments are the evidence, not noise.
- **Every table has a header.**
